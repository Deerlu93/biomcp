use super::*;
use sha2::{Digest, Sha256};
use std::path::PathBuf;

pub(crate) fn directory() -> PathBuf {
    std::env::var_os("BIOMCP_PANGLAODB_DATA_DIR")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            dirs::data_dir()
                .unwrap_or_else(std::env::temp_dir)
                .join("biomcp/panglaodb")
        })
}

pub(crate) fn parse(bytes: &[u8]) -> Result<Vec<Value>, BioMcpError> {
    let data = gunzip(bytes)?;
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .flexible(true)
        .from_reader(data.as_slice());
    let headers = reader
        .headers()
        .map_err(|err| error("panglaodb", err))?
        .clone();
    for required in ["species", "official gene symbol", "cell type"] {
        if !headers.iter().any(|h| h == required) {
            return Err(error(
                "panglaodb",
                format!("Missing marker column {required}"),
            ));
        }
    }
    let mut rows = Vec::new();
    for (index, row) in reader.records().enumerate() {
        let row = row.map_err(|err| error("panglaodb", format!("row {}: {err}", index + 2)))?;
        let mut item = serde_json::Map::new();
        for (key, value) in headers.iter().zip(row.iter()) {
            item.insert(key.into(), json!(value));
        }
        item.insert("source_row".into(), json!(index + 2));
        let valid = item
            .get("species")
            .and_then(Value::as_str)
            .is_some_and(|s| matches!(s, "Hs" | "Mm" | "Mm Hs" | "Hs Mm"));
        item.insert("species_valid".into(), json!(valid));
        rows.push(Value::Object(item));
    }
    if rows.is_empty() {
        return Err(error("panglaodb", "Empty marker table"));
    }
    Ok(rows)
}

pub(crate) async fn sync() -> Result<Value, BioMcpError> {
    let root = base("https://panglaodb.se", "BIOMCP_PANGLAODB_BASE");
    let (html, _) = response("panglaodb", &format!("{root}/markers.html"), &[]).await?;
    let html = String::from_utf8(html).map_err(|err| error("panglaodb", err))?;
    let pattern =
        regex::Regex::new(r#"href=["'](markers/PanglaoDB_markers_[^"']+\.tsv\.gz)["']"#).unwrap();
    let mut links: Vec<_> = pattern
        .captures_iter(&html)
        .map(|c| c[1].to_string())
        .collect();
    links.sort();
    links.dedup();
    if links.len() != 1 {
        return Err(error(
            "panglaodb",
            format!(
                "Expected one official marker download, found {}",
                links.len()
            ),
        ));
    }
    let url = format!("{root}/{}", links[0]);
    let (bytes, headers) = response("panglaodb", &url, &[]).await?;
    let rows = parse(&bytes)?;
    let sha = format!("{:x}", Sha256::digest(&bytes));
    let dir = directory();
    std::fs::create_dir_all(&dir).map_err(|err| error("panglaodb", err))?;
    let old = std::fs::read(dir.join("manifest.json"))
        .ok()
        .and_then(|b| serde_json::from_slice::<Value>(&b).ok());
    let changed = old.as_ref().and_then(|v| v["sha256"].as_str()) != Some(sha.as_str());
    // The immutable content file is validated before atomically replacing its manifest.
    let filename = format!("markers-{sha}.tsv.gz");
    if !dir.join(&filename).exists() {
        crate::utils::download::write_atomic_bytes(&dir.join(&filename), &bytes)
            .await
            .map_err(|err| error("panglaodb", err))?;
    }
    let value = json!({"source":"panglaodb","url":url,"upstream_file":links[0],"sha256":sha,"file":filename,"rows":rows.len(),"invalid_species_rows":rows.iter().filter(|r|r["species_valid"]==false).count(),"last_modified":headers.get("last-modified").and_then(|v|v.to_str().ok()),"etag":headers.get("etag").and_then(|v|v.to_str().ok()),"checked_at":chrono::Utc::now().to_rfc3339(),"status":if changed{"updated"}else{"unchanged"}});
    crate::utils::download::write_atomic_bytes(
        &dir.join("manifest.json"),
        &serde_json::to_vec_pretty(&value).map_err(BioMcpError::Json)?,
    )
    .await
    .map_err(|err| error("panglaodb", err))?;
    Ok(value)
}

pub(crate) async fn search(
    gene: Option<&str>,
    cell_type: Option<&str>,
    species: &str,
    limit: usize,
    offset: usize,
) -> Result<Value, BioMcpError> {
    crate::sources::disable::ensure_not_disabled("panglaodb")?;
    let dir = directory();
    if !dir.join("manifest.json").exists() {
        sync().await?;
    }
    let manifest: Value = serde_json::from_slice(
        &std::fs::read(dir.join("manifest.json")).map_err(|err| error("panglaodb", err))?,
    )
    .map_err(BioMcpError::Json)?;
    let filename = manifest["file"]
        .as_str()
        .ok_or_else(|| error("panglaodb", "Manifest missing file"))?;
    if filename.contains(['/', '\\']) || !filename.starts_with("markers-") {
        return Err(error("panglaodb", "Invalid manifest filename"));
    }
    let bytes = std::fs::read(dir.join(filename)).map_err(|err| error("panglaodb", err))?;
    if format!("{:x}", Sha256::digest(&bytes)) != manifest["sha256"].as_str().unwrap_or("") {
        return Err(error(
            "panglaodb",
            "Marker snapshot checksum mismatch; run database update --source panglaodb",
        ));
    }
    let species_token = match species {
        "human" | "Hs" => Some("Hs"),
        "mouse" | "Mm" => Some("Mm"),
        "all" => None,
        _ => return Err(error("panglaodb", "Species must be human, mouse or all")),
    };
    let rows = parse(&bytes)?
        .into_iter()
        .filter(|row| {
            let species_ok = species_token.is_none_or(|token| {
                row["species"]
                    .as_str()
                    .unwrap_or("")
                    .split_whitespace()
                    .any(|s| s == token)
            });
            species_ok
                && gene.is_none_or(|g| {
                    row["official gene symbol"]
                        .as_str()
                        .is_some_and(|s| s.eq_ignore_ascii_case(g))
                })
                && cell_type.is_none_or(|c| {
                    row["cell type"]
                        .as_str()
                        .is_some_and(|s| s.to_lowercase().contains(&c.to_lowercase()))
                })
        })
        .collect();
    let mut result = page(rows, limit, offset);
    result["snapshot"] = manifest.clone();
    Ok(evidence(
        result,
        "PanglaoDB",
        manifest["url"]
            .as_str()
            .unwrap_or("https://panglaodb.se/markers.html"),
    ))
}
