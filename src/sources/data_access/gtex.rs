use super::*;

fn endpoint(path: &str) -> String {
    format!(
        "{}{}",
        base("https://gtexportal.org", "BIOMCP_GTEX_BASE"),
        path
    )
}

pub(crate) async fn datasets() -> Result<Value, BioMcpError> {
    get_json("gtex", &endpoint("/api/v2/metadata/dataset"), &[]).await
}

pub(crate) fn select_dataset(rows: &Value, requested: Option<&str>) -> Result<Value, BioMcpError> {
    let rows = rows
        .as_array()
        .ok_or_else(|| error("gtex", "Expected dataset metadata array"))?;
    if let Some(id) = requested {
        return rows
            .iter()
            .find(|r| r["datasetId"].as_str() == Some(id))
            .cloned()
            .ok_or_else(|| error("gtex", format!("Dataset {id} not published by GTEx")));
    }
    rows.iter()
        .filter_map(|r| {
            let id = r["datasetId"].as_str()?;
            let version = id.strip_prefix("gtex_v")?.parse::<u32>().ok()?;
            r["gencodeVersion"].as_str()?;
            Some((version, r))
        })
        .max_by_key(|(v, _)| *v)
        .map(|(_, r)| r.clone())
        .ok_or_else(|| error("gtex", "No adult GTEx dataset with GENCODE metadata"))
}

pub(crate) async fn expression(
    ensembl: &str,
    requested: Option<&str>,
) -> Result<Value, BioMcpError> {
    let env_dataset = std::env::var("BIOMCP_GTEX_DATASET").ok();
    let metadata = select_dataset(&datasets().await?, requested.or(env_dataset.as_deref()))?;
    let ensembl = ensembl.split('.').next().unwrap_or(ensembl);
    if !ensembl.starts_with("ENSG") || !ensembl.chars().all(|ch| ch.is_ascii_alphanumeric()) {
        return Err(error("gtex", "Expected an Ensembl gene ID"));
    }
    let gencode = metadata["gencodeVersion"]
        .as_str()
        .ok_or_else(|| error("gtex", "Dataset lacks GENCODE version"))?;
    let data = get_json(
        "gtex",
        &endpoint("/api/v2/reference/geneSearch"),
        &[
            ("geneId", ensembl.into()),
            ("gencodeVersion", gencode.into()),
        ],
    )
    .await?;
    let id = data["data"]
        .as_array()
        .and_then(|rows| {
            rows.iter()
                .filter_map(|r| r["gencodeId"].as_str())
                .find(|id| *id == ensembl || id.starts_with(&format!("{ensembl}.")))
        })
        .ok_or_else(|| {
            error(
                "gtex",
                format!("No exact gene match for {ensembl} in {gencode}"),
            )
        })?;
    let url = endpoint("/api/v2/expression/medianGeneExpression");
    let data = get_json(
        "gtex",
        &url,
        &[
            ("gencodeId", id.into()),
            ("datasetId", metadata["datasetId"].as_str().unwrap().into()),
            ("itemsPerPage", "100000".into()),
        ],
    )
    .await?;
    let rows = data["data"]
        .as_array()
        .ok_or_else(|| error("gtex", "Expected median-expression data array"))?;
    Ok(evidence(
        json!({"dataset":metadata,"gencode_id":id,"results":rows,"pagination":data.get("paging_info")}),
        "GTEx",
        &url,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn chooses_latest_adult_release_and_matching_annotation() {
        let rows = json!([{"datasetId":"gtex_v8","gencodeVersion":"v26"},{"datasetId":"gtex_v11","gencodeVersion":"v47"},{"datasetId":"dgtex_v100","gencodeVersion":"v47"}]);
        let latest = select_dataset(&rows, None).unwrap();
        assert_eq!(latest["datasetId"], "gtex_v11");
        assert_eq!(latest["gencodeVersion"], "v47");
        assert_eq!(
            select_dataset(&rows, Some("gtex_v8")).unwrap()["gencodeVersion"],
            "v26"
        );
        assert!(select_dataset(&rows, Some("missing")).is_err());
    }
}
