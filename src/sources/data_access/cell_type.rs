use super::*;
fn endpoint(path: &str) -> String {
    format!(
        "{}{}",
        base("https://www.ebi.ac.uk/ols4", "BIOMCP_OLS4_BASE"),
        path
    )
}

pub(crate) async fn metadata() -> Result<Value, BioMcpError> {
    crate::sources::disable::ensure_not_disabled("cell-ontology")?;
    get_json("ols4", &endpoint("/api/ontologies/cl"), &[]).await
}

pub(crate) async fn search(query: &str, limit: usize, offset: usize) -> Result<Value, BioMcpError> {
    crate::sources::disable::ensure_not_disabled("cell-ontology")?;
    let url = endpoint("/api/search");
    let data = get_json(
        "ols4",
        &url,
        &[
            ("q", query.into()),
            ("ontology", "cl".into()),
            ("rows", limit.to_string()),
            ("start", offset.to_string()),
        ],
    )
    .await?;
    Ok(evidence(
        json!({"results":data["response"]["docs"],"pagination":{"offset":offset,"limit":limit,"total":data["response"]["numFound"]}}),
        "Cell Ontology via OLS4",
        &url,
    ))
}

pub(crate) async fn get(
    id: &str,
    sections: &[String],
    limit: usize,
    offset: usize,
) -> Result<Value, BioMcpError> {
    crate::sources::disable::ensure_not_disabled("cell-ontology")?;
    let number = id
        .strip_prefix("CL:")
        .filter(|v| v.len() == 7 && v.chars().all(|ch| ch.is_ascii_digit()))
        .ok_or_else(|| error("ols4", "Expected CL: followed by seven digits"))?;
    let iri = format!("http://purl.obolibrary.org/obo/CL_{number}");
    let url = endpoint("/api/ontologies/cl/terms");
    let value = get_json("ols4", &url, &[("iri", iri.clone())]).await?;
    let mut term = value["_embedded"]["terms"]
        .as_array()
        .and_then(|r| r.iter().find(|r| r["iri"] == iri))
        .cloned()
        .ok_or_else(|| error("ols4", format!("CL term {id} not found")))?;
    let encoded: String = iri
        .bytes()
        .map(|ch| {
            if ch.is_ascii_alphanumeric() || b"-_.~".contains(&ch) {
                (ch as char).to_string()
            } else {
                format!("%25{ch:02X}")
            }
        })
        .collect();
    for section in sections {
        let rel = match section.as_str() {
            "parents" => "parents",
            "children" => "children",
            "ancestors" => "ancestors",
            "descendants" => "descendants",
            _ => continue,
        };
        let relation_url = endpoint(&format!("/api/ontologies/cl/terms/{encoded}/{rel}"));
        if !offset.is_multiple_of(limit) {
            return Err(error(
                "ols4",
                "Hierarchy --offset must be a multiple of --limit",
            ));
        }
        let data = get_json(
            "ols4",
            &relation_url,
            &[
                ("size", limit.to_string()),
                ("page", (offset / limit).to_string()),
            ],
        )
        .await?;
        term[rel] = data;
    }
    let meta = metadata().await?;
    term["ontology_version"] = meta["config"]["version"].clone();
    term["ontology_version_iri"] = meta["config"]["versionIri"].clone();
    term["index_loaded_at"] = meta["loaded"].clone();
    Ok(evidence(term, "Cell Ontology via OLS4", &url))
}
