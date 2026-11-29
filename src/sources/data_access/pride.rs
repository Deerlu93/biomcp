use super::*;
fn endpoint(path: &str) -> String {
    format!(
        "{}{}",
        base(
            "https://www.ebi.ac.uk/pride/ws/archive/v2",
            "BIOMCP_PRIDE_BASE"
        ),
        path
    )
}

pub(crate) async fn search(
    query: &str,
    protein: Option<&str>,
    limit: usize,
    offset: usize,
) -> Result<Value, BioMcpError> {
    let (url, params, key) = if let Some(protein) = protein {
        if !crate::entities::protein::is_uniprot_accession(protein) {
            return Err(error("pride", "--protein requires a UniProt accession"));
        }
        (
            endpoint(&format!("/proteins/{protein}/datasets")),
            vec![
                ("size", limit.to_string()),
                ("page", (offset / limit).to_string()),
            ],
            Some("datasets"),
        )
    } else {
        (
            endpoint("/search/projects"),
            vec![
                ("keyword", query.into()),
                ("pageSize", limit.to_string()),
                ("page", (offset / limit).to_string()),
            ],
            None,
        )
    };
    // The upstream uses page numbers, not arbitrary row offsets.
    if !offset.is_multiple_of(limit) {
        return Err(error(
            "pride",
            "--offset must be a multiple of --limit for PRIDE",
        ));
    }
    let data = get_json("pride", &url, &params).await?;
    let rows = if let Some(key) = key {
        data[key].as_array()
    } else {
        data.as_array()
    }
    .ok_or_else(|| error("pride", "Expected project array"))?;
    let has_more = data
        .get("total")
        .and_then(Value::as_u64)
        .map(|total| (offset as u64).saturating_add(rows.len() as u64) < total)
        .unwrap_or(rows.len() == limit);
    Ok(evidence(
        json!({"results":rows,"pagination":{"limit":limit,"offset":offset,"total":data.get("total"),"has_more":has_more},"evidence_kind":if protein.is_some(){"protein_evidence"}else{"project_keyword_match"}}),
        "PRIDE Archive",
        &url,
    ))
}

pub(crate) async fn get(
    id: &str,
    sections: &[String],
    limit: usize,
    offset: usize,
) -> Result<Value, BioMcpError> {
    if !id.starts_with("PXD") || !id[3..].chars().all(|ch| ch.is_ascii_digit()) || id.len() < 6 {
        return Err(error("pride", "Expected a PXD project accession"));
    }
    let url = endpoint(&format!("/projects/{id}"));
    let mut value = get_json("pride", &url, &[]).await?;
    if sections
        .iter()
        .any(|s| matches!(s.as_str(), "files" | "all"))
    {
        if !offset.is_multiple_of(limit) {
            return Err(error(
                "pride",
                "--offset must be a multiple of --limit for PRIDE",
            ));
        }
        let files = get_json(
            "pride",
            &endpoint(&format!("/projects/{id}/files")),
            &[
                ("pageSize", limit.to_string()),
                ("page", (offset / limit).to_string()),
            ],
        )
        .await?;
        value["files"] = files;
        value["file_pagination"] = json!({"offset":offset,"limit":limit});
    }
    Ok(evidence(value, "PRIDE Archive", &url))
}
