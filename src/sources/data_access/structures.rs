use super::*;

pub(crate) async fn alphafold(accession: &str) -> Result<Value, BioMcpError> {
    let resolved = if accession.split_once('-').is_some_and(|(base, isoform)| {
        crate::entities::protein::is_uniprot_accession(base)
            && !isoform.is_empty()
            && isoform.chars().all(|c| c.is_ascii_digit())
    }) {
        accession.to_string()
    } else {
        crate::entities::protein::resolve_accession(accession).await?
    };
    let url = format!(
        "{}/api/prediction/{resolved}",
        base("https://alphafold.ebi.ac.uk", "BIOMCP_ALPHAFOLD_BASE")
    );
    let value = get_json("alphafold-db", &url, &[]).await?;
    let rows = value
        .as_array()
        .ok_or_else(|| error("alphafold-db", "Expected a model array"))?;
    // The canonical endpoint also includes isoforms. Never pick the first model.
    let models: Vec<_> = rows
        .iter()
        .filter(|row| row["uniprotAccession"].as_str() == Some(&resolved))
        .cloned()
        .collect();
    Ok(evidence(
        json!({"accession":resolved,"models":models,"structure_type":"predicted","note":"latestVersion is the database model version; pdbUrl is a file format, not PDB database membership."}),
        "AlphaFold DB",
        &url,
    ))
}

pub(crate) async fn pdb(
    accession: &str,
    limit: usize,
    offset: usize,
) -> Result<Value, BioMcpError> {
    let resolved = crate::entities::protein::resolve_accession(accession).await?;
    let record = crate::sources::uniprot::UniProtClient::new()?
        .get_record(&resolved)
        .await?;
    let mut rows = Vec::new();
    for row in record.typed_pdb_structures(None) {
        let mut item = serde_json::to_value(&row).map_err(BioMcpError::Json)?;
        item["cif_url"] = json!(format!("https://files.rcsb.org/download/{}.cif", row.id));
        item["pdb_url"] = json!(format!("https://files.rcsb.org/download/{}.pdb", row.id));
        rows.push(item);
    }
    let mut value = page(rows, limit, offset);
    value["accession"] = json!(resolved);
    value["structure_type"] = json!("experimental");
    Ok(evidence(
        value,
        "UniProt PDB cross-references",
        &format!("https://www.uniprot.org/uniprotkb/{resolved}"),
    ))
}

#[cfg(test)]
mod tests {
    #[test]
    fn format_does_not_identify_the_database() {
        let rows = serde_json::json!([
            {"uniprotAccession":"P04637-9","pdbUrl":"isoform.pdb"},
            {"uniprotAccession":"P04637","pdbUrl":"canonical.pdb"}
        ]);
        let matches: Vec<_> = rows
            .as_array()
            .unwrap()
            .iter()
            .filter(|r| r["uniprotAccession"] == "P04637")
            .collect();
        assert_eq!(matches.len(), 1);
        assert_eq!(matches[0]["pdbUrl"], "canonical.pdb");
    }
}
