//! Source-specific, bounded public data access for the patched interfaces.
use crate::error::BioMcpError;
use serde_json::{Value, json};
use std::io::Read;

pub(crate) mod cell_type;
pub(crate) mod gtex;
pub(crate) mod hpa;
pub(crate) mod markers;
pub(crate) mod pride;
pub(crate) mod structures;

pub(crate) fn error(source: &str, message: impl ToString) -> BioMcpError {
    BioMcpError::Api {
        api: source.into(),
        message: message.to_string(),
    }
}

pub(crate) async fn response(
    source: &str,
    url: &str,
    query: &[(&str, String)],
) -> Result<(Vec<u8>, reqwest::header::HeaderMap), BioMcpError> {
    let client = crate::sources::shared_client(source)?;
    let resp = crate::sources::apply_cache_mode(client.get(url).query(query))
        .send()
        .await
        .map_err(|err| error(source, err))?;
    let status = resp.status();
    let headers = resp.headers().clone();
    let bytes = crate::sources::read_limited_body(resp, source).await?;
    if !status.is_success() {
        return Err(error(
            source,
            format!("HTTP {status}: {}", crate::sources::body_excerpt(&bytes)),
        ));
    }
    Ok((bytes, headers))
}

pub(crate) async fn get_json(
    source: &str,
    url: &str,
    query: &[(&str, String)],
) -> Result<Value, BioMcpError> {
    let (bytes, _) = response(source, url, query).await?;
    serde_json::from_slice(&bytes).map_err(|err| {
        error(
            source,
            format!(
                "Expected JSON from {url}: {err}; {}",
                crate::sources::body_excerpt(&bytes)
            ),
        )
    })
}

pub(crate) fn base(default: &'static str, variable: &str) -> String {
    crate::sources::env_base(default, variable)
        .trim_end_matches('/')
        .to_string()
}

pub(crate) fn page(rows: Vec<Value>, limit: usize, offset: usize) -> Value {
    let total = rows.len();
    let results: Vec<_> = rows.into_iter().skip(offset).take(limit).collect();
    json!({"results":results,"pagination":{"offset":offset,"limit":limit,"total":total,"has_more":offset.saturating_add(limit)<total}})
}

pub(crate) fn evidence(mut value: Value, source: &str, url: &str) -> Value {
    value["source"] = json!(source);
    value["retrieved_at"] = json!(chrono::Utc::now().to_rfc3339());
    value["_meta"] = json!({"evidence_urls":[{"label":source,"url":url}],"next_commands":[]});
    value
}

pub(crate) fn gunzip(bytes: &[u8]) -> Result<Vec<u8>, BioMcpError> {
    // A compressed response must not expand without a bound.
    let mut result = Vec::new();
    flate2::read::GzDecoder::new(bytes)
        .take(32 * 1024 * 1024 + 1)
        .read_to_end(&mut result)
        .map_err(|err| error("panglaodb", err))?;
    if result.len() > 32 * 1024 * 1024 {
        return Err(error(
            "panglaodb",
            "Decompressed marker table exceeds 32 MiB",
        ));
    }
    Ok(result)
}

pub(crate) async fn resolve_ensembl(id: &str) -> Result<String, BioMcpError> {
    if id.starts_with("ENSG")
        && id
            .split('.')
            .next()
            .unwrap_or("")
            .chars()
            .all(|ch| ch.is_ascii_alphanumeric())
    {
        return Ok(id.split('.').next().unwrap().into());
    }
    let gene = crate::sources::mygene::MyGeneClient::new()?
        .get(id, false)
        .await?;
    gene.ensembl
        .as_ref()
        .and_then(|v| v.gene())
        .cloned()
        .ok_or_else(|| error("mygene", format!("No Ensembl gene ID for {id}")))
}
