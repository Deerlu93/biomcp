#[cfg(test)]
use std::cmp::Ordering;
use std::collections::HashSet;
use std::sync::OnceLock;

#[cfg(test)]
use reqwest::StatusCode;
#[cfg(test)]
use reqwest::header::HeaderValue;
#[cfg(test)]
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use tokio::sync::Mutex;

use crate::error::BioMcpError;
#[cfg(test)]
use crate::sources::RequestPlan;

#[cfg(test)]
const GTEX_DATASET_ID: &str = "gtex_v8";
#[cfg(test)]
const GTEX_GENCODE_VERSION: &str = "v26";
const GTEX_TOP_TISSUES: usize = 10;
const GTEX_LOW_TISSUES: usize = 3;

pub struct GtexClient;

impl GtexClient {
    pub fn new() -> Result<Self, BioMcpError> {
        crate::sources::disable::ensure_not_disabled("gtex")?;
        Ok(Self)
    }

    #[cfg(test)]
    pub(crate) fn gene_search_plan(ensembl_id: &str) -> Result<RequestPlan, BioMcpError> {
        let ensembl_id = normalize_ensembl_id(ensembl_id)?;
        Ok(RequestPlan::get("api/v2/reference/geneSearch")
            .query("geneId", ensembl_id)
            .query("gencodeVersion", GTEX_GENCODE_VERSION))
    }

    #[cfg(test)]
    pub(crate) fn median_expression_plan(versioned_gencode_id: &str) -> RequestPlan {
        RequestPlan::get("api/v2/expression/medianGeneExpression")
            .query("gencodeId", versioned_gencode_id.trim())
            .query("datasetId", GTEX_DATASET_ID)
    }

    #[cfg(test)]
    pub(crate) fn decode_json_response<T: DeserializeOwned>(
        status: StatusCode,
        content_type: Option<&HeaderValue>,
        bytes: &[u8],
    ) -> Result<T, BioMcpError> {
        crate::sources::decode_json(
            crate::error::SourceContext::retry(crate::error::SourceProvider::GTEX),
            status,
            content_type,
            bytes,
            true,
        )
    }

    pub async fn gene_expression(&self, ensembl_id: &str) -> Result<GeneExpression, BioMcpError> {
        let ensembl_id = normalize_ensembl_id(ensembl_id)?;
        let _guard = gtex_sequence_lock().lock().await;
        let data = crate::sources::data_access::gtex::expression(&ensembl_id, None).await?;
        let mut rows = Vec::new();
        for row in data["results"]
            .as_array()
            .ok_or_else(|| BioMcpError::InvalidArgument("GTEx response lacks data".into()))?
        {
            let (Some(tissue), Some(median_tpm)) =
                (row["tissueSiteDetailId"].as_str(), row["median"].as_f64())
            else {
                continue;
            };
            if median_tpm.is_finite() {
                rows.push(TissueExpression {
                    tissue: tissue.replace('_', " "),
                    median_tpm,
                });
            }
        }
        rows.sort_by(|a, b| b.median_tpm.total_cmp(&a.median_tpm));
        Ok(GeneExpression {
            tissues: compact_tissue_rows(rows),
            dataset: Some(data["dataset"].clone()),
            gencode_id: data["gencode_id"].as_str().map(str::to_string),
        })
    }

    #[cfg(test)]
    fn resolve_versioned_gencode_id_from_response(
        ensembl_id: &str,
        resp: GtexGeneSearchResponse,
    ) -> Result<Option<String>, BioMcpError> {
        for row in resp.data {
            let Some(gencode_id) = clean_optional(row.gencode_id) else {
                continue;
            };

            if gencode_id == ensembl_id
                || gencode_id
                    .strip_suffix(".0")
                    .is_some_and(|base| base == ensembl_id)
                || gencode_id.starts_with(&format!("{ensembl_id}."))
            {
                return Ok(Some(gencode_id));
            }
        }

        Ok(None)
    }

    #[cfg(test)]
    fn median_expression_rows_from_response(
        resp: GtexMedianExpressionResponse,
    ) -> Vec<TissueExpression> {
        let mut rows: Vec<TissueExpression> = resp
            .data
            .into_iter()
            .filter_map(|row| {
                let tissue = normalize_tissue_label(row.tissue_site_detail_id)?;
                let median_tpm = row.median?;
                median_tpm
                    .is_finite()
                    .then_some(TissueExpression { tissue, median_tpm })
            })
            .collect();

        rows.sort_by(|a, b| {
            b.median_tpm
                .partial_cmp(&a.median_tpm)
                .unwrap_or(Ordering::Equal)
                .then_with(|| a.tissue.cmp(&b.tissue))
        });
        rows
    }
}

fn gtex_sequence_lock() -> &'static Mutex<()> {
    static GTEX_SEQUENCE_LOCK: OnceLock<Mutex<()>> = OnceLock::new();
    GTEX_SEQUENCE_LOCK.get_or_init(|| Mutex::new(()))
}

fn normalize_ensembl_id(value: &str) -> Result<String, BioMcpError> {
    let raw = value.trim().to_ascii_uppercase();
    if raw.is_empty() {
        return Err(BioMcpError::InvalidArgument(
            "Ensembl gene ID is required for GTEx expression".into(),
        ));
    }

    let core = raw.split('.').next().unwrap_or(&raw).trim();
    if core.is_empty() || !core.starts_with("ENSG") {
        return Err(BioMcpError::InvalidArgument(format!(
            "Invalid Ensembl gene ID: {value}"
        )));
    }
    if !core.chars().all(|c| c.is_ascii_alphanumeric()) {
        return Err(BioMcpError::InvalidArgument(format!(
            "Invalid Ensembl gene ID: {value}"
        )));
    }
    Ok(core.to_string())
}

#[cfg(test)]
fn clean_optional(value: Option<String>) -> Option<String> {
    value
        .map(|v| v.trim().to_string())
        .filter(|v| !v.is_empty())
}

#[cfg(test)]
fn normalize_tissue_label(value: Option<String>) -> Option<String> {
    let value = value?;
    let value = value.replace('_', " ");
    let value = value.split_whitespace().collect::<Vec<_>>().join(" ");
    let value = value.trim();
    (!value.is_empty()).then(|| value.to_string())
}

fn compact_tissue_rows(rows: Vec<TissueExpression>) -> Vec<TissueExpression> {
    if rows.len() <= GTEX_TOP_TISSUES + GTEX_LOW_TISSUES {
        return rows;
    }

    let mut out = Vec::new();
    let mut seen: HashSet<String> = HashSet::new();

    for row in rows.iter().take(GTEX_TOP_TISSUES) {
        let key = row.tissue.to_ascii_lowercase();
        if seen.insert(key) {
            out.push(row.clone());
        }
    }

    for row in rows.iter().rev().take(GTEX_LOW_TISSUES) {
        let key = row.tissue.to_ascii_lowercase();
        if seen.insert(key) {
            out.push(row.clone());
        }
    }

    out
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct GeneExpression {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dataset: Option<serde_json::Value>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gencode_id: Option<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub tissues: Vec<TissueExpression>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TissueExpression {
    pub tissue: String,
    pub median_tpm: f64,
}

#[cfg(test)]
#[derive(Debug, Clone, Deserialize)]
struct GtexGeneSearchResponse {
    #[serde(default)]
    data: Vec<GtexGeneSearchRow>,
}

#[cfg(test)]
#[derive(Debug, Clone, Deserialize)]
struct GtexMedianExpressionResponse {
    #[serde(default)]
    data: Vec<GtexMedianExpressionRow>,
}

#[cfg(test)]
#[derive(Debug, Clone, Deserialize)]
struct GtexGeneSearchRow {
    #[serde(rename = "gencodeId")]
    gencode_id: Option<String>,
}

#[cfg(test)]
#[derive(Debug, Clone, Deserialize)]
struct GtexMedianExpressionRow {
    median: Option<f64>,
    #[serde(rename = "tissueSiteDetailId")]
    tissue_site_detail_id: Option<String>,
}

#[cfg(test)]
mod tests;
