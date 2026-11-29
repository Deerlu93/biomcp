//! Explicit, source-restricted CLI file downloads.
use super::*;
use sha2::{Digest, Sha256};
use std::path::PathBuf;

#[derive(clap::Args, Debug)]
pub struct DownloadArgs {
    /// alphafold, pdb, hpa, or pride
    #[arg(long,value_parser=["alphafold","pdb","hpa","pride"])]
    pub source: String,
    /// UniProt accession for AlphaFold, PDB entry ID, or PRIDE file accession
    #[arg(long)]
    pub id: Option<String>,
    /// An exact AlphaFold entry ID when the accession has several fragments
    #[arg(long)]
    pub model_id: Option<String>,
    /// Official HPA image URL returned by get hpa ... images
    #[arg(long)]
    pub url: Option<String>,
    #[arg(long,default_value="cif",value_parser=["cif","pdb","pae"])]
    pub format: String,
    #[arg(long)]
    pub out: PathBuf,
    /// Refuse responses above this byte limit (default 64 MiB)
    #[arg(long, default_value = "67108864")]
    pub max_bytes: usize,
}

fn validated_url(url: &str, hosts: &[&str]) -> anyhow::Result<reqwest::Url> {
    let parsed = reqwest::Url::parse(url)?;
    if parsed.scheme() != "https"
        || !hosts.contains(&parsed.host_str().unwrap_or(""))
        || !parsed.username().is_empty()
        || parsed.password().is_some()
    {
        anyhow::bail!(
            "Expected an official HTTPS download host: {}",
            hosts.join(", ")
        );
    }
    Ok(parsed)
}

pub(crate) async fn handle(args: DownloadArgs, json_output: bool) -> anyhow::Result<String> {
    if args.out.exists() {
        anyhow::bail!("Output already exists: {}", args.out.display());
    }
    if args.max_bytes == 0 {
        anyhow::bail!("--max-bytes must be positive");
    }
    let (source, url) = match args.source.as_str() {
        "alphafold" => {
            let id = args
                .id
                .as_deref()
                .ok_or_else(|| anyhow::anyhow!("--id requires a UniProt accession"))?;
            let data = data::structures::alphafold(id).await?;
            let models: Vec<_> = data["models"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|m| {
                    args.model_id
                        .as_deref()
                        .is_none_or(|id| m["entryId"].as_str() == Some(id))
                })
                .collect();
            if models.len() != 1 {
                anyhow::bail!(
                    "Found {} exact models; choose --model-id from get protein {id} alphafold",
                    models.len()
                );
            }
            let field = match args.format.as_str() {
                "pdb" => "pdbUrl",
                "pae" => "paeDocUrl",
                _ => "cifUrl",
            };
            let url = models[0][field]
                .as_str()
                .ok_or_else(|| anyhow::anyhow!("Model has no {field}"))?;
            validated_url(url, &["alphafold.ebi.ac.uk"])?;
            ("alphafold-db", url.to_string())
        }
        "pdb" => {
            let id = args
                .id
                .as_deref()
                .ok_or_else(|| anyhow::anyhow!("--id requires a PDB entry ID"))?;
            if !(id.len() == 4 && id.chars().all(|c| c.is_ascii_alphanumeric()))
                || args.format == "pae"
            {
                anyhow::bail!(
                    "PDB download requires a four-character entry ID and cif or pdb format"
                );
            }
            data::get_json(
                "pdb",
                &format!("https://data.rcsb.org/rest/v1/core/entry/{id}"),
                &[],
            )
            .await?;
            (
                "pdb",
                format!("https://files.rcsb.org/download/{id}.{}", args.format),
            )
        }
        "hpa" => {
            let url = args
                .url
                .as_deref()
                .ok_or_else(|| anyhow::anyhow!("--url requires an official HPA image URL"))?;
            validated_url(url, &["images.proteinatlas.org", "www.proteinatlas.org"])?;
            ("human-protein-atlas", url.to_string())
        }
        "pride" => {
            let id = args
                .id
                .as_deref()
                .filter(|id| !id.is_empty() && id.chars().all(|c| c.is_ascii_alphanumeric()))
                .ok_or_else(|| {
                    anyhow::anyhow!(
                        "--id requires a PRIDE file accession from the project file index"
                    )
                })?;
            let meta = data::get_json(
                "pride",
                &format!("https://www.ebi.ac.uk/pride/ws/archive/v2/files/{id}"),
                &[],
            )
            .await?;
            let locations = meta["publicFileLocations"]
                .as_array()
                .ok_or_else(|| anyhow::anyhow!("PRIDE file has no public locations"))?;
            let original = locations
                .iter()
                .filter_map(|v| v["value"].as_str())
                .find(|v| v.starts_with("https://"))
                .or_else(|| {
                    locations
                        .iter()
                        .filter_map(|v| v["value"].as_str())
                        .find(|v| v.starts_with("ftp://ftp.pride.ebi.ac.uk/"))
                })
                .ok_or_else(|| anyhow::anyhow!("PRIDE file has no supported HTTPS/FTP mirror"))?;
            let url = original.replacen("ftp://", "https://", 1);
            validated_url(
                &url,
                &["ftp.pride.ebi.ac.uk", "www.ebi.ac.uk", "ftp.ebi.ac.uk"],
            )?;
            ("pride", url)
        }
        _ => unreachable!(),
    };
    let client = crate::sources::shared_client(source)?;
    let request =
        crate::sources::with_response_body_limit(client.get(&url), args.max_bytes, "CLI download");
    let response = request.send().await?.error_for_status()?;
    let bytes =
        crate::sources::read_limited_body_with_limit(response, source, args.max_bytes).await?;
    if bytes.is_empty() {
        anyhow::bail!("Empty download from {url}");
    }
    let prefix = String::from_utf8_lossy(&bytes[..bytes.len().min(256)]).to_ascii_lowercase();
    if prefix.contains("<html") || prefix.contains("<!doctype html") {
        anyhow::bail!("Expected a data file; provider returned HTML from {url}");
    }
    crate::utils::download::write_user_atomic_bytes(&args.out, &bytes).await?;
    render(
        &json!({"source":source,"url":url,"bytes":bytes.len(),"sha256":format!("{:x}",Sha256::digest(&bytes)),"output":args.out,"retrieved_at":chrono::Utc::now().to_rfc3339()}),
        json_output,
    )
}
