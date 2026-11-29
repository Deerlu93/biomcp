//! Explicit CLI-only data refresh. The binary updater is intentionally separate.
use super::*;
use crate::cli::CommandOutcome;
use clap::Subcommand;
use sha2::{Digest, Sha256};
use std::{
    io::Read,
    path::{Path, PathBuf},
};

const SOURCES: &[&str] = &[
    "ema",
    "who",
    "cvx",
    "ddinter",
    "gtr",
    "gencc",
    "who-ivd",
    "panglaodb",
    "gtex",
    "hpa",
    "reactome",
    "cell-ontology",
    "pride",
    "alphafold",
    "uniprot",
    "pdb",
];
const LOCAL: &[&str] = &[
    "ema",
    "who",
    "cvx",
    "ddinter",
    "gtr",
    "gencc",
    "who-ivd",
    "panglaodb",
];
#[derive(Subcommand, Debug)]
pub enum DatabaseCommand {
    /// Inspect last verified refresh records and current local checksums
    Status {
        #[arg(long)]
        source: Option<String>,
    },
    /// Refresh local datasets and revalidate online source metadata
    Update {
        #[arg(long, required_unless_present = "source", conflicts_with = "source")]
        all: bool,
        #[arg(long, required_unless_present = "all")]
        source: Option<String>,
        #[arg(long)]
        dry_run: bool,
    },
}
fn root() -> PathBuf {
    std::env::var_os("BIOMCP_DATABASE_STATE_DIR")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            dirs::data_dir()
                .unwrap_or_else(std::env::temp_dir)
                .join("biomcp/database-status")
        })
}
fn data_root(source: &str) -> PathBuf {
    if source == "panglaodb" {
        return data::markers::directory();
    }
    if source == "gencc"
        && let Some(root) = crate::sources::gencc::data_root()
    {
        return root;
    }
    let variable = format!("BIOMCP_{}_DIR", source.replace('-', "_").to_uppercase());
    std::env::var_os(variable)
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            dirs::data_dir()
                .unwrap_or_else(std::env::temp_dir)
                .join("biomcp")
                .join(if source == "who" { "who-pq" } else { source })
        })
}
fn snapshot(root: &Path) -> anyhow::Result<Vec<Value>> {
    if !root.exists() {
        return Ok(Vec::new());
    }
    let mut files = Vec::new();
    let mut todo = vec![root.to_path_buf()];
    while let Some(dir) = todo.pop() {
        for item in std::fs::read_dir(&dir)? {
            let item = item?;
            let kind = item.file_type()?;
            let path = item.path();
            if kind.is_symlink() {
                continue;
            }
            if kind.is_dir() {
                todo.push(path);
                continue;
            }
            if !kind.is_file() {
                continue;
            }
            let name = path.strip_prefix(root)?.to_string_lossy().to_string();
            if name.contains(".lock")
                || name.contains(".tmp")
                || name.ends_with("-wal")
                || name.ends_with("-shm")
            {
                continue;
            }
            let mut file = std::fs::File::open(&path)?;
            let mut hash = Sha256::new();
            let mut buffer = [0; 65536];
            loop {
                let n = file.read(&mut buffer)?;
                if n == 0 {
                    break;
                }
                hash.update(&buffer[..n]);
            }
            files.push(json!({"file":name,"bytes":item.metadata()?.len(),"sha256":format!("{:x}",hash.finalize())}));
        }
    }
    files.sort_by(|a, b| a["file"].as_str().cmp(&b["file"].as_str()));
    Ok(files)
}

async fn online(source: &str) -> anyhow::Result<Value> {
    Ok(match source {
        "gtex" => {
            let rows = data::gtex::datasets().await?;
            json!({"latest_adult_dataset":data::gtex::select_dataset(&rows,None)?,"datasets":rows})
        }
        "hpa" => {
            let url = format!(
                "{}/about/download",
                data::base("https://www.proteinatlas.org", "BIOMCP_HPA_BASE")
            );
            let (bytes, _) = data::response("human-protein-atlas", &url, &[]).await?;
            let text = String::from_utf8(bytes)?;
            let pattern = regex::Regex::new(r"Human Protein Atlas version ([0-9]+(?:\.[0-9]+)*)")?;
            let release = pattern
                .captures(&text)
                .and_then(|c| c.get(1))
                .ok_or_else(|| {
                    data::error(
                        "human-protein-atlas",
                        "Official HPA page lacks release version",
                    )
                })?
                .as_str();
            json!({"release":release,"url":url,"query_catalog":data::hpa::catalog().await?})
        }
        "reactome" => {
            let url = format!(
                "{}/data/database/version",
                data::base(
                    "https://reactome.org/ContentService",
                    "BIOMCP_REACTOME_BASE"
                )
            );
            let (bytes, _) = data::response("reactome", &url, &[]).await?;
            let version = String::from_utf8(bytes)?.trim().parse::<u32>()?;
            json!({"release":version,"url":url})
        }
        "cell-ontology" => {
            let meta = data::cell_type::metadata().await?;
            let latest = data::get_json(
                "ols4",
                "https://api.github.com/repos/obophenotype/cell-ontology/releases/latest",
                &[],
            )
            .await;
            let mut value = json!({"version":meta["config"]["version"],"version_iri":meta["config"]["versionIri"],"index_loaded_at":meta["loaded"]});
            match latest {
                Ok(release) => {
                    value["official_release"] = release["tag_name"].clone();
                    value["index_matches_latest"] = json!(
                        release["tag_name"]
                            .as_str()
                            .map(|s| s.trim_start_matches('v'))
                            == meta["config"]["version"].as_str()
                    );
                }
                Err(err) => {
                    value["latest_release_verified"] = json!(false);
                    value["verification_error"] = json!(err.to_string());
                }
            }
            value
        }
        "pride" => {
            let url = format!(
                "{}/v3/api-docs",
                data::base(
                    "https://www.ebi.ac.uk/pride/ws/archive/v2",
                    "BIOMCP_PRIDE_BASE"
                )
            );
            let api = data::get_json("pride", &url, &[]).await?;
            json!({"api_version":api["info"]["version"],"database_version":null,"release_policy":"Continuously updated archive; project publication dates are returned per record.","url":url})
        }
        "alphafold" => {
            let example = data::structures::alphafold("P04637").await?;
            json!({"database_version":null,"sample_model_versions":example["models"].as_array().map(|r|r.iter().map(|r|r["latestVersion"].clone()).collect::<Vec<_>>()),"note":"Per-model versions, not a global AlphaFold software or database release."})
        }
        "uniprot" => {
            let (_, headers) = data::response(
                "uniprot",
                "https://rest.uniprot.org/uniprotkb/P04637.json",
                &[],
            )
            .await?;
            json!({"release":headers.get("x-uniprot-release").and_then(|v|v.to_str().ok()),"release_date":headers.get("x-uniprot-release-date").and_then(|v|v.to_str().ok())})
        }
        "pdb" => {
            let entry =
                data::get_json("pdb", "https://data.rcsb.org/rest/v1/core/entry/1TUP", &[]).await?;
            json!({"database_version":null,"sample_entry":"1TUP","entry_revision":entry["rcsb_accession_info"],"note":"Continuously updated archive; entry revision does not represent a global release."})
        }
        _ => anyhow::bail!("Unknown online source {source}"),
    })
}

async fn refresh(source: &str) -> anyhow::Result<Value> {
    if source == "panglaodb" {
        return Ok(data::markers::sync().await?);
    }
    if !LOCAL.contains(&source) {
        return online(source).await;
    }
    use crate::cli::system;
    let result = match source {
        "ema" => system::handle_ema(system::EmaCommand::Sync, true).await?,
        "who" => system::handle_who(system::WhoCommand::Sync, true).await?,
        "cvx" => system::handle_cvx(system::CvxCommand::Sync, true).await?,
        "ddinter" => system::handle_ddinter(system::DdinterCommand::Sync, true).await?,
        "gtr" => system::handle_gtr(system::GtrCommand::Sync, true).await?,
        "gencc" => system::handle_gencc(system::GenCcCommand::Sync, true).await?,
        "who-ivd" => system::handle_who_ivd(system::WhoIvdCommand::Sync, true).await?,
        _ => unreachable!(),
    };
    if result.exit_code != 0 {
        anyhow::bail!("{}", result.text);
    }
    Ok(serde_json::from_str(&result.text)?)
}

pub(crate) async fn handle(
    command: DatabaseCommand,
    json_output: bool,
) -> anyhow::Result<CommandOutcome> {
    let (update, dry_run, selected) = match command {
        DatabaseCommand::Status { source } => (false, false, source),
        DatabaseCommand::Update {
            source, dry_run, ..
        } => (true, dry_run, source),
    };
    if let Some(source) = selected.as_deref()
        && !SOURCES.contains(&source)
    {
        anyhow::bail!(
            "Unknown database source {source}; supported: {}",
            SOURCES.join(", ")
        );
    }
    let sources = selected
        .as_deref()
        .map(|s| vec![s])
        .unwrap_or_else(|| SOURCES.to_vec());
    let mut reports = Vec::new();
    let mut failures = 0;
    for source in sources {
        let path = root().join(format!("{source}.json"));
        if !update {
            let previous = std::fs::read(&path)
                .ok()
                .and_then(|b| serde_json::from_slice::<Value>(&b).ok());
            let mut report = json!({"source":source,"last_check":previous,"status":if previous.is_some(){"recorded"}else{"not_checked"}});
            if LOCAL.contains(&source) {
                report["current_files"] = json!(snapshot(&data_root(source))?);
            }
            reports.push(report);
            continue;
        }
        if dry_run {
            reports.push(json!({"source":source,"status":"planned","operation":if LOCAL.contains(&source){"sync_local_dataset"}else{"revalidate_online_metadata"}}));
            continue;
        }
        let checked_at = chrono::Utc::now().to_rfc3339();
        let before = if LOCAL.contains(&source) {
            snapshot(&data_root(source))?
        } else {
            Vec::new()
        };
        let result = crate::sources::with_no_cache(true, refresh(source)).await;
        let mut report = match result {
            Ok(data) => {
                let after = if LOCAL.contains(&source) {
                    snapshot(&data_root(source))?
                } else {
                    Vec::new()
                };
                let changed = if source == "panglaodb" {
                    data["status"] == "updated"
                } else if source == "gencc" {
                    data["changed"].as_bool().unwrap_or(before != after)
                } else {
                    before != after
                };
                json!({"source":source,"checked_at":checked_at,"status":if LOCAL.contains(&source){if changed{"updated"}else{"unchanged"}}else{"revalidated"},"details":data,"files":after})
            }
            Err(err) => {
                failures += 1;
                json!({"source":source,"checked_at":checked_at,"status":"failed","error":err.to_string(),"previous_success":std::fs::read(&path).ok().and_then(|b|serde_json::from_slice::<Value>(&b).ok()).and_then(|v|if v["status"]!="failed"{Some(v)}else{v.get("previous_success").cloned()})})
            }
        };
        report["biomcp_version"] =
            json!(option_env!("BIOMCP_BUILD_VERSION").unwrap_or(env!("CARGO_PKG_VERSION")));
        std::fs::create_dir_all(root())?;
        crate::utils::download::write_atomic_bytes(&path, &serde_json::to_vec_pretty(&report)?)
            .await?;
        reports.push(report);
    }
    let value =
        json!({"kind":"database_update","dry_run":dry_run,"failed":failures,"sources":reports});
    Ok(CommandOutcome::stdout_with_exit(
        render(&value, json_output)?,
        u8::from(failures > 0),
    ))
}
