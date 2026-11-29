//! CLI adapters for bounded source-native queries.
pub(crate) mod database;
pub(crate) mod download;
use crate::error::BioMcpError;
use crate::sources::data_access as data;
use clap::Args;
use serde_json::{Value, json};

#[derive(Args, Debug)]
pub struct DataSearchArgs {
    #[arg(short, long)]
    pub query: Option<String>,
    pub positional_query: Option<String>,
    #[arg(long)]
    pub gene: Option<String>,
    #[arg(long)]
    pub cell_type: Option<String>,
    #[arg(long, default_value = "human")]
    pub species: String,
    #[arg(long)]
    pub protein: Option<String>,
    #[arg(long, default_value = "g,eg")]
    pub columns: String,
    #[arg(short,long,default_value="10",value_parser=clap::value_parser!(u16).range(1..=100))]
    pub limit: u16,
    #[arg(long, default_value = "0")]
    pub offset: usize,
}

#[derive(Args, Debug)]
pub struct DataGetArgs {
    pub id: String,
    pub sections: Vec<String>,
    #[arg(long,default_value="25",value_parser=clap::value_parser!(u16).range(1..=100))]
    pub limit: u16,
    #[arg(long, default_value = "0")]
    pub offset: usize,
    #[arg(long)]
    pub group: Option<String>,
    #[arg(long)]
    pub columns: Option<String>,
    #[arg(long)]
    pub dataset: Option<String>,
}

pub(crate) fn sections(entity: &str) -> &'static [&'static str] {
    match entity {
        "hpa" => &[
            "summary",
            "raw",
            "catalog",
            "rna",
            "tissue",
            "brain",
            "single_cell",
            "immune",
            "cancer",
            "blood",
            "cell_lines",
            "subcellular",
            "images",
            "ms",
            "all",
        ],
        "pride" => &["files", "all"],
        "cell-type" => &["parents", "children", "ancestors", "descendants"],
        "gtex" => &["expression"],
        _ => &[],
    }
}

pub(crate) fn render(value: &Value, json_output: bool) -> anyhow::Result<String> {
    let text = crate::render::json::to_pretty(value)?;
    Ok(if json_output {
        text
    } else {
        format!("```json\n{text}\n```\n")
    })
}

pub(crate) async fn search(
    entity: &str,
    args: DataSearchArgs,
    json_output: bool,
) -> anyhow::Result<String> {
    if entity != "marker"
        && (args.gene.is_some() || args.cell_type.is_some() || args.species != "human")
    {
        return Err(BioMcpError::InvalidArgument(format!(
            "Gene, cell-type and species filters apply only to marker search, not {entity}"
        ))
        .into());
    }
    if entity != "pride" && args.protein.is_some() {
        return Err(
            BioMcpError::InvalidArgument("--protein applies only to PRIDE search".into()).into(),
        );
    }
    if entity != "hpa" && args.columns != "g,eg" {
        return Err(
            BioMcpError::InvalidArgument("--columns applies only to HPA search".into()).into(),
        );
    }
    let query = crate::cli::resolve_query_input(args.query, args.positional_query, "--query")?
        .unwrap_or_default();
    let limit = args.limit as usize;
    let value = match entity {
        "hpa" => {
            if query.trim().is_empty() {
                anyhow::bail!("HPA search requires a query");
            }
            let mut value = data::hpa::search(&query, &args.columns).await?;
            let rows = value["results"]
                .as_array()
                .ok_or_else(|| data::error("human-protein-atlas", "Expected gene array"))?
                .clone();
            let page = data::page(rows, limit, args.offset);
            value["results"] = page["results"].clone();
            value["pagination"] = page["pagination"].clone();
            value
        }
        "marker" => {
            let cell_type = args.cell_type.as_deref().or(if query.is_empty() {
                None
            } else {
                Some(query.as_str())
            });
            if args.gene.is_none() && cell_type.is_none() {
                anyhow::bail!("Marker query requires --gene or --cell-type");
            }
            data::markers::search(
                args.gene.as_deref(),
                cell_type,
                &args.species,
                limit,
                args.offset,
            )
            .await?
        }
        "pride" => {
            if query.trim().is_empty() && args.protein.is_none() {
                anyhow::bail!("PRIDE requires --query or --protein");
            }
            data::pride::search(&query, args.protein.as_deref(), limit, args.offset).await?
        }
        "cell-type" => {
            if query.trim().is_empty() {
                anyhow::bail!("Cell Ontology search requires a query");
            }
            data::cell_type::search(&query, limit, args.offset).await?
        }
        _ => anyhow::bail!("Unknown data entity {entity}"),
    };
    render(&value, json_output)
}

pub(crate) async fn get(
    entity: &str,
    args: DataGetArgs,
    json_output: bool,
) -> anyhow::Result<String> {
    if entity != "hpa" && (args.group.is_some() || args.columns.is_some()) {
        return Err(
            BioMcpError::InvalidArgument("--group and --columns apply only to HPA".into()).into(),
        );
    }
    if entity != "gtex" && args.dataset.is_some() {
        return Err(BioMcpError::InvalidArgument("--dataset applies only to GTEx".into()).into());
    }
    let (selected, json_override) = crate::cli::extract_json_from_sections(&args.sections);
    for section in &selected {
        if !sections(entity).contains(&section.as_str()) {
            return Err(BioMcpError::InvalidArgument(format!(
                "Unsupported {entity} section: {section}"
            ))
            .into());
        }
    }
    let value = match entity {
        "hpa" => {
            data::hpa::get(
                &args.id,
                &selected,
                args.group.as_deref(),
                args.columns.as_deref(),
                args.limit as usize,
                args.offset,
            )
            .await?
        }
        "pride" => data::pride::get(&args.id, &selected, args.limit as usize, args.offset).await?,
        "cell-type" => {
            data::cell_type::get(&args.id, &selected, args.limit as usize, args.offset).await?
        }
        "gtex" => {
            let ensembl = data::resolve_ensembl(&args.id).await?;
            let mut value = data::gtex::expression(&ensembl, args.dataset.as_deref()).await?;
            let rows = value["results"].as_array().unwrap().clone();
            let page = data::page(rows, args.limit as usize, args.offset);
            value["results"] = page["results"].clone();
            value["pagination"] = page["pagination"].clone();
            value
        }
        _ => json!({}),
    };
    render(&value, json_output || json_override)
}

pub(crate) fn reference(entity: &str) -> String {
    let sample = match entity {
        "hpa" => {
            "get hpa TP53 cell_lines --group leukemia\nget hpa TP53 images --limit 5\nget hpa TP53 ms\nget hpa TP53 catalog\nsearch hpa --query TP53 --columns g,eg,blconcms"
        }
        "pride" => {
            "search pride --query TP53\nsearch pride --protein P04637\nget pride PXD000001 files"
        }
        "marker" => {
            "search marker --gene CD14 --species human\nsearch marker --cell-type monocyte --species human"
        }
        "cell-type" => "search cell-type --query monocyte\nget cell-type CL:0001054 parents",
        "gtex" => "get gtex TP53 --dataset gtex_v11 --limit 100",
        _ => "",
    };
    format!(
        "# {entity}\n\n## Commands\n\n{sample}\n\nAll queries support --json. Get rows support --limit 1-100 and --offset. Search supports --limit 1-100 (typed MCP: 1-25). CL hierarchy and PRIDE require offset to be a multiple of limit. Binary downloads are CLI-only.\n"
    )
}
