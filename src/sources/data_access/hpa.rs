use super::*;
use crate::xml::{ARTICLE_XML_NODE_LIMIT, parse_external_xml};
use roxmltree::Node;

fn endpoint(path: &str) -> String {
    format!(
        "{}{}",
        base("https://www.proteinatlas.org", "BIOMCP_HPA_BASE"),
        path
    )
}

pub(crate) async fn search(query: &str, columns: &str) -> Result<Value, BioMcpError> {
    let url = endpoint("/api/search_download.php");
    let data = get_json(
        "human-protein-atlas",
        &url,
        &[
            ("search", query.into()),
            ("format", "json".into()),
            ("columns", columns.into()),
            ("compress", "no".into()),
        ],
    )
    .await?;
    Ok(evidence(
        json!({"results":data,"columns":columns}),
        "Human Protein Atlas",
        &url,
    ))
}

fn node_value(node: Node<'_, '_>) -> Value {
    let attrs: serde_json::Map<String, Value> = node
        .attributes()
        .map(|a| (a.name().into(), json!(a.value())))
        .collect();
    let children: Vec<_> = node
        .children()
        .filter(|n| n.is_element() && !matches!(n.tag_name().name(), "image" | "imageUrl"))
        .map(node_value)
        .collect();
    let text = node
        .children()
        .filter(|n| n.is_text())
        .filter_map(|n| n.text())
        .collect::<String>()
        .trim()
        .to_string();
    json!({"tag":node.tag_name().name(),"attributes":attrs,"text":text,"children":children})
}

pub(crate) async fn catalog() -> Result<Value, BioMcpError> {
    let url = endpoint("/about/help/dataaccess");
    let (bytes, _) = response("human-protein-atlas", &url, &[]).await?;
    let html = String::from_utf8(bytes).map_err(|err| error("human-protein-atlas", err))?;
    let document = scraper::Html::parse_document(&html);
    let rows = scraper::Selector::parse("tr").unwrap();
    let cells = scraper::Selector::parse("td").unwrap();
    let mut fields = std::collections::BTreeMap::new();
    for row in document.select(&rows) {
        let cells: Vec<_> = row
            .select(&cells)
            .map(|n| n.text().collect::<Vec<_>>().join(" ").trim().to_string())
            .collect();
        if cells.len() == 2
            && !cells[1].is_empty()
            && cells[1]
                .chars()
                .all(|ch| ch.is_ascii_alphanumeric() || matches!(ch, '_' | '-'))
        {
            fields
                .entry(cells[1].clone())
                .or_insert_with(Vec::<String>::new)
                .push(cells[0].clone());
        }
    }
    if fields.is_empty() {
        return Err(error(
            "human-protein-atlas",
            "No query fields found in official data-access catalog",
        ));
    }
    Ok(evidence(
        json!({"fields":fields,"data_access_url":url,"downloads_url":endpoint("/about/download"),"sections":["summary","raw","rna","tissue","brain","single_cell","immune","cancer","blood","cell_lines","subcellular","images","ms","all"]}),
        "Human Protein Atlas",
        &url,
    ))
}

pub(crate) async fn get(
    id: &str,
    sections: &[String],
    group: Option<&str>,
    columns: Option<&str>,
    limit: usize,
    offset: usize,
) -> Result<Value, BioMcpError> {
    if id == "catalog" || sections.iter().any(|s| s == "catalog") {
        return catalog().await;
    }
    let ensembl = super::resolve_ensembl(id).await?;
    let url = endpoint(&format!("/{ensembl}.xml"));
    let mut out = json!({"ensembl_id":ensembl,"results":{}});
    let want = |s: &str| sections.iter().any(|v| v == s || v == "all");
    if sections.is_empty() || want("summary") || want("raw") {
        let json_url = endpoint(&format!("/{ensembl}.json"));
        out["summary"] = get_json("human-protein-atlas", &json_url, &[]).await?;
    }
    if want("cell_lines") {
        let fields = if let Some(columns) = columns {
            columns.to_string()
        } else if let Some(group) = group {
            if !group
                .chars()
                .all(|ch| ch.is_ascii_alphanumeric() || matches!(ch, '_' | '-') || ch == '-')
            {
                return Err(error("human-protein-atlas", "Invalid HPA cell-line group"));
            }
            format!("g,eg,cell_RNA_{group}")
        } else {
            let cat = catalog().await?;
            let fields: Vec<_> = cat["fields"]
                .as_object()
                .unwrap()
                .keys()
                .filter(|k| k.starts_with("cell_RNA_"))
                .cloned()
                .collect();
            if fields.is_empty() {
                return Err(error(
                    "human-protein-atlas",
                    "HPA catalog has no cell-line RNA fields",
                ));
            }
            format!("g,eg,{}", fields.join(","))
        };
        let data = search(&ensembl, &fields).await?;
        let row = data["results"]
            .as_array()
            .and_then(|r| r.iter().find(|r| r["Ensembl"] == ensembl))
            .ok_or_else(|| {
                error(
                    "human-protein-atlas",
                    "Cell-line response omitted requested gene",
                )
            })?;
        let mut rows = Vec::new();
        for (name, value) in row
            .as_object()
            .ok_or_else(|| error("human-protein-atlas", "Expected HPA gene object"))?
        {
            if let Some(name) = name
                .strip_prefix("Cell line RNA - ")
                .and_then(|v| v.strip_suffix(" [nTPM]"))
            {
                let value = value
                    .as_f64()
                    .or_else(|| value.as_str().and_then(|v| v.parse::<f64>().ok()));
                rows.push(json!({"cell_line":name,"ntpm":value,"unit":"nTPM"}));
            }
        }
        out["cell_lines"] = page(rows, limit, offset);
    }
    if want("ms") {
        let selected = if let Some(columns) = columns {
            columns.to_string()
        } else {
            let catalog = catalog().await?;
            let fields: Vec<_> = catalog["fields"]
                .as_object()
                .unwrap()
                .keys()
                .filter(|key| {
                    key.starts_with("t_ms_")
                        || key.starts_with("ct_dvp_")
                        || key.as_str() == "blconcms"
                })
                .cloned()
                .collect();
            format!("g,eg,{}", fields.join(","))
        };
        let data = search(&ensembl, &selected).await?;
        let row = data["results"]
            .as_array()
            .and_then(|r| r.iter().find(|r| r["Ensembl"] == ensembl))
            .ok_or_else(|| error("human-protein-atlas", "MS query omitted requested gene"))?;
        let rows = row
            .as_object()
            .ok_or_else(|| error("human-protein-atlas", "Expected MS field object"))?
            .iter()
            .filter(|(key, _)| !matches!(key.as_str(), "Gene" | "Ensembl"))
            .map(|(key, value)| json!({"field":key,"value":value}))
            .collect();
        out["ms_values"] = page(rows, limit, offset);
    }
    if sections
        .iter()
        .any(|s| !matches!(s.as_str(), "summary" | "raw" | "cell_lines" | "catalog"))
    {
        let (bytes, _) = response("human-protein-atlas", &url, &[]).await?;
        let xml = String::from_utf8(bytes).map_err(|err| error("human-protein-atlas", err))?;
        let doc = parse_external_xml(&xml, ARTICLE_XML_NODE_LIMIT)
            .map_err(|err| error("human-protein-atlas", err))?;
        let root = doc.root_element();
        out["schema_version"] = json!(root.attribute("schemaVersion"));
        out["schema_location"] = json!(root.attribute((
            "http://www.w3.org/2001/XMLSchema-instance",
            "schemaLocation"
        )));
        let entry = root
            .children()
            .find(|n| n.has_tag_name("entry"))
            .ok_or_else(|| error("human-protein-atlas", "HPA XML has no entry"))?;
        let release_re = regex::Regex::new(r"https://v([0-9]+)\.proteinatlas\.org/").unwrap();
        out["release"] = root
            .attribute((
                "http://www.w3.org/2001/XMLSchema-instance",
                "schemaLocation",
            ))
            .and_then(|s| release_re.captures(s))
            .and_then(|c| c.get(1))
            .map(|v| json!(v.as_str()))
            .unwrap_or(Value::Null);
        let mut modules = Vec::new();
        for module in entry.children().filter(|n| n.is_element()) {
            let tag = module.tag_name().name();
            let assay = module.attribute("assayType").unwrap_or("");
            let selected = want("all")
                || (want("ms") && module.attribute("technology") == Some("MS"))
                || (want("rna") && tag == "rnaExpression")
                || (want("tissue") && tag == "tissueExpression")
                || (want("brain") && assay.to_ascii_lowercase().contains("brain"))
                || (want("single_cell") && tag == "cellTypeExpression")
                || (want("immune") && assay.starts_with("immune"))
                || (want("cancer") && tag == "cancerExpression")
                || (want("blood")
                    && (assay.to_ascii_lowercase().contains("blood")
                        || assay.starts_with("immune")))
                || (want("subcellular") && tag == "cellExpression");
            if !selected {
                continue;
            }
            let data: Vec<_> = module
                .children()
                .filter(|n| n.is_element() && !n.has_tag_name("image"))
                .collect();
            let rows: Vec<_> = data
                .iter()
                .skip(offset)
                .take(limit)
                .map(|n| node_value(*n))
                .collect();
            modules.push(json!({"tag":tag,"source":module.attribute("source"),"technology":module.attribute("technology"),"assay_type":module.attribute("assayType"),"rows":rows,"total":data.len(),"offset":offset,"limit":limit}));
        }
        out["modules"] = json!(modules);
        if want("images") {
            let rows:Vec<_>=entry.descendants().filter(|n|n.has_tag_name("imageUrl")).filter_map(|n|{
                let image_url=n.text()?;
                let contexts:Vec<_>=n.ancestors().skip(1).take_while(|a|!a.has_tag_name("entry")).filter(|a|a.is_element()).map(|a|{
                    let labels:Vec<_>=a.children().filter(|c|c.is_element() && matches!(c.tag_name().name(),"tissue"|"cellLine"|"antibody"|"patient")).map(|c|node_value(c)).collect();
                    json!({"tag":a.tag_name().name(),"attributes":a.attributes().map(|x|(x.name(),x.value())).collect::<std::collections::BTreeMap<_,_>>(),"labels":labels})
                }).collect();
                Some(json!({"url":image_url,"context":contexts}))
            }).collect();
            out["images"] = page(rows, limit, offset);
        }
    }
    Ok(evidence(out, "Human Protein Atlas", &url))
}
