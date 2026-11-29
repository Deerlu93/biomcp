---
name: biomcp
description: Query biomedical databases and literature for genes, variants, proteins, structures, expression, cell types, markers, proteomics, drugs, diseases, and trials. Use when source-backed biomedical records or research evidence are needed.
---

# BioMCP

## When to use

Use for biomedical database queries, paper retrieval, and following links between
biomedical entities. For local analysis and plotting, use the language runtime;
BioMCP supplies the evidence, not the statistical analysis.

## Choose the interface

| Task | Interface |
|---|---|
| Biomedical records and searches | Prefer typed MCP `search` and `get` |
| Supported helper without a typed equivalent | Raw BioMCP MCP command |
| `--help`, installation, configuration, local files | Local CLI |
| Database refresh and binary downloads | Local CLI only |

Never send `--help` through raw MCP. Do not switch to CLI to bypass an MCP
permission rejection. Follow an explicit user choice of interface within its
supported capabilities.

## Basic workflow

1. Resolve the entity and use the narrowest query that answers the task.
2. Inspect selected records; batch shortlisted articles instead of fetching each.
3. Preserve source links, dataset/model versions, units, and retrieval time.
4. Stop when the requested claims are supported. If searches repeat the same
   results, inspect them or change source/strategy instead of keyword churn.

Typed MCP examples (check the connected schema before using new capabilities):

- Gene: `get(entity="gene", id="TP53", sections=["protein"])`.
- Literature: `search(entity="article", gene="TP53", limit=5)`.
- AlphaFold: `get(entity="protein", id="P04637", sections=["alphafold"])`.
- PDB: `get(entity="protein", id="P04637", sections=["pdb"])`.
- HPA: `get(entity="hpa", id="TP53", sections=["cell_lines"], group="leukemia")`.
- Markers: `search(entity="marker", gene="CD14", species="human", limit=5)`.
- Cell types: `get(entity="cell-type", id="CL:0001054", sections=["parents"])`.
- Proteomics: `search(entity="pride", protein="P04637", limit=5)`.

## Structures, expression, and freshness

AlphaFold models are predictions; PDB records describe experimental structures.
An AlphaFold `.pdb` file is a coordinate format, not PDB database membership.
Select the exact accession/isoform and use API-returned model URLs and versions;
do not infer absence from the first page of the mixed `structures` section.

CLI examples:

```bash
biomcp get gtex TP53 --dataset gtex_v11 --limit 100 --json
biomcp get diagnostic GTR000006692.3 --json
biomcp get hpa catalog --json
biomcp get hpa TP53 images --limit 5 --json
biomcp get hpa TP53 ms --json
biomcp download --source alphafold --id P04637 --format cif --out tp53.cif
biomcp download --source pdb --id 1TUP --format cif --out 1tup.cif
biomcp database status --json
biomcp database update --all --json
```

GTEx defaults to the newest published adult release with matching GENCODE;
pin `--dataset` to reproduce an analysis. Database updates refresh local snapshots
and check online metadata; they do not make upstream datasets newer. Keep an old
published data date when it is still the provider's current release.

## Discovery and recovery

Inspect the MCP schema or run local `biomcp <command> --help`, `biomcp list <entity>`,
or `biomcp skill list`. Correct a rejected request only after identifying the
parameter or allowlist issue. Report persistent errors without guessing commands.
Unavailable, unreported, and empty are different; never replace missing data with
zero or invented facts. Full-text coverage summaries are not the paper body.
