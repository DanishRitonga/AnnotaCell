# SCHEMA — data formats and interfaces

This document gives the data formats of the system. It includes the CELLxGENE
API messages, the SQLite cache, the panel dataset on Hugging Face, the alias
index, the model artifact and the prediction results. This document gives the
units and the null rules at each item.

Related: [MODEL.md](MODEL.md), [PIPELINE.md](PIPELINE.md), [APP.md](APP.md).

## 1. CELLxGENE WMG API

The base URL is `https://api.cellxgene.cziscience.com/wmg/v2`. The organism is
fixed to `NCBITaxon:9606`.

### `POST /query` — expression summary

Request:

```json
{
  "filter": {
    "dataset_ids": [],
    "development_stage_ontology_term_ids": [],
    "disease_ontology_term_ids": [],
    "gene_ontology_term_ids": ["ENSG00000048462", "..."],
    "organism_ontology_term_id": "NCBITaxon:9606",
    "self_reported_ethnicity_ontology_term_ids": [],
    "sex_ontology_term_ids": [],
    "publication_citations": []
  },
  "is_rollup": true
}
```

The response has this structure: `expression_summary[gene][tissue][cell]`
contains `aggregated`. The cell-type labels are in
`term_id_labels.cell_types`. The top level has one `snapshot_id`. Each
`aggregated` block has these fields:

| field | type | meaning |
|---|---|---|
| `me` | float | mean expression over the cells of the cell type |
| `n` | int | number of cells in the cell type that express the gene |
| `pc` | float | **fraction in [0,1]** of the cells of the cell type that express the gene |
| `tpc` | float | fraction of the cells of the tissue that are this cell type |
| `snapshot_id` | int/string | snapshot of the row |

`is_rollup=true` adds the ancestors of a cell type as rows. Their `me`, `n` and
`pc` values are subtree aggregates. The cache stores these rows. Inference and
training remove them with `tissue_leaves`.

For a leaf row, `n / pc` gives the cell count of the cell type with an error of
a few percent. Rollup rows aggregate descendants, thus their value is less
stable. `pc_wilson` uses `n / pc` to make a total.

### `POST /markers` — marker list

The client calls this endpoint for each `(tissue, cell type)` pair with
`n_markers=50` and `test=ttest`. The rows are ordered by `marker_score` in
decreasing order. Each row has `marker_score`, `specificity` and the gene id.
The cache stores only the full list of 50 markers. The client never stores a
shorter list. Thus a later caller cannot receive a truncated list.

### `POST /filters` and `GET /primary_filter_dimensions`

The client uses these endpoints to fill the tissue, cell and gene
vocabularies, and to read the current `snapshot_id`. `/filters` takes
`{"filter": {"organism_ontology_term_id": ...}}` and returns `filter_dims`
with `tissue_terms` and `cell_type_terms`. The primary dimensions endpoint uses
GET. The ids are ontology term ids (`CL:`, `UBERON:`, `ENSG`).

## 2. SQLite cache (`cellxgene.sqlite`)

The full cache is 5.3 GB with 26.9 million expression rows. The shipped slim
cache is 2.53 GB. Read §5 of [PIPELINE.md](PIPELINE.md) for the slim cache.
Schema:

```sql
CREATE TABLE cell (
    id   TEXT PRIMARY KEY,
    name TEXT NOT NULL
);
CREATE TABLE gene (
    id   TEXT PRIMARY KEY,
    name TEXT NOT NULL
);
CREATE TABLE tissue (
    id   TEXT PRIMARY KEY,
    name TEXT NOT NULL
);
CREATE TABLE expression (
    gene_id     TEXT NOT NULL REFERENCES gene(id)   ON DELETE CASCADE,
    tissue_id   TEXT NOT NULL REFERENCES tissue(id) ON DELETE CASCADE,
    cell_id     TEXT NOT NULL REFERENCES cell(id)   ON DELETE CASCADE,
    me  REAL, n INTEGER, pc REAL, tpc REAL,
    snapshot_id TEXT NOT NULL,
    PRIMARY KEY (gene_id, tissue_id, cell_id)
);
CREATE TABLE marker (
    tissue_id   TEXT NOT NULL REFERENCES tissue(id) ON DELETE CASCADE,
    cell_id     TEXT NOT NULL REFERENCES cell(id)   ON DELETE CASCADE,
    gene_id     TEXT NOT NULL REFERENCES gene(id)   ON DELETE CASCADE,
    marker_score REAL, specificity REAL,
    snapshot_id TEXT NOT NULL,
    PRIMARY KEY (tissue_id, cell_id, gene_id)
);
CREATE TABLE meta (
    key   TEXT PRIMARY KEY,
    value TEXT NOT NULL
);
```

The indexes are `idx_cell_name`, `idx_tissue_name`, `idx_gene_name`,
`idx_expression_gene (gene_id, snapshot_id)`,
`idx_expression_snapshot (snapshot_id)` and
`idx_marker_snapshot (snapshot_id)`.

The `meta` keys are:

| key | value |
|---|---|
| `organism` | `NCBITaxon:9606` |
| `snapshot_id` | pinned WMG snapshot, for example `1762972271` |

`dataIngestion/client.py` enforces these rules:

- Each write has the snapshot. The client returns a summary with a different
  snapshot without a cache write and writes a warning. On refresh, the client
  deletes the rows of the requested genes at an older snapshot. Thus a snapshot
  change cannot keep rows that block the cache.
- Missing evidence is `None`. It is never `0.0`. The current snapshot has no
  `pc = 0` row and no `NULL me/n/pc` row. A gene that a cell type does not
  express has no row. Thus a missing row shows absence. A zero does not.
- The client uses `INSERT OR REPLACE` on both tables. The client inserts the
  vocabulary rows before the expression rows and the marker rows. Thus the
  foreign keys hold.
- The reads of expression, markers, candidates (`tissue_leaves`) and the
  verification universe use the `snapshot_id` filter. The two caches contain
  exactly one snapshot.

The query helpers are `tissue_leaves(tissue)`, `ancestors(term)`, `label(term)`,
`name_for(table, id)`, `id_for(table, name)`, `find(table, text)`,
`resolve_gene(symbol)`, `gene_to_ensembl`, `ensembl_to_gene`,
`get_expression(gene_ids)` and `get_markers(tissue, cell)`.

## 3. Panel dataset on Hugging Face

The repository is `danishritonga/annotacell` (dataset). It has two roots with
the same layout:

```
panels/<dataset_id>/<tissue_slug>/panels.csv
panels/<dataset_id>/<tissue_slug>/labels.csv
panels/<dataset_id>/manifest.json
panels-intensity/...
```

`tissue_slug` is the id of the coarse tissue with `:` replaced by `_`.
Example: `UBERON:0002048` becomes `UBERON_0002048`.

### `panels.csv`

The file has one row for each `(cluster, gene)` pair. `rank` is 1 to k, ordered
by `logfc`.

| column | type | meaning |
|---|---|---|
| `cluster` | str | value of the grouping column (cluster id or cell-type id) |
| `gene` | str | Ensembl id |
| `symbol` | str | HGNC symbol for display |
| `score` | float | Wilcoxon score |
| `logfc` | float | log2 fold change, group against rest |
| `pct_group` | float | fraction of detection in the group |
| `pct_rest` | float | fraction of detection in the rest |
| `rank` | int | rank in the cluster, starts at 1 |

### `labels.csv`

The file has one row for each cluster. The label is the majority cell type of
the group.

| column | type | meaning |
|---|---|---|
| `cluster` | str | same value as in `panels.csv` |
| `tissue_id`, `tissue_name` | str | coarse tissue |
| `label_id`, `label_name` | str | ontology id and label |
| `n_majority` | int | cells with the majority label |
| `n_total` | int | cells in the cluster |
| `purity` | float | `n_majority / n_total` |

### `manifest.json` (one for each dataset)

The fields include `dataset_id`, `title`, `asset_url`, `cell_count`,
`schema_version`, `tissue`, `tissue_ids`, `assay`, `suspension_type`,
`disease`, `group_col`, `label_col`, `label_name_col`, `panel_selection`,
`blacklist_genes`, `k`, `cap`, `min_cells`, `min_purity`, `min_genes`,
`n_cells_total`, `n_cells_used`, `n_clusters`, `n_tissues`, `panel_rows`,
`unmapped_cells` and `skipped_tissues`. The file also has the timings
(`download_seconds`, `load_seconds`, `build_seconds`), `peak_rss_gb`, the
package `versions`, `created_at` and `tissues[]`. Each item in `tissues[]` has `hf_path`, `path`,
`slug`, `tissue_id`, `tissue_name`, `n_cells`, `n_clusters`, `panel_rows` and
`uploaded`.

`group_col` is the grouping column that the build used. For a dataset with
more than one tissue, the root manifest has the resolved column. The manifests
of the tissues are authoritative when they differ. A `null` value means that
the group was the label column. Thus `cluster` is equal to the cell-type id and
each group is pure.

## 4. Gene alias index (`dataIngestion/gene_aliases.json`)

`scripts/build_gene_aliases.py` makes this file from the HGNC complete set. The
script keeps only the genes in the cache vocabulary.

```json
{
  "source": "HGNC complete set",
  "url": "https://storage.googleapis.com/.../hgnc_complete_set.txt",
  "generated": "2026-12-11",
  "genes": 42040,
  "aliases": {
    "BCMA": ["ENSG00000048462"],
    "A1": ["ENSG00000033627", "ENSG00000035928", "ENSG00000049541", "ENSG00000163918"]
  }
}
```

The values are lists because an alias can be ambiguous. The resolver accepts
only a single candidate that is in the vocabulary. The file has 56,016 aliases,
54,392 of them unique, and a size of 1.69 MB.

## 5. Model artifact (`prediction/model.json`)

```json
{
  "version": 2,
  "kind": "linear",
  "features": ["pc_rel", "me_rel", "pc_sq", "me_sq", "pc_me"],
  "weights": [5.070, 22.955, -5.818, -12.781, 6.881],
  "min_present_frac": 0.6,
  "snapshot_id": "1762972271",
  "trained_on": {
    "rows": 1182, "groups": 924, "pairs": 76530, "positives": 2263,
    "tissues": 18, "datasets": 12, "collections": 11
  },
  "cache": {"genes": 6331, "expression_rows": 26913571, "pairs": 6712},
  "calibration": {
    "coverage": 0.9,
    "method": "split-conformal on the out-of-fold score margin",
    "global_q": 2.574,
    "global_rows": 924,
    "global_empirical_coverage": 0.902,
    "min_rows_per_tissue": 20,
    "per_tissue": { "UBERON:0000310": {"q": 5.268, "rows": 46} }
  },
  "evaluation": {
    "protocol": "leave-one-collection-out",
    "folds": 11,
    "pooled": {"logit": {"rows": 924, "ancestor_top1": 0.549, "...": "..."}},
    "stratified": {"logit": {"kind": {}, "purity": {}, "closure_depth": {}}}
  },
  "created_at": "2026-12-12T04:45:03Z"
}
```

`features` and `weights` use positions. The score is Σ w_i · x_i. The
predictor reads `kind`, `features`, `weights`, `min_present_frac`,
`snapshot_id` (for the warning about a training and cache mismatch) and
`calibration`.

## 6. Prediction results (`prediction/schemas.py`)

The classes are Pydantic models with `extra="ignore"`. The field names are the
JSON contract for the app and for an external caller.

### `PredictionResult`

| field | type | meaning |
|---|---|---|
| `tissue_id`, `tissue_name` | str / str? | resolved tissue |
| `input_symbols` | list[str] | genes as supplied |
| `input_genes` | list[str] | resolved Ensembl ids, no duplicates |
| `missing_genes` | list[str] | inputs that did not resolve |
| `uncached_genes` | list[str] | resolved but absent from the snapshot |
| `synonym_genes` | map[str,str] | input to canonical symbol when an alias resolved |
| `snapshot_id` | str? | snapshot that the result used |
| `min_present` | int | gate threshold |
| `n_candidates`, `n_eligible` | int | candidate counts |
| `gate_relaxed` | bool | true when the nominal gate was limited to the best attainable coverage |
| `predictions` | list[Prediction] | ranked list of length `top_n` |
| `set_cell_ids`, `set_node_id`, `set_node_name`, `set_coverage` | | calibrated set and its LCA |
| `lineage` | list[LineagePrediction] | chain that starts at the root |
| `alternatives` | list[AlternativeLineage] | top candidates outside the subtree |
| `confidence` | Confidence? | margin and coverage values |

### `Prediction`

`cell_id`, `cell_name`, `score`, the feature values (`pc_wilson`, `me_norm`,
`vote_frac`, `pc_rel`, `pc_rank`, `me_rel`, `me_rank`, `pc_unif`, `me_unif`,
`pc_weak`, `me_weak`), `n_present`, `eligible`, `rank` and `verification`.
`pc_rel` and `me_rel` are relative to the candidates in the tissue. `me_norm`
uses the maximum for each gene in the snapshot. `me_norm` is not a shipped
feature.

### `Confidence`

`margin` (top1 score minus top2 score), `n_present_ratio` (share of the input
that the winner expresses) and `vote_frac` (share of the confidently expressed
genes).

### `LineagePrediction`

`cell_id`, `cell_name`, `depth` (index in the displayed parent chain),
`support` (sum of the leaf shares), `rival` (strongest disjoint sibling),
`margin` and `is_leaf`.

### `AlternativeLineage`

`cell_id`, `cell_name`, `score`, `rank`, `lca_id`, `lca_name` and `lca_depth`
(index of the LCA on the canonical parent chain, 0 is the root).

### `Verification`

`coverage` is the matched count divided by the cache-evaluable input. It is
`None` when the API returned no marker list. `matched` is the count of hits
among the cache-evaluable inputs. `total` is the count of those inputs.
`verified`, `enrichment` and `p_value` use the cached gene universe of the
tissue. `evidence[]` has for each gene `gene_id`, `gene_symbol`, `in_markers`,
`marker_score`, `specificity` and `rank`.

## 7. Environment variables

| variable | user | meaning |
|---|---|---|
| `CELLXGENE_DB` | app, `fetch_cache.py` | path to the SQLite cache. The trainers use `--db` (default `cellxgene.sqlite`) |
| `read_only` (constructor) | app | serving opens `mode=ro`, skips DDL and migrations, and never fetches or writes markers |
| `CELLXGENE_DB_URL` | app, `fetch_cache.py` | URL of the cache download when the file is absent |
| `ANNOTACELL_MODEL` | app | path to `model.json` (default: beside the app) |
| `HF_TOKEN`, `HF_DATASET`, `HF_DATASET_PRIVATE` | panel builder, sync | upload credentials |
| `HF_SPACE`, `HF_TRANSPORT` | `scripts/sync_space.py` | Space repository and transport (`api` or `ssh`) |
| `ANNOTACELL_WORK` | panel builder | scratch directory (default `/tmp/annotacell`) |

A missing cache, a missing model and an unreadable artifact are different
states. The app shows one message for each state. It does not fail at the
import.
