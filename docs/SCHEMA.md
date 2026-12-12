# SCHEMA — data formats and interfaces

Everything that crosses a boundary: the CELLxGENE API payloads consumed, the
SQLite cache, the panel dataset on Hugging Face, the alias index, the model
artifact, and the prediction result objects. Units and null rules are stated
where they matter.

Related: [MODEL.md](MODEL.md), [PIPELINE.md](PIPELINE.md), [APP.md](APP.md).

## 1. CELLxGENE WMG API

Base: `https://api.cellxgene.cziscience.com/wmg/v2`. Organism is pinned to
`NCBITaxon:9606`.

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

Response nesting: `expression_summary[gene][tissue][cell].aggregated`, with
per-cell-type labels under `term_id_labels.cell_types` and one top-level
`snapshot_id`. Each `aggregated` block carries

| field | type | meaning |
|---|---|---|
| `me` | float | mean expression over the cell type's cells |
| `n` | int | number of cells in the cell type expressing the gene |
| `pc` | float | **fraction in [0,1]** of the cell type's cells expressing the gene |
| `tpc` | float | fraction of the tissue's cells that are this cell type |
| `snapshot_id` | int/string | snapshot the row belongs to |

`is_rollup=true` adds ancestors of a cell type as rows: their `me`/`n`/`pc` are
subtree aggregates. The cache stores them as-is; inference and training drop
them via `tissue_leaves`.

For a leaf row, `n / pc` recovers the cell type's cell count up to a few
percent (rollup rows aggregate descendants and are far less stable), which is
how `pc_wilson` forms a total.

### `POST /markers` — marker list

Called per `(tissue, cell type)` with `n_markers=50` and `test=ttest`. Rows are
ordered by `marker_score` descending; each has `marker_score`, `specificity` and
the gene id. Only the full 50-marker list is cached — a shorter request is never
persisted, so a future caller cannot be served a truncated list.

### `POST /filters` and `GET /primary_filter_dimensions`

Used to seed the tissue/cell/gene vocabularies and to read the current
`snapshot_id`. `/filters` takes `{"filter": {"organism_ontology_term_id": ...}}`
and returns `filter_dims` with `tissue_terms` and `cell_type_terms`; the
primary dimensions endpoint is a GET. Ids are ontology term ids (`CL:`,
`UBERON:`, `ENSG`).

## 2. SQLite cache (`cellxgene.sqlite`)

The full cache is 5.3 GB / 26.9M expression rows; the shipped slim cache is
2.53 GB (see §5). Schema:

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

Indexes: `idx_cell_name`, `idx_tissue_name`, `idx_gene_name`,
`idx_expression_gene (gene_id, snapshot_id)`,
`idx_expression_snapshot (snapshot_id)`, `idx_marker_snapshot (snapshot_id)`.

- `meta` keys:

| key | value |
|---|---|
| `organism` | `NCBITaxon:9606` |
| `snapshot_id` | pinned WMG snapshot, e.g. `1762972271` |

Rules enforced by `dataIngestion/client.py`:

- Every write carries the snapshot; a fetched summary with a different snapshot
  is returned without caching and logs a warning. On refresh, rows of the
  requested genes at any older snapshot are deleted, so a snapshot change cannot
  strand rows that make a gene set un-cacheable.
- Missing evidence is `None`, never `0.0`. The current snapshot contains no
  `pc = 0` or `NULL me/n/pc` rows: a gene the cell type does not express has no
  row at all, so absence is represented by missing rows, not by zeros.
- `INSERT OR REPLACE` on both tables; vocabulary rows are inserted before
  expression/marker rows so foreign keys hold.
- Reads of expression, markers, candidates (`tissue_leaves`) and the
  verification universe are filtered by `snapshot_id`; the two caches currently
  hold exactly one snapshot.

Query helpers: `tissue_leaves(tissue)`, `ancestors(term)`, `label(term)`,
`name_for(table, id)`, `id_for(table, name)`, `find(table, text)`,
`resolve_gene(symbol)`, `gene_to_ensembl`, `ensembl_to_gene`,
`get_expression(gene_ids)`, `get_markers(tissue, cell)`.

## 3. Panel dataset on Hugging Face

Repo: `danishritonga/annotacell` (dataset), two roots with identical layout:

```
panels/<dataset_id>/<tissue_slug>/panels.csv
panels/<dataset_id>/<tissue_slug>/labels.csv
panels/<dataset_id>/manifest.json
panels-intensity/...
```

`tissue_slug` is the coarse tissue ontology id with `:` replaced by `_`
(`UBERON:0002048` → `UBERON_0002048`).

### `panels.csv`

One row per `(cluster, gene)`; `rank` is 1..k by `logfc`.

| column | type | meaning |
|---|---|---|
| `cluster` | str | the grouping column value (cluster id or cell-type id) |
| `gene` | str | Ensembl id |
| `symbol` | str | HGNC symbol for display |
| `score` | float | Wilcoxon score |
| `logfc` | float | log2 fold change, group vs rest |
| `pct_group` | float | detection fraction within the group |
| `pct_rest` | float | detection fraction in the rest |
| `rank` | int | 1-based rank within the cluster |

### `labels.csv`

One row per cluster: the label is the majority cell type of the group.

| column | type | meaning |
|---|---|---|
| `cluster` | str | matches `panels.csv` |
| `tissue_id`, `tissue_name` | str | coarse tissue |
| `label_id`, `label_name` | str | ontology id and label |
| `n_majority` | int | cells carrying the majority label |
| `n_total` | int | cells in the cluster |
| `purity` | float | `n_majority / n_total` |

### `manifest.json` (per dataset)

Fields include `dataset_id`, `title`, `asset_url`, `cell_count`,
`schema_version`, `tissue`, `tissue_ids`, `assay`, `suspension_type`,
`disease`, `group_col`, `label_col`, `label_name_col`, `panel_selection`,
`blacklist_genes`, `k`, `cap`, `min_cells`, `min_purity`, `min_genes`,
`n_cells_total`, `n_cells_used`, `n_clusters`, `n_tissues`, `panel_rows`,
`unmapped_cells`, `skipped_tissues`, timings (`download_seconds`,
`load_seconds`, `build_seconds`), `peak_rss_gb`, package `versions`,
`created_at`, and `tissues[]` with `hf_path`, `path`, `slug`, `tissue_id`,
`tissue_name`, `n_cells`, `n_clusters`, `panel_rows`, `uploaded`.

`group_col` records the grouping column actually used; for a multi-tissue
dataset the root manifest carries the resolved column (the per-tissue manifests
are authoritative when they differ), and `null` means the group was the label
column itself, so `cluster` equals the cell-type id and every group is pure by
construction.

## 4. Gene alias index (`dataIngestion/gene_aliases.json`)

Built by `scripts/build_gene_aliases.py` from the HGNC complete set, filtered to
the cache's gene vocabulary.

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

Values are lists because aliases can be ambiguous; the resolver accepts only a
single candidate present in the vocabulary. 56,016 aliases, 54,392 unique,
1.69 MB.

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

`features` and `weights` are positional: score = Σ w_i · x_i. The predictor
reads `kind`, `features`, `weights`, `min_present_frac`, `snapshot_id` (for the
training/cache mismatch warning) and `calibration`.

## 6. Prediction results (`prediction/schemas.py`)

Pydantic models, `extra="ignore"`. Field names are the JSON contract used by the
app and any external caller.

### `PredictionResult`

| field | type | meaning |
|---|---|---|
| `tissue_id`, `tissue_name` | str / str? | resolved tissue |
| `input_symbols` | list[str] | genes as supplied |
| `input_genes` | list[str] | resolved Ensembl ids, deduplicated |
| `missing_genes` | list[str] | inputs that did not resolve |
| `uncached_genes` | list[str] | resolved but absent from the snapshot |
| `synonym_genes` | map[str,str] | input → canonical symbol when an alias resolved |
| `snapshot_id` | str? | snapshot used |
| `min_present` | int | gate threshold |
| `n_candidates`, `n_eligible` | int | candidate counts |
| `gate_relaxed` | bool | true when the nominal gate was clamped to the best attainable coverage |
| `predictions` | list[Prediction] | ranked, length `top_n` |
| `set_cell_ids`, `set_node_id`, `set_node_name`, `set_coverage` | | calibrated set and its LCA |
| `lineage` | list[LineagePrediction] | root-first chain |
| `alternatives` | list[AlternativeLineage] | winners outside the subtree |
| `confidence` | Confidence? | margin and coverage signals |

### `Prediction`

`cell_id`, `cell_name`, `score`, the feature values (`pc_wilson`, `me_norm`,
`vote_frac`, `pc_rel`, `pc_rank`, `me_rel`, `me_rank`, `pc_unif`, `me_unif`,
`pc_weak`, `me_weak`), `n_present`, `eligible`, `rank`, `verification`.
`pc_rel`/`me_rel` are relative to the tissue's candidates; `me_norm` uses the
snapshot-wide per-gene maximum and is not a shipped feature.

### `Confidence`

`margin` (top1 − top2 raw score), `n_present_ratio` (winner's expressed share of
the input), `vote_frac` (winner's share of confidently expressed genes).

### `LineagePrediction`

`cell_id`, `cell_name`, `depth` (index in the displayed parent chain), `support`
(summed leaf share), `rival` (strongest disjoint sibling), `margin`, `is_leaf`.

### `AlternativeLineage`

`cell_id`, `cell_name`, `score`, `rank`, `lca_id`, `lca_name`, `lca_depth`
(index of the LCA along the canonical parent chain, 0 = root).

### `Verification`

`coverage` (matched / cache-evaluable input, `None` when the API returned no
marker list), `matched` (hits among cache-evaluable inputs), `total` (count of
those inputs), `verified`, `enrichment` and `p_value` against the tissue's cached
gene universe, `evidence[]` with per gene `gene_id`, `gene_symbol`, `in_markers`,
`marker_score`, `specificity`, `rank`.

## 7. Environment contract

| variable | consumer | meaning |
|---|---|---|
| `CELLXGENE_DB` | app, `fetch_cache.py` | path to the SQLite cache; the trainers take `--db` (default `cellxgene.sqlite`) |
| `read_only` (constructor) | app | serving opens `mode=ro`, skips DDL/migrations, never fetches or writes markers |
| `CELLXGENE_DB_URL` | app, `fetch_cache.py` | URL to download the cache when absent |
| `ANNOTACELL_MODEL` | app | path to `model.json` (default: beside the app) |
| `HF_TOKEN`, `HF_DATASET`, `HF_DATASET_PRIVATE` | panel builder, sync | upload credentials |
| `HF_SPACE`, `HF_TRANSPORT` | `scripts/sync_space.py` | Space repo and transport (`api` / `ssh`) |
| `ANNOTACELL_WORK` | panel builder | scratch root (default `/tmp/annotacell`) |

Missing cache, missing model and an unreadable artifact are distinct states: the
app renders a message per state instead of failing at import.
