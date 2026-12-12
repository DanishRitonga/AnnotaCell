# PIPELINE — from CELLxGENE data to a served model

Four data-producing stages and one deploy stage. Everything is reproducible
from commands in this document; there is no hidden service and no GitHub Actions
workflow.

Related: [SCHEMA.md](SCHEMA.md) for every file format, [MODEL.md](MODEL.md) for
the model, [APP.md](APP.md) for serving.

```mermaid
flowchart LR
    A[CELLxGENE datasets API] -->|H5AD asset| B[panels builder]
    B -->|panels/ + panels-intensity/| C[(HF dataset<br/>danishritonga/annotacell)]
    D[WMG /query + /markers] -->|6-gene batches| E[(SQLite cache<br/>cellxgene.sqlite)]
    C --> F[train m2/m3]
    E --> F
    F -->|prediction/model.json| G[serving app]
    E -->|slim copy| H[(HF dataset<br/>annotacell-cache)]
    H -->|CELLXGENE_DB_URL| G
    G -->|sync_space.py| I[HF Space]
```

## 0. Inputs

- **Panels**: one H5AD per dataset, resolved from
  `https://api.cellxgene.cziscience.com/curation/v1/datasets` by dataset id.
- **Expression cache**: WMG `/query` and `/markers`, pinned to one snapshot
  (`1762972271` at the time of writing).
- **Gene aliases**: the HGNC complete set (public TSV, 17 MB).

## 1. Panel build (`dataIngestion/panels.py`)

Runs where the AnnData stack is available:

```bash
uv run --group panels python -m dataIngestion.panels datasets
uv run --group panels python -m dataIngestion.panels inspect --id <dataset-id>
uv run --group panels python -m dataIngestion.panels build --id <dataset-id> --panel intensity
uv run --group panels python -m dataIngestion.panels build-all --resume
```

Per dataset:

1. resolve the H5AD asset from the curation index (the 10 MB index is cached);
2. stream-download to `<work>/h5ad` with resume;
3. open `backed="r"`, keep `is_primary_data`, drop missing `unknown`/`na` group
   labels, subset, then load `raw.X` when present (keeps peak RSS in the low
   teens of GB rather than materialising `X` and `raw` together);
4. pick the grouping column — `clusters.high.res`, `clusters.low.res`,
   `integrated_snn_res.0.1`, `leiden`, `cluster`, else the cell-type column;
5. cap at 2,000 cells per group (deterministic subsample), require
   `min_cells=3`, `min_genes=200`;
6. normalise to 10k counts + `log1p`, one-vs-rest Wilcoxon. Two panel families
   share the blacklist (`dataIngestion/marker_gene_blacklist.json`, ribosomal /
   housekeeping) and differ in selection:
   - `expression` (root `panels`): `logfc >= 0.5`, `nnz >= min(25, n_cells)`,
     `pct_group >= 0.1`, `pct_rest <= 0.5`, top `k` by `logfc`;
   - `intensity` (root `panels-intensity`): `logfc >= 0.5`, `pct_rest <= 0.5`,
     **no detection floor**, top `k` by mean expression among the group's
     expressing cells;
7. map each cell to a coarse tissue through the ontology (`coarse_tissue`),
   filter to tissues the WMG reference knows, split the dataset per coarse
   tissue, and write `panels.csv`, `labels.csv`, `manifest.json` per tissue.
   Labels (`n_majority`, `n_total`, `purity`) are measured on the cells that
   survive the cap and the cell/group filters, not on discarded cells;
8. upload `panels/<dataset>/...` and the manifest; `build-all` skips datasets
   whose manifest already exists unless `--force`.

Defaults: `--k 20`, `--cap 2000`, `--min-cells 3`, `--min-genes 200`,
`--min-purity 0`. `--no-upload` keeps everything local (used for evaluation).

Failure semantics: a tissue with no usable rows raises `EmptyTissue` and is
recorded in `skipped_tissues`; the rest of the dataset still publishes. A
dataset with an unreadable asset fails as a unit and is retried on the next run.

Current dataset: 12 datasets, 22 dataset-tissue directories per family,
1,183 label rows across both roots. `panels` yields 578 clusters with genes
(577 usable pair-table rows), `panels-intensity` 605; the union table holds
1,182 rows.

## 2. Expression cache (`dataIngestion/client.py`)

```bash
uv run python scripts/fetch_all_genes.py            # genes missing from expression
uv run python scripts/fetch_all_genes.py --limit 60 # smoke
```

- Vocabulary tables are seeded from `/filters` and
  `/primary_filter_dimensions`; `meta.snapshot_id` is pinned from the first
  response.
- Genes are fetched in **batches of 6** (the API's practical limit for a rich
  response). Each batch is one `/query` call with `is_rollup=true`; rows are
  sanitised to the stored shape, FK-checked against the vocabulary, and written
  with `INSERT OR REPLACE` at the pinned snapshot.
- Missing work is computed in SQL (`marker EXCEPT expression`), so the script is
  resumable and idempotent. A failed batch costs its 6 genes for that run and is
  retried next run; failures never abort the run.
- `/markers` is fetched at 50 markers with `test=ttest` and cached; shorter
  requests are served live and never persisted.
- Snapshot mismatch: a fetched summary whose `snapshot_id` differs from
  `meta.snapshot_id` is returned sanitised and **not cached**, with a warning.

Cache build state: 26,913,571 expression rows, 6,331 genes, 874 cell types,
64 tissues, 6,712 tissue-cell pairs.

## 3. Training and evaluation (`train/`)

Requires the pair-table caches, which are rebuilt from the Hub panels:

```bash
uv run python -m train.m2_baseline --panel both --refresh-panels --rebuild
uv run python -m train.m2_baseline --panel both
uv run python -m train.m3_ranker --panel both \
  --features pc_rel,me_rel,pc_sq,me_sq,pc_me --artifact prediction/model.json
```

- `--panel both` is the union of the two families: this is what the shipped
  model is trained on. Using the default (`expression`) silently halves the
  table — always pass `both` when reproducing the artifact.
- Pair tables are cached in `train/.cache/pairs*.parquet`; row ids are prefixed
  per panel family so the union cannot collide.
- Folds are groups of the chosen key (`--folds collection` default,
  `--folds dataset` for the old protocol).
- `m3 --artifact` also writes calibration (split conformal, 90%) and the
  stratified evaluation into `prediction/model.json`.

Detailed protocol and numbers: [MODEL.md](MODEL.md) §6.

## 4. Slim cache packaging

The Space has no persistent storage, so the cache it downloads is trimmed to the
tissues the labels cover:

```python
# copy the full cache, keep the marker tissues, vacuum
marked = [r[0] for r in dst.execute("SELECT DISTINCT tissue_id FROM marker")]
dst.execute(f"DELETE FROM expression WHERE tissue_id NOT IN ({ph})", marked)
dst.execute(f"DELETE FROM marker     WHERE tissue_id NOT IN ({ph})", marked)
dst.execute(f"DELETE FROM tissue     WHERE id        NOT IN ({ph})", marked)
dst.execute("VACUUM")
```

Result: 15 tissues, 12,697,518 rows, 772 cell types, 2.53 GB, integrity
`ok`, same snapshot. Published as
`danishritonga/annotacell-cache:cellxgene-slim.sqlite` and wired into the Space
as `CELLXGENE_DB_URL`. Predictions from the slim cache are bit-identical to the
full one on every tissue it keeps (checked on bone marrow, lung, lymph node,
liver, skin).

## 5. Deploy

```bash
uv run --with "huggingface_hub>=0.27" python scripts/sync_space.py --reason "..." 
```

The script stages `space/` **plus** `prediction/` and `dataIngestion/` (the
Space repo is flat), excluding `*.sqlite`, `panels.py` and the retired
`ontology_index.json`, and uploads over the API transport
(`hf auth login` token or `HF_TOKEN`) or SSH. On the Space, the entrypoint runs
`python fetch_cache.py` before Streamlit binds, so the first visitor never pays
the download. Full details: [APP.md](APP.md).

## Invariants

| invariant | enforced by |
|---|---|
| every cache write carries the pinned snapshot | `client.get_expression`, marker insert |
| missing evidence is `None`, never `0.0` | `ExpressionMetric`, `pc` semantics |
| training and serving compute features with the same function | `score_rows` |
| no ancestors in the candidate set | `tissue_leaves` / `is_leaf` |
| no `/markers` top-k as training input | panels come from the dataset's own DE |
| dataset-level (collection-level) holdout | `leave_one_fold_out` |
| a truncated cache download cannot be used | `.part` + content-length check |

## Failure modes worth knowing

- **Stale `panels*.parquet`**: `train/.cache` survives code changes; after a
  panel rebuild run with `--refresh-panels --rebuild`.
- **`--panel expression` by accident**: half the table, different weights.
  `m3` prints `features`, `trained_on` and the fold count; check them.
- **Snapshot change**: the cache refuses to mix; the app keeps reading the old
  snapshot until it is re-fetched.
- **Batch failure**: 6 genes are lost for that run; rerun the script, it finds
  them via `EXCEPT`.
- **HF SSH**: host keys rotated 2026-12-09; use the API transport or refresh
  `known_hosts`.
