# PIPELINE — from CELLxGENE data to a served model

The pipeline has four data stages and one deployment stage. Each stage uses the
commands in this document. The pipeline has no hidden service and no GitHub
Actions workflow.

Related: [SCHEMA.md](SCHEMA.md) gives each file format. [MODEL.md](MODEL.md)
gives the model. [APP.md](APP.md) gives the app.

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

- **Panels**: one H5AD file for each dataset. The curation API
  `https://api.cellxgene.cziscience.com/curation/v1/datasets` gives the file
  for a dataset id.
- **Expression cache**: the WMG `/query` and `/markers` endpoints. The data
  uses one pinned snapshot (`1762972271` at this time).
- **Gene aliases**: the HGNC complete set (public TSV, 17 MB).

## 1. Panel build (`dataIngestion/panels.py`)

Run this stage in an environment with the AnnData stack:

```bash
uv run --group panels python -m dataIngestion.panels datasets
uv run --group panels python -m dataIngestion.panels inspect --id <dataset-id>
uv run --group panels python -m dataIngestion.panels build --id <dataset-id> --panel intensity
uv run --group panels python -m dataIngestion.panels build-all --resume
```

For each dataset, the builder does these steps:

1. Get the H5AD asset from the curation index. The index is 10 MB and the
   process caches it.
2. Download the asset to `<work>/h5ad` with resume.
3. Open the file with `backed="r"`. Keep the rows with `is_primary_data`.
   Remove the groups with a missing `unknown` or `na` label. Subset the object.
   Then load `raw.X` when it is present. This method keeps the peak RSS in the
   low teens of GB. It does not materialize `X` and `raw` together.
4. Select the grouping column. The order is `clusters.high.res`,
   `clusters.low.res`, `integrated_snn_res.0.1`, `leiden`, `cluster`, then the
   cell-type column.
5. Limit each group to 2,000 cells with a deterministic subsample. Require
   `min_cells=3` and `min_genes=200`.
6. Normalize to 10k counts and apply `log1p`. Run a one-vs-rest Wilcoxon test.
   The two panel families use the same blacklist
   (`dataIngestion/marker_gene_blacklist.json`, ribosomal and housekeeping
   genes). Their selection rules are different:
   - `expression` (root `panels`): `logfc >= 0.5`, `nnz >= min(25, n_cells)`,
     `pct_group >= 0.1`, `pct_rest <= 0.5`. The builder keeps the top `k` genes
     by `logfc`.
   - `intensity` (root `panels-intensity`): `logfc >= 0.5`, `pct_rest <= 0.5`.
     The builder does not use a detection limit. It keeps the top `k` genes by
     mean expression among the cells of the group that express the gene.
7. Map each cell to a coarse tissue with the ontology function `coarse_tissue`.
   Keep only the tissues that the WMG reference contains. Split the dataset for
   each coarse tissue. Write `panels.csv`, `labels.csv` and `manifest.json` for
   each tissue. The builder measures the labels (`n_majority`, `n_total`,
   `purity`) on the cells that remain after the cap and the cell and group
   filters. It does not measure the labels on discarded cells.
8. Upload `panels/<dataset>/...` and the manifest. `build-all` skips a dataset
   when its manifest exists, unless you use `--force`.

The defaults are `--k 20`, `--cap 2000`, `--min-cells 3`, `--min-genes 200` and
`--min-purity 0`. `--no-upload` keeps all files local. Use this option for an
evaluation.

The builder has these failure rules:

- A tissue with no usable rows raises `EmptyTissue` and goes to
  `skipped_tissues`. The other tissues of the dataset still publish.
- A dataset with an unreadable asset fails as a unit. The next run tries again.

The current dataset has 12 datasets and 22 dataset-tissue directories for each
family. It has 1,183 label rows across both roots. `panels` gives 578 clusters
with genes (577 usable pair-table rows). `panels-intensity` gives 605. The
union table has 1,182 rows.

## 2. Expression cache (`dataIngestion/client.py`)

```bash
uv run python scripts/fetch_all_genes.py            # genes missing from expression
uv run python scripts/fetch_all_genes.py --limit 60 # smoke test
```

- The client fills the vocabulary tables from `/filters` and
  `/primary_filter_dimensions`. It pins `meta.snapshot_id` from the first
  response.
- The client gets genes in **batches of 6**. This batch size is the practical
  limit of the API for a rich response. Each batch is one `/query` call with
  `is_rollup=true`. The client converts the rows to the stored shape and
  checks the foreign keys against the vocabulary. It writes the rows with
  `INSERT OR REPLACE` at the pinned snapshot.
- The script reads the missing work from SQL (`marker EXCEPT expression`).
  Thus the script can continue after a stop, and a second run has no effect. A
  failed batch loses its 6 genes for that run. The next run tries again. A
  failure does not stop the run.
- The client gets `/markers` with 50 markers and `test=ttest`, and stores the
  list in the cache. For a shorter request, the client uses the live response
  and does not store it.
- Snapshot mismatch: if the `snapshot_id` of a summary is different from
  `meta.snapshot_id`, the client returns the summary and does **not** write it
  to the cache. It writes a warning.

The cache has 26,913,571 expression rows, 6,331 genes, 874 cell types, 64
tissues and 6,712 tissue-cell pairs.

## 3. Training and evaluation (`train/`)

This stage needs the pair-table caches. The script makes them from the Hub
panels:

```bash
uv run python -m train.m2_baseline --panel both --refresh-panels --rebuild
uv run python -m train.m2_baseline --panel both
uv run python -m train.m3_ranker --panel both \
  --features pc_rel,me_rel,pc_sq,me_sq,pc_me --artifact prediction/model.json
```

- `--panel both` is the union of the two families. The shipped model uses this
  union. The default (`expression`) halves the table without a message. Always
  use `both` to reproduce the artifact.
- The pair tables are in `train/.cache/pairs*.parquet`. The row ids have a
  prefix for each panel family. Thus the union cannot have a collision.
- A fold is one group of the selected key. The default is
  `--folds collection`. Use `--folds dataset` for the old protocol.
- `m3 --artifact` also writes the calibration (split conformal, 90%) and the
  strata evaluation to `prediction/model.json`.

Read [MODEL.md](MODEL.md) §6 for the protocol and the numbers.

## 4. Slim cache

The Space has no persistent storage. Thus the cache that it downloads contains
only the tissues that the labels use:

```python
# copy the full cache, keep the marker tissues, vacuum
marked = [r[0] for r in dst.execute("SELECT DISTINCT tissue_id FROM marker")]
dst.execute(f"DELETE FROM expression WHERE tissue_id NOT IN ({ph})", marked)
dst.execute(f"DELETE FROM marker     WHERE tissue_id NOT IN ({ph})", marked)
dst.execute(f"DELETE FROM tissue     WHERE id        NOT IN ({ph})", marked)
dst.execute("VACUUM")
```

The result has 15 tissues, 12,697,518 rows, 772 cell types and a size of
2.53 GB. The integrity check gives `ok`. The snapshot is the same. The file is
published as `danishritonga/annotacell-cache:cellxgene-slim.sqlite` and the
Space uses it as `CELLXGENE_DB_URL`. The predictions from the slim cache are
bit-identical to the predictions from the full cache on each tissue that it
keeps. The check used bone marrow, lung, lymph node, liver and skin.

## 5. Deployment

```bash
uv run --with "huggingface_hub>=0.27" python scripts/sync_space.py --reason "..."
```

The script stages `backend/` **and** `prediction/` and `dataIngestion/`. The
deployment files go to the Space root. The code goes to `backend/` at the Space
root. The Space repository is flat. The script excludes `*.sqlite`, `panels.py`
and the retired `ontology_index.json`. It uploads through the API transport (an
`hf auth login` token or `HF_TOKEN`) or through SSH. On the Space, the
entrypoint runs `python -m backend.fetch_cache` before the app starts. Thus the
first visitor does not wait for the download. Read [APP.md](APP.md) for the
full procedure.

## Invariants

| invariant | enforcement |
|---|---|
| each cache write has the pinned snapshot | `client.get_expression`, marker insert |
| missing evidence is `None`, never `0.0` | `ExpressionMetric`, `pc` definition |
| training and serving use the same feature function | `score_rows` |
| no ancestor in the candidate set | `tissue_leaves` / `is_leaf` |
| no `/markers` top-k as training input | the panels come from the DE test of the dataset |
| holdout at dataset (collection) level | `leave_one_fold_out` |
| a truncated cache download is not usable | `.part` and content-length check |

## Failure modes

- **Stale `panels*.parquet`**: `train/.cache` stays after a code change. After a
  panel rebuild, use `--refresh-panels --rebuild`.
- **Accidental `--panel expression`**: the table is half size and the weights
  are different. `m3` prints `features`, `trained_on` and the fold count.
  Check these values.
- **Snapshot change**: the cache does not mix snapshots. The app reads the old
  snapshot until a new fetch.
- **Batch failure**: the run loses 6 genes. Run the script again. It finds the
  genes with `EXCEPT`.
- **HF SSH**: the host keys changed on 2026-12-09. Use the API transport or
  update `known_hosts`.
