# train/

Offline panel generation and model training. Scanpy and the CELLxGENE Census
client are declared as a **non-default dependency group** in the root
`pyproject.toml`; they are not runtime dependencies.

## Layout

```
pyproject.toml      # one project, one lock; [dependency-groups].train
uv.lock
train/              # this package; run with python -m
  __init__.py
  build_panels.py
```

There is no second `pyproject.toml`, no second `uv.lock`, and no workspace.
The repository uses Python 3.13: scanpy depends on numba and `cellxgene-census`
pulls tiledbsoma, both of which ship cp312/cp313 wheels and no cp314. The
runtime itself only needs 3.12 (numpy); 3.13 is the joint floor.

## Runtime and training environments

```bash
# runtime only (the train group is not installed by default)
uv sync
uv run python -m prediction.train --db cellxgene.sqlite

# same venv, training included
uv run --group train python -m train.<script>
```

If scanpy must never coexist with the runtime environment, use a second
environment from the same lock:

```bash
UV_PROJECT_ENVIRONMENT=.venv-train uv sync --group train
UV_PROJECT_ENVIRONMENT=.venv-train uv run --group train python -m train.<script>
```

The first script to add here is the panel builder (`train/build_panels.py`):
Census/h5ad -> QC -> Leiden -> Wilcoxon -> `cluster,gene,score` + majority
label + manifest.

`.venv/` and `.venv-train/` are gitignored.

## Importing the runtime code

No bootstrap is needed. Run from the repository root with `python -m`, which
puts the root on `sys.path`:

```python
from dataIngestion.client import CellxGeneClient
from prediction.features import score_rows
```

## Data flow

- **panels + labels**: built here. Read a cell-level dataset (Census or h5ad),
  QC, normalize/log1p, cluster (Leiden), Wilcoxon DE, majority cell-type label
  and purity. Emit `cluster,gene,score` plus a label table.
- **features**: fetched through the runtime `CellxGeneClient` (`/query`) for the
  panel genes and the dataset's tissue — the same path used at serving. Do not
  recompute `me`/`pc`/`n`/`tpc` with scanpy; that reintroduces train/serve skew.
- **`/markers`**: verification and priors only. Never the panel source and never
  the label source; that is what made the previous benchmark circular.

Record a manifest per run (dataset id, snapshot, tissue, n cells, donors,
label source, panel K, gene coverage). The cache is mutable: prediction and
verification write through, so "same snapshot" does not mean "same inputs".

## Panel selection (ETL-side)

The Space builder now applies the ribosome/mitochondrion blacklist
(`space/marker_gene_blacklist.json`: 3,956 Ensembl IDs annotated with GO:0005840
and GO:0005739, 1,998 human and 1,958 mouse, grouped by organism) and keeps
`logFC >= 0.5`, `nnz >= min(25, n_cells)`,
`pct_group >= 0.1`, and `pct_rest <= 0.5`, ranked by `logFC`, top `k` per cluster.
Panels are written per coarse tissue under `panels/{dataset_id}/{tissue_slug}/`,
because a single dataset can mix tissues and the tissue is a mandatory model
prior. Each directory holds `panels.csv`
(`cluster,gene,symbol,score,logfc,pct_group,pct_rest,rank`), `labels.csv`
(`cluster,tissue_id,tissue_name,label_id,label_name,n_majority,n_total,purity`),
and `manifest.json`; the dataset root `manifest.json` lists the tissues.
Train on `(dataset, tissue, cluster)` rows, fetching features for that tissue.

Training should not re-filter genes. It should only drop small or mixed
clusters using the labels (`n_total`, `purity`) and the number of panel genes
per cluster.

## Reference join (required)

Before training, join every `(tissue_id, label_id)` to the `expression` table and
drop rows with no reference row — `tissue_leaves(tissue_id)` cannot contain a
label the matrix lacks, so those rows have no features and poison the fit.
Measured on the 2026-11-24 panels: 475/578 rows (82%) resolve; 78 of the 82
missing labels exist under other tissues, 4 are absent from WMG entirely.
Coverage is complete for 15/22 tissue panels but near-zero for the metatissue
splits (`nervous system` 1/59, `hindlimb` 11/30, `sensory system` 7/18,
`omentum` 8/15). Report the dropped fraction per dataset in the run manifest;
a panel below ~50% coverage is not trainable as-is.

## M2 baseline (implemented)

`train/m2_baseline.py` reads the Hub panels, joins labels to the local `/query`
cache, builds one `(cluster, candidate)` feature table, and evaluates with
leave-one-dataset-out. No network beyond the panel download; `--refresh-panels`
re-fetches it, `--rebuild` rebuilds the pair table.

```bash
uv run python -m train.m2_baseline --db cellxgene.sqlite
```

Caches `train/.cache/panels.parquet`, `pairs.parquet`, `m2_results.json`
(gitignored). Result on the 2026-11-24 panels (395 scored rows, 12 folds):

| scorer | anc@1 | anc@3 | anc@5 | MRR | exact@1 |
|---|---:|---:|---:|---:|---:|
| NB `{pc_wilson, me_norm, vote_frac}` | 0.585 | 0.797 | 0.868 | 0.708 | 0.629 |
| NB `{log(pc), me_norm, vote_frac}` | 0.575 | 0.792 | 0.856 | 0.703 | 0.589 |
| `pc_wilson` alone | **0.592** | **0.818** | **0.876** | **0.717** | **0.640** |

The model does not beat the single feature: adding `me_norm` or `vote_frac`
lowers every metric. Do not ship this model.

## M3 ranker (implemented)

`train/m3_ranker.py` fits a linear conditional logit (listwise softmax, shared
weights) on the same cached pair table and folds. `--features` selects the arm.

```bash
uv run python -m train.m3_ranker --db cellxgene.sqlite
```

`pairs.parquet` also carries three row-relative specificity transforms computed
in `build_table`, per gene and among the tissue's candidates: `pc_rel` (mean
`pc / max pc`), `pc_rank` (mean percentile of `pc`) and `pc_win` (share of genes
where the candidate is the top expresser).

| scorer | anc@1 | anc@3 | anc@5 | MRR | exact@1 |
|---|---:|---:|---:|---:|---:|
| logit `{pc_rel, pc_rank}` | **0.625** | 0.803 | 0.871 | **0.734** | **0.665** |
| `pc_rel` alone | 0.610 | 0.797 | 0.873 | 0.724 | 0.650 |
| `pc_rank` alone | 0.600 | 0.808 | 0.876 | 0.722 | 0.665 |
| `pc_wilson` alone | 0.592 | **0.818** | **0.876** | 0.717 | 0.640 |

Nested selection chose `{pc_rel, pc_rank}` in all 12 outer folds and scored the
same, so the gain is not arm-selection bias. Paired ancestor@1 +23/−10,
McNemar p = 0.035, bootstrap CI [+0.005, +0.063]. The gain is at the top:
anc@3/@5 do not improve. Serve-time features and conformal calibration are
still missing, so nothing is shippable yet.
