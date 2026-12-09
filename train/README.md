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
uv run python -m train.m3_ranker --db cellxgene.sqlite --artifact prediction/model.json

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
(gitignored). Result on the 2026-11-24 panels (447 scored rows of 577, 12
leave-one-dataset-out folds):

| scorer | anc@1 | anc@3 | anc@5 | MRR | exact@1 |
|---|---:|---:|---:|---:|---:|
| NB `{pc_wilson, me_norm, vote_frac}` | 0.584 | 0.781 | 0.859 | 0.702 | 0.617 |
| NB `{log(pc), me_norm, vote_frac}` | 0.562 | 0.781 | 0.841 | 0.690 | 0.581 |
| `pc_wilson` alone | **0.586** | **0.810** | **0.870** | **0.710** | **0.626** |

The model does not beat the single feature; `me_norm` and `vote_frac` add
nothing once `pc` is present. Nothing from M2 ships.

## M3 ranker (implemented)

`train/m3_ranker.py` fits a linear conditional logit (listwise softmax, shared
weights), evaluates it on the same folds, and can write the serve artifact with
a conformal calibration.

```bash
# evaluate the relative-feature ranker
uv run python -m train.m3_ranker --db cellxgene.sqlite --features pc_rel,pc_rank
# write the shipped artifact (single feature, unit weight, calibrated)
uv run python -m train.m3_ranker --db cellxgene.sqlite --features pc_wilson \
    --artifact prediction/model.json --coverage 0.9
```

`pairs.parquet` carries the row-relative features computed by the shared
`score_rows`: `pc_rel` (mean `pc / max pc` per gene) and `pc_rank` (mean
percentile of `pc` per gene).

| scorer | anc@1 | anc@3 | anc@5 | MRR | exact@1 |
|---|---:|---:|---:|---:|---:|
| logit `{pc_rel, pc_rank}` | **0.609** | 0.792 | 0.859 | **0.719** | 0.653 |
| `pc_rank` alone | 0.595 | 0.794 | 0.861 | 0.713 | 0.653 |
| `pc_rel` alone | 0.595 | 0.792 | 0.864 | 0.711 | 0.631 |
| `pc_wilson` alone | 0.586 | **0.810** | **0.870** | 0.710 | 0.626 |

Paired ancestor@1 +27/−17, McNemar p = 0.174 (CI [−0.007, +0.051]); `pc_rank`
vs `pc_wilson` p = 0.70 / 0.35 (ancestor@1 / exact@1). Nested selection picked
`{pc_rel, pc_rank}` in 10/12 folds and scored 0.584 anc@1 / 0.640 exact@1 —
the gain does not survive honest selection *on this family*.

## Final model (pooled families)

The intensity family (`--panel intensity`) exposes `me` signal that the
detection-filtered family hides, so the final model pools both tables
(leave-one-dataset-out still holds out a dataset's two panels together):

```bash
uv run python -m train.m2_baseline --db cellxgene.sqlite --panel intensity
```

| arm (pooled, 1,182 rows / 921 scored) | anc@1 | anc@3 | anc@5 | MRR | exact@1 |
|---|---:|---:|---:|---:|---:|
| `{pc_rel, me_rel, me_unif, me_weak}` | **0.552** | **0.765** | 0.838 | **0.680** | **0.613** |
| `{pc_rel, me_rel, me_unif}` | 0.543 | 0.767 | 0.839 | 0.675 | 0.605 |
| `{pc_rel, me_rel}` | 0.536 | 0.763 | 0.836 | 0.671 | 0.590 |
| `pc_wilson` | 0.517 | 0.744 | 0.838 | 0.653 | 0.549 |

The set-shape terms `me_unif` (`mean/rms` of the per-gene profile, 1.0 for a
flat profile) and `me_weak` (10th percentile of that profile) lift both
families: expression 0.597/0.644 and intensity 0.508/0.585 ancestor@1/exact@1,
vs 0.586/0.626 and 0.451/0.477 for `pc_wilson`. Paired against the two-feature
arm: +23/−9 ancestor@1 (p = 0.020), +14/−3 exact@1 (p = 0.013). Nested
selection over seven arms scores 0.550/0.611. The 6-feature arm adds nothing and
is unstable (`me_unif` sd 2.4, `pc_weak` −1.2), so the 4-feature all-positive
arm ships.

Paired vs `pc_wilson`: ancestor@1 +74/−56 (p = 0.136), exact@1 +42/−23
(p = 0.025). Per family, `{pc_rel, me_rel}` is 0.588/0.635 vs 0.586/0.626 on
expression panels and 0.487/0.548 vs 0.451/0.477 on intensity panels.
`{pc_rel, me_rank}` is indistinguishable; `me_rel` is chosen for continuity.
The artifact is written by `write_artifact`: weights 4.97 (`pc_rel`), 4.88
(`me_rel`), 8.15 (`me_unif`), 1.79 (`me_weak`); conformal q = 2.703 at 0.901
coverage.

## Serve artifact

`prediction/model.json` holds the final
`{pc_rel, me_rel, me_unif, me_weak}` ranker (format
`version 2, kind: linear`): `features`, `weights` (no intercept), the snapshot,
the training table provenance, the leave-one-dataset-out evaluation, and the
conformal calibration (`global_q`, plus per-tissue `q` for tissues with >= 20
rows). It is trained on the pooled expression + intensity tables; the artifact
is written by `write_artifact` from `train.m3_ranker`. `CellTypePredictor` scores candidates with `w · x`, ranks only gated
candidates, and returns `set_cell_ids` = leaves within `q` of the top score plus
their lowest common ancestor (`set_node_id`). Serving is strict-cache by
default (`allow_network=False`): it never fetches or writes expression, so the
features are computed from exactly the pinned snapshot the model was trained on.
Genes without cached rows are reported in `uncached_genes` and excluded from the
gate, matching training.
