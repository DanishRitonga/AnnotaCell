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
  m2_baseline.py m3_ranker.py feature_search.py nested_quadratic_search.py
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

The panel builder lives in `dataIngestion/panels.py` (run with
`uv run --group panels`): H5AD -> primary-cell filter -> grouped Wilcoxon ->
`panels.csv` + `labels.csv` + `manifest.json`. It is not part of this package.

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
(`dataIngestion/marker_gene_blacklist.json`: 3,956 Ensembl IDs annotated with GO:0005840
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
leave-one-collection-out (folds are CELLxGENE collections, so datasets from one
collection stay together; `--folds dataset` reproduces the old key).
`--panel both` evaluates the union of the two panel families, which is what the
shipped model uses. No network beyond the panel download and a cached
dataset->collection index; `--refresh-panels` re-fetches it, `--rebuild`
rebuilds the pair table.

```bash
uv run python -m train.m2_baseline --db cellxgene.sqlite
```

The pair table is built with the same candidate-scoped, clamped gate the
server uses; tables cached before 2026-12-12 lack `closure_depth` and are
rebuilt automatically.

Caches `train/.cache/panels.parquet`, `pairs.parquet`, `m2_results.json`
(gitignored). Result on the 2026-11-24 panels (447 scored rows of 577, 11
collection folds; the numbers are unchanged from the 12 dataset folds):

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
# rebuild the union table from both panel families, then evaluate
uv run python -m train.m2_baseline --panel both --refresh-panels --rebuild
# write the shipped artifact: five features, fitted weights, calibrated
uv run python -m train.m3_ranker --panel both \
    --features pc_rel,me_rel,pc_sq,me_sq,pc_me \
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
(leave-one-collection-out; `--panel both` holds out a collection's datasets and panels together):

```bash
uv run python -m train.m2_baseline --db cellxgene.sqlite --panel intensity
```

Numbers in this section were computed before the 2026-12-12 gate alignment
(the current artifact is 0.549 / 0.597 on 924 rows; see [MODEL.md](../docs/MODEL.md)).
They remain valid as a comparison between arms.

| arm (pooled, 1,182 rows / 921 scored at the time) | anc@1 | anc@3 | MRR | exact@1 |
|---|---:|---:|---:|---:|
| `pc_rel+me_weak` (best of 63) | 0.558 | 0.758 | 0.683 | 0.620 |
| `pc_rel+pc_unif+me_weak` | 0.561 | 0.763 | 0.685 | 0.620 |
| `pc_rel+me_rel+me_unif+me_weak` | 0.552 | 0.765 | 0.680 | 0.613 |
| `{pc_rel, me_rel}` (a-priori two-feature, not shipped) | 0.536 | 0.763 | 0.671 | 0.590 |
| `pc_wilson` | 0.517 | 0.744 | 0.653 | 0.549 |

Set-shape terms (`*_unif` = `mean/rms` of the per-gene relative profile, 1.0
only for a flat profile; `*_weak` = 10th percentile of it) were searched
exhaustively, twice:

- **63 arms** — all non-empty subsets of `{pc,me} × {rel,unif,weak}`. Best
  exact@1 0.620 (`pc_rel+me_weak`), 52/63 above baseline. Nested selection over
  all 63: ancestor@1 0.508 / exact@1 0.542 vs 0.517 / 0.549 (p = 0.61 / 0.85).
- **298 arms** — all size-1..3 subsets of 12 features (`pc_wilson`, `pc_rel`,
  `pc_rank`, `pc_unif`, `pc_weak`, `me_norm`, `me_rel`, `me_rank`, `me_unif`,
  `me_weak`, `vote_frac`, `log_pc`). Best single arm
  `pc_wilson+pc_unif+me_weak`: ancestor@1 0.572 / exact@1 0.633; 251/298 above
  baseline. Nested selection over all 298: 0.516 / 0.577 vs 0.517 / 0.549
  (p = 1.00 / 0.124), with 12 different arms chosen in 12 folds.

Reproduce and inspect: `train/feature_search.py --grid {63,298} [--nested]`
writes `train/results/feature_search_{63,298}.csv` (one row per arm) and
`train/results/nested_selection.json` (nested summary + per-fold choices). Both
are tracked.

The best-arm figures are conditional on the arm having been picked after seeing
the scores. The nested figures are the honest estimate of the *selection
procedure*, and they tie the baseline. **Conclusion: at 921 scored rows the
search is noise-dominated**; the shipped artifact is the a-priori two-feature
arm. Shape and extended features remain implemented and selectable via
`--features`. Do not re-run arm selection until there are materially more rows
per tissue.

## Quadratic feature grid (2026-12-10)

The 298-arm grid rerun with each arm expanded to degree 2 (squares + pairwise
products of its own features), then nested selection over all 298:

```bash
uv run python -m train.nested_quadratic_search
```

| estimate | anc@1 | anc@3 | MRR | exact@1 |
|---|---:|---:|---:|---:|
| nested over 298 quadratic arms | 0.515 | 0.748 | 0.649 | 0.562 |
| fixed quadratic (5 cols, shipped) | **0.552** | **0.768** | **0.681** | **0.603** |
| fixed linear (2 cols) | 0.536 | 0.763 | 0.671 | 0.590 |
| `pc_wilson` | 0.517 | 0.744 | 0.653 | 0.549 |

Paired: nested vs fixed quadratic +56/−90 anc@1 (p = 0.006), +28/−47 exact@1
(p = 0.037); vs fixed linear p = 0.113 / 0.154; vs `pc_wilson` p = 0.94 / 0.59.
All 12 folds picked a different arm (2–9 columns). Full grid in
`train/results/feature_search_298_quadratic.csv`, nested summary in
`train/results/nested_quadratic_search.json`.

Interpretation: the quadratic expansion itself helps (+0.005 mean exact@1 over
the same arms' linear form, better in 170/298), but *choosing* an arm from the
grid does not — selection destroys the gain. The a-priori five-feature quadratic
stays. The fitter is batched (`pack_table`/`fit_columns`), which is what made
this run take 23 minutes instead of days; fits are bit-identical to the
per-row loop.

## Model classes (2026-12-10)

Fair comparison on identical folds and features — this is the first real
model-class bake-off; the earlier gen-1 marker-split numbers are not comparable.
Full table in `train/results/model_classes.csv`, nested selection in
`train/results/model_selection_nested.json`.

| model | anc@1 | exact@1 |
|---|---:|---:|
| MLP 2×16 balanced | 0.553 | 0.600 |
| **logit quadratic (shipped)** | **0.552** | **0.603** |
| MLP 1×16 balanced | 0.541 | 0.590 |
| logit pairwise | 0.540 | 0.598 |
| logistic pointwise | 0.537 | 0.590 |
| logit linear (2 feats) | 0.536 | 0.590 |
| HistGBM balanced | 0.535 | 0.581 |
| GaussianNB | 0.534 | 0.587 |
| `pc_wilson` | 0.517 | 0.549 |
| RandomForest | 0.488 | 0.501 |
| kNN (25) | 0.466 | 0.512 |
| MLP unbalanced | 0.007 | 0.000 |

Quadratic vs linear, paired: ancestor@1 +34/−20 (p = 0.076, CI [+0.000, +0.030]),
exact@1 +15/−9 (p = 0.307). Nested selection between the two: 0.547/0.592 vs
0.536/0.590 (p = 0.132/1.00), quadratic chosen 7/12 folds. Nested over nine
classes is noisy (0.535/0.577), which reflects class choice rather than the
linear-vs-quadratic question. Per family the quadratic is equal on expression
ancestor@1 (0.588), slightly lower on expression exact@1 (0.622 vs 0.635), and
clearly better on intensity (0.517/0.585 vs 0.487/0.548).

The unbalanced MLP row is a warning: 3 % positives, untuned defaults, collapsed
to the majority class. Use oversampling for neural nets here.

## Serve artifact

`prediction/model.json` holds the final `{pc_rel, me_rel, pc_sq, me_sq, pc_me}`
ranker (format
`version 2, kind: linear`): `features`, `weights` (no intercept), the snapshot,
the training table provenance, the leave-one-collection-out evaluation with
purity and label-closure strata, and the
conformal calibration (`global_q`, plus per-tissue `q` for tissues with >= 20
rows). It is trained on the pooled expression + intensity tables; the artifact
is written by `write_artifact` from `train.m3_ranker`. `CellTypePredictor` scores candidates with `w · x`, ranks only gated
candidates, and returns `set_cell_ids` = leaves within `q` of the top score plus
their lowest common ancestor (`set_node_id`). Serving is strict-cache by
default (`allow_network=False`): it never fetches or writes expression, so the
features are computed from exactly the pinned snapshot the model was trained on.
Genes without cached rows are reported in `uncached_genes` and excluded from the
gate, matching training.
