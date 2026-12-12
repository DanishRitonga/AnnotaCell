# train/

This directory contains the offline panel generation and the model training.
Scanpy and the CELLxGENE Census client are in a **non-default dependency
group** in the root `pyproject.toml`. They are not runtime dependencies.

## Contents

```
pyproject.toml      # one project, one lock; [dependency-groups].train
uv.lock
train/              # this package; run with python -m
  __init__.py
  m2_baseline.py m3_ranker.py feature_search.py nested_quadratic_search.py
```

The repository has no second `pyproject.toml`, no second `uv.lock` and no
workspace. The repository uses Python 3.13. Scanpy needs numba. The
`cellxgene-census` package needs tiledbsoma. Both packages have cp312 and
cp313 wheels, and no cp314 wheels. The runtime needs only 3.12 (numpy). Thus
3.13 is the common minimum.

## Runtime and training environments

```bash
# runtime only (the train group is not installed by default)
uv sync
uv run python -m train.m3_ranker --db cellxgene.sqlite --artifact prediction/model.json

# same venv, training included
uv run --group train python -m train.<script>
```

If scanpy must not be in the runtime environment, use a second environment
from the same lock:

```bash
UV_PROJECT_ENVIRONMENT=.venv-train uv sync --group train
UV_PROJECT_ENVIRONMENT=.venv-train uv run --group train python -m train.<script>
```

The panel builder is in `dataIngestion/panels.py`. Run it with
`uv run --group panels`. It does the H5AD load, the primary-cell filter, the
grouped Wilcoxon test and the writes of `panels.csv`, `labels.csv` and
`manifest.json`. It is not part of this package.

Git ignores `.venv/` and `.venv-train/`.

## Import the runtime code

No bootstrap is necessary. Run from the repository root with `python -m`. This
command adds the root to `sys.path`.

```python
from dataIngestion.client import CellxGeneClient
from prediction.features import score_rows
```

## Data flow

- **Panels and labels**: this package reads a cell-level dataset (Census or
  h5ad). It does the QC, the normalization and `log1p`, the clustering
  (Leiden), the Wilcoxon DE test, the majority cell-type label and the purity.
  It writes `cluster,gene,score` and a label table.
- **Features**: the code gets the features through the runtime
  `CellxGeneClient` (`/query`) for the panel genes and the tissue of the
  dataset. This is the same path as serving. Do not calculate `me`, `pc`, `n`
  or `tpc` again with scanpy. That step makes a difference between training
  and serving.
- **`/markers`**: use it only for verification and priors. Never use it as the
  panel source or the label source. That use made the previous benchmark
  circular.

Write a manifest for each run. The manifest contains the dataset id, the
snapshot, the tissue, the cell count, the donors, the label source, the panel
`K` and the gene coverage. The cache is mutable. Prediction and verification
write to it. Thus "same snapshot" does not mean "same inputs".

## Panel selection (ETL side)

The builder applies the ribosome and mitochondrion blacklist
(`dataIngestion/marker_gene_blacklist.json`). The file has 3,956 Ensembl ids
with GO:0005840 and GO:0005739 annotations: 1,998 human ids and 1,958 mouse
ids, grouped by organism. The builder keeps `logFC >= 0.5`,
`nnz >= min(25, n_cells)`, `pct_group >= 0.1` and `pct_rest <= 0.5`. It ranks
by `logFC` and keeps the top `k` genes for each cluster.

The builder writes the panels for each coarse tissue under
`panels/{dataset_id}/{tissue_slug}/`. One dataset can contain more than one
tissue, and the tissue is a mandatory model input. Each directory has
`panels.csv` (`cluster,gene,symbol,score,logfc,pct_group,pct_rest,rank`),
`labels.csv`
(`cluster,tissue_id,tissue_name,label_id,label_name,n_majority,n_total,purity`)
and `manifest.json`. The root `manifest.json` of the dataset lists the tissues.
Train on rows of `(dataset, tissue, cluster)`. Get the features for that
tissue.

The training must not filter genes again. It must drop only small or mixed
clusters. Use the labels (`n_total`, `purity`) and the panel gene count for
each cluster for this step.

## Reference join (mandatory)

Before the training, join each `(tissue_id, label_id)` to the `expression`
table. Drop the rows without a reference row. `tissue_leaves(tissue_id)` cannot
contain a label that the matrix does not have. Such rows have no features and
make the fit incorrect.

The measurement on the 2026-11-24 panels found that 475 of 578 rows (82%)
resolve. 78 of the 82 missing labels exist under other tissues. 4 labels are
absent from WMG. Coverage is complete for 15 of the 22 tissue panels. Coverage
is near zero for the metatissue splits: `nervous system` 1/59, `hindlimb`
11/30, `sensory system` 7/18 and `omentum` 8/15. Report the dropped fraction
for each dataset in the run manifest. A panel below approximately 50% coverage
is not trainable as it is.

## M2 baseline (implemented)

`train/m2_baseline.py` reads the Hub panels. It joins the labels to the local
`/query` cache. It builds one `(cluster, candidate)` feature table and
evaluates with leave-one-collection-out. A fold is one CELLxGENE collection,
thus the datasets of one collection stay together. `--folds dataset`
reproduces the old key. `--panel both` evaluates the union of the two panel
families. The shipped model uses this union. The script uses the network only
for the panel download and for a cached dataset-to-collection index.
`--refresh-panels` downloads the panels again. `--rebuild` builds the pair
table again.

```bash
uv run python -m train.m2_baseline --db cellxgene.sqlite
```

The pair table uses the same candidate-scoped, limited gate as the server.
Tables from before 2026-12-12 have no `closure_depth` column. The script builds
such tables again automatically.

The caches are `train/.cache/panels.parquet`, `pairs.parquet` and
`m2_results.json`. Git ignores this directory. The result on the 2026-11-24
panels has 447 scored rows of 577 and 11 collection folds. The numbers are the
same as with the 12 dataset folds:

| scorer | anc@1 | anc@3 | anc@5 | MRR | exact@1 |
|---|---:|---:|---:|---:|---:|
| NB `{pc_wilson, me_norm, vote_frac}` | 0.584 | 0.781 | 0.859 | 0.702 | 0.617 |
| NB `{log(pc), me_norm, vote_frac}` | 0.562 | 0.781 | 0.841 | 0.690 | 0.581 |
| `pc_wilson` alone | **0.586** | **0.810** | **0.870** | **0.710** | **0.626** |

The model does not beat the single feature. `me_norm` and `vote_frac` add
nothing when `pc` is present. M2 ships nothing.

## M3 ranker (implemented)

`train/m3_ranker.py` fits a linear conditional logit. It uses a listwise
softmax with shared weights. It evaluates the model on the same folds. It can
write the serve artifact with a conformal calibration.

```bash
# rebuild the union table from both panel families, then evaluate
uv run python -m train.m2_baseline --panel both --refresh-panels --rebuild
# write the shipped artifact: five features, fitted weights, calibrated
uv run python -m train.m3_ranker --panel both \
    --features pc_rel,me_rel,pc_sq,me_sq,pc_me \
    --artifact prediction/model.json --coverage 0.9
```

`pairs.parquet` has the row-relative features from the shared `score_rows`
function. `pc_rel` is the mean of `pc / max pc` for each gene. `pc_rank` is the
mean percentile of `pc` for each gene.

| scorer | anc@1 | anc@3 | anc@5 | MRR | exact@1 |
|---|---:|---:|---:|---:|---:|
| logit `{pc_rel, pc_rank}` | **0.609** | 0.792 | 0.859 | **0.719** | 0.653 |
| `pc_rank` alone | 0.595 | 0.794 | 0.861 | 0.713 | 0.653 |
| `pc_rel` alone | 0.595 | 0.792 | 0.864 | 0.711 | 0.631 |
| `pc_wilson` alone | 0.586 | **0.810** | **0.870** | 0.710 | 0.626 |

Paired ancestor@1: +27/−17, McNemar p = 0.174 (CI [−0.007, +0.051]).
`pc_rank` against `pc_wilson`: p = 0.70 / 0.35 (ancestor@1 / exact@1). Nested
selection selected `{pc_rel, pc_rank}` in 10 of 12 folds and gave 0.584 anc@1
and 0.640 exact@1. The gain does not stay after an honest selection on this
family.

## Final model (pooled families)

The intensity family (`--panel intensity`) shows `me` signal that the
detection-filtered family hides. Thus the final model pools both tables. The
protocol is leave-one-collection-out. `--panel both` holds out the datasets and
the panels of one collection together.

```bash
uv run python -m train.m2_baseline --db cellxgene.sqlite --panel intensity
```

The numbers in this section were calculated before the gate alignment of
2026-12-12. The current artifact gives 0.549 / 0.597 on 924 rows. Read
[MODEL.md](../docs/MODEL.md). The numbers stay valid as a comparison of the
arms.

| arm (pooled, 1,182 rows / 921 scored at the time) | anc@1 | anc@3 | MRR | exact@1 |
|---|---:|---:|---:|---:|
| `pc_rel+me_weak` (best of 63) | 0.558 | 0.758 | 0.683 | 0.620 |
| `pc_rel+pc_unif+me_weak` | 0.561 | 0.763 | 0.685 | 0.620 |
| `pc_rel+me_rel+me_unif+me_weak` | 0.552 | 0.765 | 0.680 | 0.613 |
| `{pc_rel, me_rel}` (a-priori two-feature, not shipped) | 0.536 | 0.763 | 0.671 | 0.590 |
| `pc_wilson` | 0.517 | 0.744 | 0.653 | 0.549 |

The search tested the set-shape terms in two complete runs. `*_unif` is the
mean divided by the rms of the relative profile for each gene. It is 1.0 only
for a flat profile. `*_weak` is the 10th percentile of that profile.

- **63 arms**: all non-empty subsets of `{pc,me} × {rel,unif,weak}`. The best
  exact@1 is 0.620 (`pc_rel+me_weak`). 52 of 63 arms are above the baseline.
  Nested selection over all 63 gives ancestor@1 0.508 and exact@1 0.542,
  against 0.517 and 0.549 (p = 0.61 / 0.85).
- **298 arms**: all subsets of size 1 to 3 from 12 features (`pc_wilson`,
  `pc_rel`, `pc_rank`, `pc_unif`, `pc_weak`, `me_norm`, `me_rel`, `me_rank`,
  `me_unif`, `me_weak`, `vote_frac`, `log_pc`). The best single arm is
  `pc_wilson+pc_unif+me_weak`: ancestor@1 0.572 and exact@1 0.633. 251 of 298
  arms are above the baseline. Nested selection over all 298 gives 0.516 and
  0.577, against 0.517 and 0.549 (p = 1.00 / 0.124). 12 different arms are
  selected in the 12 folds.

To reproduce and inspect these results, run
`train/feature_search.py --grid {63,298} [--nested]`. The script writes
`train/results/feature_search_{63,298}.csv` (one row for each arm) and
`train/results/nested_selection.json` (the nested summary and the selected arm
for each fold). The repository tracks both files.

The best-arm values are conditional on the selection of the arm after the
score review. The nested values are the honest estimate of the *selection
procedure*. They are equal to the baseline. **Conclusion: at 921 scored rows
the search is noise.** The shipped artifact is the a-priori two-feature arm.
The shape features and the extended features are still in the code. You can
select them with `--features`. Do not run the arm selection again until the
rows for each tissue increase materially.

## Quadratic feature grid (2026-12-10)

The 298-arm grid was run again with each arm expanded to degree 2. The
expansion adds the squares and the pairwise products of the features of the
arm. Then nested selection ran over all 298 arms:

```bash
uv run python -m train.nested_quadratic_search
```

| estimate | anc@1 | anc@3 | MRR | exact@1 |
|---|---:|---:|---:|---:|
| nested over 298 quadratic arms | 0.515 | 0.748 | 0.649 | 0.562 |
| fixed quadratic (5 columns, shipped) | **0.552** | **0.768** | **0.681** | **0.603** |
| fixed linear (2 columns) | 0.536 | 0.763 | 0.671 | 0.590 |
| `pc_wilson` | 0.517 | 0.744 | 0.653 | 0.549 |

Paired: nested against fixed quadratic gives +56/−90 anc@1 (p = 0.006) and
+28/−47 exact@1 (p = 0.037). Against fixed linear: p = 0.113 / 0.154. Against
`pc_wilson`: p = 0.94 / 0.59. All 12 folds selected a different arm (2 to 9
columns). The full grid is in
`train/results/feature_search_298_quadratic.csv`. The nested summary is in
`train/results/nested_quadratic_search.json`.

The quadratic expansion helps: the mean exact@1 is +0.005 against the linear
form of the same arms, and the quadratic is better in 170 of 298 arms. The
selection of an arm from the grid does not help. The selection removes the
gain. Keep the a-priori five-feature quadratic. The fitter is batched
(`pack_table`/`fit_columns`). This method made the run take 23 minutes instead
of days. The fits are bit-identical to the per-row loop.

## Model classes (2026-12-10)

This comparison uses the same folds and the same features. It is the first
real model-class comparison. The earlier gen-1 marker-split numbers are not
comparable. The full table is in `train/results/model_classes.csv`. The nested
selection is in `train/results/model_selection_nested.json`.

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

Quadratic against linear, paired: ancestor@1 +34/−20 (p = 0.076, CI
[+0.000, +0.030]), exact@1 +15/−9 (p = 0.307). Nested selection between the two
gives 0.547/0.592 against 0.536/0.590 (p = 0.132/1.00). The quadratic is
selected in 7 of 12 folds. Nested selection over nine classes is noisy
(0.535/0.577). This value shows the class selection, not the question of
linear against quadratic. For each family, the quadratic is equal on expression
ancestor@1 (0.588). It is slightly lower on expression exact@1 (0.622 against
0.635). It is clearly better on intensity (0.517/0.585 against 0.487/0.548).

The unbalanced MLP row is a warning. The data has 3% positives. The default
settings collapsed the model to the majority class. Use oversampling for a
neural network on this data.

## Serve artifact

`prediction/model.json` holds the final `{pc_rel, me_rel, pc_sq, me_sq, pc_me}`
ranker. The format is `version 2, kind: linear`. The file has `features` and
`weights` (no intercept). It has the snapshot and the training table
provenance. It has the leave-one-collection-out evaluation with purity and
label-closure strata. It has the conformal calibration (`global_q` and a `q`
for each tissue with 20 or more rows). `write_artifact` in `train.m3_ranker` writes the file. `CellTypePredictor`
scores the candidates with `w · x`. It ranks only the candidates that pass the
gate. `set_cell_ids` is the set of leaves within `q` of the top score.
`set_node_id` is their lowest common ancestor. Serving uses the cache only
(`allow_network=False`). It never fetches or writes expression. Thus the
features come from the pinned snapshot of the training. Genes without a cached
row go to `uncached_genes` and do not count in the gate. This rule is the same
as in the training.
