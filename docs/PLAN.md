# AnnotaCell Plan

Status: working plan, 2026-11-22. Supersedes the next-steps section of
`docs/HANDOVER.md` where they differ.

## 1. Goal

Given a cluster's differential-expression gene list and the tissue it came from,
return:

1. a ranked shortlist of cell types (leaves and internal nodes),
2. a calibrated set at a chosen coverage (which may collapse to an ancestor),
3. the ontology lineage and the evidence for/against each candidate.

The product is a **ranking with a confidence set**, not a single label. The
tissue is always a user-supplied prior.

## 2. Non-negotiables

- No deep learning.
- No hand-fitted weights; anything weighted must be learned from data.
- Missing evidence is `None`, never `0.0`.
- SQLite for the runtime cache; no Postgres.
- Snapshot pinned and recorded.
- Python 3.13 for the whole repository (scanpy requires ≥3.13; numpy requires
  ≥3.12). The runtime and training share one `uv.lock`; scanpy is a
  non-default `[dependency-groups].train` dependency.

## 3. Data architecture

| source | role |
|---|---|
| `/query` | reference atlas: `me`, `n`, `pc`, `tpc` per (gene, tissue, cell type) |
| `/markers` | verification evidence, priors, and candidate hints — **not** the training input |
| CELLxGENE H5AD | cell-level data for differential-expression panels and labels |
| HF Dataset | persisted panels, labels, manifests produced by the Space |

Rules:

- Features at train and serve come from `/query`; never recompute them from the
  H5AD.
- Panels come from cell-level DE on the dataset's own cells, grouped by an
  existing cluster column. No `/markers` top-k as input; that is the circularity
  that made the old benchmark a self-identification task.
- Raw counts are in `raw.X` when `adata.raw` exists, otherwise in `X` (CELLxGENE
  schema). Verify integer-valued; normalize to 10k + log1p consistently.
- Filter `is_primary_data == True`; drop `unknown`/`na` cell-type labels; use
  `feature_id` (Ensembl) as the gene key and `feature_name` for display.
- The expression cache holds ~10% of the corpus genes (marker-biased). The
  verification universe is therefore the cache, not the tissue transcriptome;
  fix or document before quoting p-values.
- Gene input resolves an exact symbol (case-insensitive) or Ensembl id first,
  then HGNC `alias_symbol`/`prev_symbol` via `dataIngestion/gene_aliases.json`
  (56,016 aliases, filtered to the cached vocabulary by
  `scripts/build_gene_aliases.py`). An alias is accepted only when exactly one
  candidate is in the vocabulary; the result reports each substitution, so a
  renamed symbol never silently becomes a different gene.

## 4. ETL on the Hugging Face Space

Measured profile: **2 vCPU, 16 GB RAM**, 474 GB free disk, ~225 MB/s to the
CELLxGENE CDN, ~68 ms RTT to Census `us-west-2`, ~21 ms TLS to the H5AD host.
Colab is 46–116 MB/s; local is 0.6–1.3 MB/s. This profile is historical: panel
building was later moved off the Space to `dataIngestion/panels.py` and runs
locally (see [PIPELINE.md](PIPELINE.md) §1); no ingestion happens in the Space
now.

Pipeline per dataset:

1. resolve the H5AD asset from the curation API (cache the 10 MB index);
2. stream-download to `/tmp` with resume;
3. read the H5AD with `backed="r"`, filter primary cells and missing groups on
   `obs`, subset the backed object, then load only `raw.X` (or `to_memory()` when
   there is no raw); this keeps the peak at 7.6–13.0 GB instead of materialising
   `X` + `raw` + a copy;
4. pick a cluster column (`clusters.high.res`, `clusters.low.res`,
   `integrated_snn_res.0.1`, `leiden`, else cell type);
5. cap at 2,000 cells per cluster;
6. normalize/log1p, Wilcoxon one-vs-rest; drop the ribosome/mitochondrion
   blacklist (`dataIngestion/marker_gene_blacklist.json`), keep `logfc >= 0.5`,
   `nnz >= min(25, n_cells)`, `pct_group >= 0.1`, `pct_rest <= 0.5`, take the
   top `k` by `logfc`;
7. map cells to coarse tissues through the ontology (CLO/UBERON ancestor
   query); split the dataset per mapped tissue and write, under
   `panels/{dataset_id}/{tissue_slug}/`, `panels.csv`
   (`cluster,gene,symbol,score,logfc,pct_group,pct_rest,rank`), `labels.csv`
   (`cluster,tissue_id,tissue_name,label_id,label_name,n_majority,n_total,purity`),
   and `manifest.json`; write a root `manifest.json` listing the tissues;
8. upload to `HF_DATASET/panels/{dataset_id}/...`, deleting stale root
   `panels.csv`/`labels.csv`;
9. delete the H5AD.

Panel filtering and label standardization happen in the ETL. Training only
drops small or mixed clusters from `labels.csv` (`n_total`, `purity`) and
panels with too few genes; it does not re-filter genes. All 12 panels (thymus excluded) were
rebuilt with the detection-aware selection on 2026-11-24; the audit passes
(no join/ID/rank/threshold failures), labels are all CL ids, and cache
coverage on the four label-mapped tissues is 69–86%.

The builder is `dataIngestion/panels.py`, run locally (no Space, no census
call): it hits the curation API for the asset URL, streams the H5AD straight
from `datasets.cellxgene.cziscience.com`, and writes the same artifacts. The
CLI covers the old endpoints:

    uv run --group panels python -m dataIngestion.panels datasets
    uv run --group panels python -m dataIngestion.panels inspect --id <dataset-id>
    uv run --group panels python -m dataIngestion.panels build --id <dataset-id> --panel intensity
    uv run --group panels python -m dataIngestion.panels build-all --resume

`inspect` reports the h5ad structure (obs/var columns, raw vs X, integer sample,
group candidates, labels) before any build. Builds run one at a time and are
protected by the per-cluster cap (2,000 cells), which keeps the peak at 7.6-13
GB for the 1M-cell extremes. `HF_TOKEN`/`HF_DATASET` enable the upload; without
them the artifacts stay under `<work>/<panel-root>/`.

### Batches

Batch 1 (~7.4 GB, fits comfortably):

| tissue | dataset | cells | leaves | med / ≥100 |
|---|---|---|---|---|
| skin (smoke) | `b796f27e-e191-4f2d-b40c-e6ac58163b4e` | 24k | 21 | ~1.1k avg |
| heart | `5500c673-1610-40a0-86d9-64d987ae50e6` | 61k | 14 | 1,377 / 13 |
| spleen | `644a578d-ffdc-446b-9679-e7ab4c919c13` | 94k | 16 | 1,688 / 15 |
| prostate | `881e0e6b-a185-45f1-9b56-81606e91e7ff` | 68k | 21 | 1,006 / 14 |
| pancreas | `31f657dc-1875-4c4b-a5ca-ce63b3ef3a82` | 122k | 9 | 962 / 8 |
| lung | `093d3bfe-6f0f-4ac0-a7a1-829f94d0a49f` | 193k | 47 | 734 / 40 |
| bone marrow | `cd2f23c1-aef1-48ae-8eb4-0bcf124e567d` | 263k | 34 | 4,926 / 33 |

Batch 2 (~10.5 GB): brain `58f43044`, muscle `15d374d6`, adipose `ca46ffe6`,
retina `5ed90bc0`, breast snRNA `4ed927e9`. Thymus `cda2c8cd` is excluded:
the WMG 64-tissue vocabulary has no thymus term, so its panels cannot be
served or trained.

**Status 2026-11-24:** all 12 datasets (thymus excluded) rebuilt with the
detection-aware selection, per-tissue split, and standardized labels: 22 tissue
panels, 578 clusters, 10,619 panel rows, 0 failures, 29 min. 513,153 of
1,741,282 cells survive the primary-data/QC/cap filters. Multi-tissue splits:
brain → `brain` + `nervous system`; retina → `sensory system` + `vasculature` +
`nervous system`; adipose → `adipose tissue` + `omentum`; breast → `heart`,
`hindlimb`, `breast`, `esophagus`, `lung`, `mucosa`, `prostate gland`.
Peaks: brain 10.53 GB, retina/breast 9.32, bone marrow 7.99, lung 6.33.
70,709 lung cells (`bronchus`, `trachea`) have no ancestor among the 64 WMG
terms `/query` accepts, so they are dropped and counted in `unmapped_cells`.
Labels carry `cluster,tissue_id,tissue_name,label_id,label_name,n_majority,n_total,purity`
and panels `cluster,gene,symbol,score,logfc,pct_group,pct_rest,rank`; per-cluster
rows range 1–20. Thin clusters (3–4 genes) are kept for the training filter.
`python -m dataIngestion.panels build-all --resume` is the resumable driver
(`--only`, `--force`, `--panel`), and it runs in-process instead of over HTTP.

Skip on the Space: Tabula Sapiens `53d208b0` (1.14M / 45 GB), blood eQTL
`3faad104` (1.25M), breast `55003f67` (2.13M), immune `fd072bc3` (908k),
HCL `2adb1f8a` (600k, microwell-seq, shallow). Use Colab Pro or a larger Space
only if one becomes necessary.

Independence (per the scouting tissue-id check): heart, prostate, muscle,
adipose, retina, breast, esophagus, and brain `58f43044` sit outside the
15 marker-covered tissue ids; use them for the non-circular benchmark. Bone
marrow, lung, spleen, pancreas, skin, and colon are in marker-covered tissues
and serve training diversity plus `/markers` coverage.

## 5. Model

Shipped (2026-12-10): a linear ranker over five features — `pc_rel`, `me_rel`
and their quadratic expansion (`pc_sq`, `me_sq`, `pc_me`) — with a
split-conformal set. `prediction/model.json` is `kind: linear`, weights
5.07 / 22.96 / −5.82 / −12.78 / 6.88, conformal q = 2.574 at 0.902 coverage.
Pooled leave-one-collection-out 0.549 ancestor@1 / 0.597 exact@1 vs 0.538 /
0.591 for the two-feature arm and 0.517 / 0.550 for `pc_wilson`. The quadratic
term is a weak but consistent gain (paired ancestor@1 +34/−20, p = 0.076; 7 of 12
datasets up), and it was the best of nine model classes tested on identical
folds. The artifact was refit on 2026-12-12 when training and serving were given
the same candidate-scoped gate; the pre-refit numbers above differ by ≤0.003. It is trained on the union of both panel families (expression +
intensity), leave-one-collection-out, so a collection's datasets and panels are
always held out together.

**Protocol.** Folds are whole CELLxGENE collections, not datasets. One
collection (`854c0855`, the HCA harmonization umbrella) contributes two
datasets — skeletal muscle and pancreas — and separating them would hold out one
while its sibling stayed in training. The pool is 12 datasets over 11
collections, with disjoint donors (32 vs 20, intersection empty). Switching the
key moves ancestor@1 from 0.550 to 0.549 and exact@1 from 0.599 to 0.597 (one
row each), so the earlier numbers were not inflated by same-sample splitting;
the pool simply had one collection spanning two datasets. `--folds dataset`
reproduces the dataset key.

**Stratified (shipped logit, from `model.json`).**

| slice | rows | ancestor@1 | ancestor@5 | exact@1 |
|---|---:|---:|---:|---:|
| all scored | 924 | 0.549 | 0.841 | 0.597 |
| leaf labels | 464 | 0.597 | 0.901 | 0.597 |
| parent labels | 460 | 0.500 | 0.780 | — |
| purity < 0.80 | 88 | 0.273 | 0.580 | 0.400 |
| purity 0.80–0.90 | 52 | 0.462 | 0.731 | 0.500 |
| purity 0.90–0.99 | 152 | 0.717 | 0.921 | 0.793 |
| purity ≥ 0.99 | 632 | 0.554 | 0.867 | 0.591 |
| label closure size 1–2 | 24 | 0.833 | 0.917 | — |
| label closure size 3–4 | 95 | 0.695 | 0.958 | 1.000 |
| label closure size 5+ | 805 | 0.523 | 0.825 | 0.592 |

206 rows are unreachable (no positive among the tissue's candidates) and are
excluded from scoring. Depth is the ontology depth of the truth label; exact@1
is undefined for parent labels, so it is reported only where leaf rows exist.
The 0.90–0.99 purity band beating ≥0.99 is composition, not purity: the
top band is dominated by deep, hard labels.
Serving is strict-cache: it does not fetch or write expression, and reports
uncached genes (cache coverage of panel genes: 77.5% expression, 68.7%
intensity, against a 6.3k-gene cache).

History: the marker-based GaussianNB (0.807 on a reconstructed split) did not
survive the move to real panels, the three-feature NB lost to `pc_wilson`
alone, and `pc_wilson` alone tied the relative features on the expression family
(0.586 vs 0.595 ancestor@1). The final model exists because the intensity panel
family exposes `me` signal that the detection-filtered family hides. Exploratory numbers
below were produced under leave-one-dataset-out on the expression family unless
noted; the shipped protocol is leave-one-collection-out, and the key change
alone is under 1 pp (see Protocol). All numbers are against snapshot 1762972271
(26.9M expression rows, 6,331 genes, 6,712 tissue-cell pairs).

**Training surface.** 577 rows -> 102 unreachable -> 3 with no eligible
candidate, 4 with one, 21 without an eligible positive -> 447 scored; 37,407
pairs, 1,113 positives, 19,567 eligible; median 28 eligible candidates per row.

**M2 (ancestor@1 / @3 / @5 / exact@1).** NB
`{pc_wilson, me_norm, vote_frac}` 0.584 / 0.781 / 0.859 / 0.617; `pc_wilson`
alone 0.586 / 0.810 / 0.870 / 0.626; `log(pc)` arm 0.562 / 0.781 / 0.841 /
0.581. NB ablation (ancestor@1 / exact@1): `pc` 0.586/0.626, `pc+me`
0.588/0.635, `pc+vote` 0.579/0.604, all three 0.584/0.617, `me+vote`
0.523/0.527. Nothing from M2 ships.

**M3 (relative features).** `pc_rel` = mean over present genes of `pc / max pc`
among the tissue's candidates; `pc_rank` = mean percentile of the candidate's
`pc` per gene. Single feature: `pc_rel` 0.595 / 0.792 / 0.864 / 0.631;
`pc_rank` 0.595 / 0.794 / 0.861 / 0.653; `pc_wilson` 0.586 / 0.810 / 0.870 /
0.626. Fixed conditional logit `{pc_rel, pc_rank}`: 0.609 / 0.792 / 0.859 /
0.653, weights +3.83±0.14 and +3.94±0.39. Paired ancestor@1 +27/−17, McNemar
p = 0.174, bootstrap CI [−0.007, +0.051]; `pc_rank` alone vs `pc_wilson` p =
0.70 (ancestor@1) / 0.35 (exact@1). Nested selection (arm chosen inside each
outer fold) picked `{pc_rel, pc_rank}` in 10/12 folds, `{pc_wilson, pc_rank}`
and `{pc_rank}` once each, and scored 0.584 / 0.794 / 0.640 — **the gain
disappears under nested selection, so the relative features are directionally
right but not demonstrably better on the expression family alone.**

**Final choice (pooled, 2026-11-25).** Union of both families: 1,182 rows, 921
scored, 76,530 pairs; leave-one-dataset-out. `{pc_rel, me_rel}` scores
ancestor@1 0.536, @3 0.763, @5 0.836, exact@1 0.590; `pc_wilson` scores 0.517 /
0.744 / 0.838 / 0.549. Paired: ancestor@1 +74/−56 (p = 0.136), exact@1 +42/−23
(p = 0.025). Per family the model is 0.588/0.635 vs 0.586/0.626 on expression
panels (no regression) and 0.487/0.548 vs 0.451/0.477 on intensity panels.
`{pc_rel, me_rank}` is statistically indistinguishable (0.540 / 0.594, exact@1
p = 0.010); `me_rel` is chosen because it is continuous (fewer ties) and is the
feature that carries the intensity signal. `me_rel` weight is larger than
`pc_rel` (6.81 vs 4.95), consistent with the intensity family. The shipped
artifact was `{pc_rel, me_rel}` for one revision; `pc_wilson` stays the
reported baseline.

**Feature search — exhaustive, and the correction (2026-12-09).** Two shape
terms on the per-gene profile `v_g = pc_g / max_c pc_g` (same on `me`):
`*_unif` = `mean(v)/rms(v)` ∈ [0,1], 1.0 only for a flat profile; `*_weak` =
10th percentile of `v`.

*Grid 1 — all 63 non-empty subsets of `{pc,me} × {rel,unif,weak}`.* Best arms
cluster within noise: `pc+meW` 0.558/0.620, `pc+pcU+meW` 0.561/0.620,
`pc+meU+meW` 0.558/0.620, `pc+pcU+meU+meW` 0.558/0.618, `pc+me+meU+meW` (the
arm first shipped) 0.552/0.613; 52/63 beat `pc_wilson` (0.517/0.549). Nested
selection over all 63 (arm chosen inside each outer fold on an inner held-out
dataset): ancestor@1 0.508, exact@1 0.542 vs 0.517 / 0.549 (paired p = 0.61 /
0.85) — a tie, 11 different arms in 12 folds.

*Grid 2 — all 298 subsets of size 1–3 over 12 features* (`pc_wilson`, `pc_rel`,
`pc_rank`, `pc_unif`, `pc_weak`, `me_norm`, `me_rel`, `me_rank`, `me_unif`,
`me_weak`, `vote_frac`, `log_pc`). Best single arm `pc_wilson+pc_unif+me_weak`
LODO 0.572 ancestor@1 / 0.633 exact@1, then `pc_wilson+pc_rank+me_weak`
0.568/0.626 and `pc_rel+pc_weak`-family arms around 0.62; 251/298 beat baseline.
But that 0.572 is the score of an arm picked after seeing all 298. Nested
selection over all 298: ancestor@1 0.516, exact@1 0.577 vs 0.517 / 0.549
(paired p = 1.00 / 0.124), and all 12 folds chose a different arm. The
exact@1 difference is directionally positive but not significant.

**Conclusion: at ~920 scored rows the search is noise-dominated.** No arm is
supported beyond the baseline or beyond a-priori reasoning, so the arm that
shipped at that time was the a-priori two-feature `{pc_rel, me_rel}`
(0.536/0.590, exact@1 p = 0.025 vs baseline); the degree-2 grid superseded it
later (see the quadratic section and [MODEL.md](MODEL.md) §3). The full grids
stand as the evidence; do not re-run arm selection until there are materially
more rows per tissue (M2b). The best-arm numbers (0.572/0.633) are recorded only
as an upper bound conditional on selection, not as a result.

Recorded artifacts: `train/feature_search.py` reproduces both grids and the
nested runs; every arm's metrics are in `train/results/feature_search_63.csv`
and `feature_search_298.csv` (features, n, anc@1, anc@3, MRR, exact@1,
whether any fitted weight is negative, worst per-fold weight sd);
`train/results/nested_selection.json` holds both nested summaries, the per-fold
arm choices, and the paired counts.

**Quadratic feature grid (2026-12-10).** The 298-arm grid was rerun with each
arm's own degree-2 expansion (squares plus pairwise products, up to 9 columns),
then nested selection over all 298. Grid results are in
`train/results/feature_search_298_quadratic.csv`; the quadratic expansion is a
mild, broad gain (+0.005 mean exact@1 versus the same arm's linear form, better
in 170/298 arms), and the top of the grid is `pc_wilson+pc_unif+me_weak`
0.586 anc@1 / 0.633 exact@1 — the same arm that led the linear grid, which is
the reassuring part.

Nested selection over all 298 quadratic arms, however, collapses to
anc@1 0.525 / exact@1 0.603 under leave-one-collection-out: below the fixed
quadratic on ancestor@1 (0.549; paired 71 up / 93 down, p = 0.101) and level on
exact@1 (0.597; 37 up / 34 down, p = 0.813), level with fixed linear
(0.538 / 0.591), and barely above `pc_wilson` (0.517 / 0.550). 11 folds chose
10 distinct arms, ranging from 2-column `me_norm` to 9-column
`pc_wilson+pc_unif+log_pc`. So **arm selection on this data is pure noise**:
the grid's leaders are unreachable by a procedure that must choose a priori, and
the a-priori quadratic `{pc_rel, me_rel, pc_rel², me_rel², pc_rel·me_rel}`
remains the best fixed choice. That is the strongest available evidence for
keeping the five-feature model and for not searching further.

A note on cost: the fitter is now batched (`pack_table`/`fit_columns` in
`train/m3_ranker.py`), which took a 298-arm × 12-fold nested run from an
estimated two days to 23 minutes with bit-identical fits.

**Model classes (2026-12-10, fair comparison).** Previously the linear model was
justified by capacity reasoning plus the gen-1 marker-split numbers; no fair
bake-off on the real panels existed. One was run: same pooled table, same rows,
same LODO splits, same `{pc_rel, me_rel}` features unless noted
(`train/results/model_classes.csv`).

| model | anc@1 | anc@3 | MRR | exact@1 |
|---|---:|---:|---:|---:|
| MLP 2×16, balanced | 0.553 | 0.763 | 0.681 | 0.600 |
| **logit quadratic (5 feats)** | **0.552** | **0.768** | **0.681** | **0.603** |
| MLP 1×16, balanced | 0.541 | 0.769 | 0.675 | 0.590 |
| logit pairwise | 0.540 | 0.765 | 0.672 | 0.598 |
| logistic pointwise | 0.537 | 0.765 | 0.672 | 0.590 |
| logit linear (2 feats) | 0.536 | 0.763 | 0.671 | 0.590 |
| HistGBM balanced | 0.535 | 0.759 | 0.674 | 0.581 |
| GaussianNB | 0.534 | 0.758 | 0.667 | 0.587 |
| HistGBM default | 0.530 | 0.761 | 0.669 | 0.572 |
| `pc_wilson` | 0.517 | 0.744 | 0.653 | 0.549 |
| RandomForest | 0.488 | 0.724 | 0.628 | 0.501 |
| kNN k=25 | 0.466 | 0.691 | 0.620 | 0.512 |
| MLP 1×16, unbalanced | 0.007 | 0.025 | 0.054 | 0.000 |

The bake-off was run under leave-one-dataset-out on the pre-2026-12-12 table.
The shipped model under the reported protocol (leave-one-collection-out) is
0.549 / 0.597; the key change moves rows by one at most, so the ordering stands.

The unbalanced MLP collapsed to the majority class (3 % positives) — that row is
a warning about untuned defaults, not evidence about capacity.

**Linear vs quadratic, head to head.** Pooled: ancestor@1 0.552 vs 0.536
(+34/−20, p = 0.076, bootstrap CI [+0.000, +0.030]); exact@1 0.603 vs 0.590
(+15/−9, p = 0.307). Per family: expression 0.588/0.622 vs 0.588/0.635 (equal
ancestor@1, slightly lower exact@1), intensity 0.517/0.585 vs 0.487/0.548. So
the pooled gain is real in direction but concentrated in the intensity family.
Nested selection between just these two arms: 0.547/0.592 vs fixed linear
0.536/0.590 (paired p = 0.132 / 1.00), choosing quadratic in 7 of 12 folds.
Nested selection across all nine classes: 0.535/0.577 vs baseline 0.517/0.549
(p = 0.207 / 0.187), with six different classes chosen across folds — that
number reflects noisy class choice, not the linear-vs-quadratic question.

Decision: ship the quadratic. It is the best or tied-best of nine classes on
identical folds, the extra parameters are five (no capacity risk at 921 rows),
the gain replicates in two independent families (logistic expansion and a 2×16
MLP), and the served objective is the pooled distribution, where it leads. The
honest caveats are recorded: weak significance, intensity-driven, and a small
exact@1 cost on the expression family.

**Model zoo (2026-11-25, pooled table).** Pairwise logistic (Bradley–Terry)
on the same two features: ancestor@1 0.536, exact@1 0.575 — identical top-1 to
the listwise logit (p = 1.00) and worse exact@1 (p = 0.30). Its fitted weights
are much more pc-heavy (7.59 vs 2.27) yet the ranking is unchanged, which says
the two-feature linear family is exhausted. Unweighted rank averaging (Borda
over the two features) is significantly worse (0.464 / 0.527, p < 0.001 both).
Per-tissue shrinkage of the logit toward the global weights (λ = 10) is
identical (0.534 / 0.590, p = 0.88 / 1.00): there is not enough data per tissue
for separate slopes. Do not add gradient-boosted rankers (two features, 921
rows), per-level classifiers (1–26 rows per tissue-level), or deeper models. The
one untested class matched the label structure, so it was tried:

**Hierarchical (parent-conditional) softmax (2026-11-25).** Shared weights on
node-mean features, product of sibling softmaxes along each leaf's path, trie
built from the tissue's canonical paths, multi-positive targets. Two bugs were
found and fixed before judging it (the trie's root level was never linked, and
the raw product over unequal path depths rewarded shallow leaves); scoring also
subtracts the tree's implicit uniform-leaf prior at each node. Corrected result:
ancestor@1 0.505 / exact@1 0.521 vs flat 0.536 / 0.590 (paired p = 0.014 and
< 0.001). Diagnosis: coarse node features average away the leaf-level evidence,
so each level adds diluted noise; with log-sum-exp node scores the hierarchy is
algebraically the flat model, and per-node parameters are unsupported by 599
training rows. The class adds nothing here; do not revisit without far more
rows per tissue.

Set-shape scoring was the cheap untested alternative; it shipped (above).

**Aggregation check (why the relative view is plausible).** Magnitude is not
specificity: across 6,716 (row, gene) instances, ρ(max `pc`,
`(max−median)/max`) = −0.01, ρ(global max `me`, specificity) = −0.07, and both
are slightly negative for the truth being the top expresser (ρ = −0.13 for max
`pc`). Restricting absolute scoring to the panel's more specific half leaves
top-1 unchanged (0.474 → 0.474); the background half is worse (0.425). Panels
built from highly expressed genes are harder (baseline top-1 0.54 / 0.49 / 0.49
/ 0.38 across `me` quartiles, ρ = −0.12, p = 0.009), and the best row-level
predictor of absolute-scoring success is the share of genes on which the truth
is the top expresser (ρ = 0.66; the truth is top on only 38.4% of genes).

**Why mean expression did not help on detection-filtered panels (checked
2026-11-25).** CELLxGENE's gene
pages show `me` and `pc` together because for one gene they answer different
questions (how strongly vs how many). Here they are not independent:
pair-level ρ(`me`, `pc`) = 0.395, candidate-level ρ(`me_rel`, `pc_rel`) = 0.562,
and the rollup's `me` is a mean over all cells of the group, so low prevalence
mechanically lowers it. Relative `me` is also weak alone: `me_rel` 0.369
ancestor@1 / 0.419 exact@1, `me_rank` 0.289 / 0.333, versus `pc_rel` 0.595 /
0.631 — the log scale compresses differences between candidates. Adding
`me_rank` to `pc_rel` gives 0.611 vs 0.595 (+12/−5, p = 0.143; weight 1.9
against 5.5), and the gain does not concentrate where intensity should matter
(+2/+3/+1/+1 across truth-prevalence quartiles). The panels are Wilcoxon DE
genes filtered on detection (`nnz`, `pct_group`), which biases them toward
prevalence; an intensity-driven panel would be the fair test of `me`.

**Intensity panels (2026-11-25).** A second panel family is built under
`panels-intensity/`: same blacklist and marker constraints (`logfc >= 0.5`,
`pct_rest <= 0.5`) but no detection floor, ranked by mean normalized expression
among the cluster's expressing cells (`me_pos`; 12 datasets, 0 failures, audit
clean). It is the fair test of `me`, because `panels/` is detection-filtered and
therefore prevalence-biased: on skin only 71 of 369 genes are shared between the
two families (3–6 of 20 per cluster). On intensity panels (605 rows, 474
scored, 241 leaf truths), exact@1: `me_rank` 0.602, `me_rel` 0.581, `me_norm`
0.544, `pc_rel` 0.498, `pc_wilson` 0.477. Paired against `pc_wilson`: `me_rank`
+52/−22 (p = 0.001), `me_rel` +45/−20 (p = 0.003), `pc_rel` +17/−12 (p = 0.46).
Ancestor@1: `pc_rel + me_rel` 0.489 vs 0.451 (+51/−33, p = 0.063); `pc_rel`
alone 0.447; `me_rel` 0.462. So `me` carries real, independent signal for
strong-in-few-cells panels, and the earlier null was an artifact of the
detection filter, not of `me`. Intensity panels are harder overall (ancestor@1
0.451 vs 0.586 for expression panels), so they are a diagnostic, not the
shipped panel family. If both families must be supported, ship
`{pc_rel, me_rel}`: equal to `pc_wilson` on expression panels (0.597 vs 0.586
ancestor@1, p > 0.1) and materially better on intensity panels.

**Calibration.** Split conformal on the out-of-fold gap between the best wrong
candidate and the best positive: include leaves within `q` of the top score and
report their lowest common ancestor. Global `q` at 90% coverage gives 0.904
empirical coverage on 447 rows; per-tissue `q` exists for the 7 tissues with
>= 20 rows and falls back to the global quantile elsewhere. Serving reproduces
the training scores exactly (12/12 sampled rows: top-1, eligible count, and set
contents identical to the table; truth in the set 12/12 in that sample). The
shipped model is refit on all rows, so the guarantee is cross-conformal, not
exact.

Next:

1. **Calibration data**: per-tissue sets need >= 20 rows per tissue; 11 of 18
   tissues fall back to the global quantile. Grow rows per tissue first.
2. **Features**: the `pc` family is exhausted (magnitude, Wilson, log, rank,
   ratio all within noise). `me` only helps on intensity panels, so a
   panel-conditional model (or `{pc_rel, me_rel}` for both families) is the
   next feature decision; gene-specificity weighting and contamination handling
   remain deferred to M5.
3. **Model**: the shipped quadratic is the most complex model the data
   supports. The 2x16 MLP does not lose, it ties (0.553/0.600 vs 0.552/0.603);
   the 0.007 row is an *unbalanced* MLP collapsing on 3 % positives, which is a
   class-weight bug, not evidence about capacity.
4. **Open — is capacity data-limited?** Likely yes, and testable later without
   burning the current budget. The effective sample size is the 921 rows, not
   the 76,530 pairs, because the loss is per-row and pairs inside a row share
   one label. With 2 inputs a 2x16 MLP has 337 parameters (2.7 rows/parameter);
   the quadratic has 5 (184 rows/parameter). Three independent families
   (quadratic, MLP 2x16, pairwise logit) land at 0.55-0.60, the signature of a
   data/label ceiling: the truth is the top expresser on only 38.4 % of genes.
   Later test, pre-registered: a learning curve over row subsamples
   (10/25/50/100 % per tissue) for quadratic vs tuned MLP vs tuned MLP with
   weight decay, reporting train-vs-test gap, plus a capacity-matched linear
   control. If the MLP gap closes as n grows, capacity was data-limited; if it
   stays flat, it is inductive bias or optimisation. Detecting a +0.02
   difference at 80 % power needs roughly 3-5x the current rows, so this should
   ride on M2b rather than on re-tuning today.

**Gene co-occurrence — deferred to M5, not part of M2.** The snapshot supports a gene-gene similarity directly
(6,286 genes × 6,712 `(tissue, cell)` units; binarize `pc ≥ 0.1` into bitmasks,
Jaccard in ~8 s). Panel genes are far more co-occurring than random 20-gene
sets: median pairwise Jaccard 0.18 vs 0.06. But coherence is *not* quality —
ρ(panel coherence, top-1) = −0.105 (top quartile 0.55 vs bottom 0.69): coherent
panels are broad shared programs that fail to separate neighbours. Gene
specificity is the real signal: ρ(mean hubness, top-1) = −0.169 (0.68 top-1 in
the most specific quartile, 0.41 in the most ubiquitous). IDF weighting
(`log(units / gene frequency)`) transfers weakly: `vote_frac` +0.058 ancestor@1
(0.456→0.514), `pc_wilson` +0.008, `me_norm` worse. Deferred design: no
panel-coherence gate; IDF only as an arm for the vote feature; the productive
use of co-occurrence is *gene-level* outlier detection (a gene whose
neighbourhood disagrees with the panel is a likely ambient/donor swap), not
panel clustering. Weights must come from the pinned snapshot, same rule as
`gmax`.

Open feasibility question for M5: ground the panel in pathways rather than
single genes (Reactome/GO), so a 20-gene panel becomes ~5 pathway memberships
with coverage-based scores. That is robust to the ~28% missing genes and easier
to interpret, but only if pathway coverage of the panel genes is high and the
pathway release is pinned alongside the snapshot — otherwise it introduces a
second, unpinned reference and a new hand-set weight surface. Measure pathway
coverage before building.

**Levels of prediction.** Predict every level at once, but from one leaf-level
score, not from level-specific classifiers. Emit a hierarchy-consistent
distribution over the tissue's ancestor closure: `p(node) = Σ p(leaf)` over
`desc(node)`, so every depth is scored in the same pass and the levels partition
the leaf mass. Calibrate the *reporting* decision per level (conformal at target
coverage) rather than training per level: the 578 rows sit at gaps 0–10 above
the deepest leaf, and per `(tissue, level)` counts are 0–26 (lung: 1–18), which
cannot train separate models; the target level is also unknown at inference.
Do not add parents as independent candidates: `/query` `is_rollup` returns
parents as sums of their children, so independent parent scores duplicate the
evidence and are off-scale, and 72 of the 243 parent truths have a single child
(identical answer either way). 103 rows are absent from the tissue matrix
entirely, so no candidate-level change reaches them. Evaluate per level: node
accuracy at each depth plus exact@1 on leaves and ancestor@1 over the closure.

## 6. Evaluation

- Primary: **ancestor@k**, MRR, set size/coverage, unreachable rate.
- Secondary: exact@k, top-1.
- Stratify by purity and K; K ≤ 2 is largely unrecoverable.
- Splits by dataset and donor, never by cluster.
- Report the `pc_wilson`-only baseline alongside the model in every artifact.
- Protocol as implemented in `train/m2_baseline.py`: leave-one-collection-out over
  the 12 datasets; rank only eligible candidates; average-rank ties; the truth
  counts as reached when any descendant leaf ranks; `exact@1` only on leaf
  truths; identical row sets for every scorer.
- Report **reachable rows** separately: a row whose truth fails the `n_present`
  gate cannot be ranked top-1. Today 7 of 577 rows have <= 1 eligible candidate
  and 21 more have no eligible positive; 11 of 18 tissues have fewer than 20
  scored rows, so per-tissue numbers are noisy.
- The real-cluster number is the headline; 0.80 is a plumbing test (it came from
  a marker-based split and does not transfer to these panels).

## 7. Bugs to fix before trusting outputs

**Status 2026-12-12: items 1, 2, 4, 5 and 6's premise are fixed** — verification
uses one universe, the gate is candidate-scoped and clamped, the snapshot
predicates exist, and internal truths are expanded to descendant leaves. The
only open item is 7 (a test suite). See [AUDIT.md](AUDIT.md).

1. **Verification universe**: `matched > draws` is possible (plasma cell:
   matched 22, draws 1, enrichment 2767, p = 1.0). Intersect the marker list and
   matches with the tissue universe; assert `matched <= draws`.
2. **Gate denominator**: `min_present` counts genes expressed anywhere, not in
   the tissue; a tissue-mismatched panel makes the gate unreachable. Use the
   tissue's present genes; align `n_present_ratio`.
3. **Offline prediction** (done 2026-11-25): `predict` is strict-cache by
   default, reports uncached genes in `uncached_genes`, and only fetches when
   `allow_network=True` is passed explicitly.
4. **`gmax` train/serve skew**: training uses 15 marker tissues, serving uses
   all tissues; 51% of genes differ. Share one function and retrain.
5. **Snapshot predicates**: `tissue_leaves`, `_universe`, and trainer reads are
   snapshot-blind; add filters and delete stale rows.
6. **Training target for internal truths**: 244/475 resolvable rows have a
   non-leaf `label_id` (only 232 are leaf candidates). `build_samples` adds the
   truth as a candidate and marks it positive with a zero feature vector, but it
   can never be a leaf candidate. Each has ≥1 descendant leaf in the tissue
   (median 2, max 36; 72 have exactly 1, so they are leaf-equivalent). Expand
   the positive to the descendant leaves and score with ancestor@1, or drop the
   row; 102 further rows have no leaf candidate at all and are unreachable.
7. **Tests** for 1–6 (small synthetic SQLite fixtures), then the CSV/benchmark
   harness.

**Accepted limitation (not fixed here): reference sparsity.** 475/578 (82%)
emitted `(tissue_id, label_id)` pairs exist in `/query`; 78 of the 82 missing
labels exist under other tissues and 4 are absent from WMG entirely. 15/22
tissue panels are fully covered; the gaps are neural/metatissue
(`nervous system` 1/59, `sensory system` 7/18, `vasculature` 11/18 = 76 of the
103 rows, plus `hindlimb` 11/30, `omentum` 8/15, `skin of body` 19/20).
Rows without a pair have no feature vector: the trainer joins
`(tissue_id, label_id)` to `expression`, drops them, and records the dropped
fraction per dataset. Adding more ingested datasets cannot close these gaps —
the reference matrix is fixed by the WMG snapshot; new datasets only add
training rows where the pair already exists. M2b therefore asks one question
only: does the model rank better with more examples per tissue?

## 8. Repository

- `pyproject.toml`: Python ≥3.13, one lock, `[dependency-groups].train` for
  scanpy + cellxgene-census.
- `train/`: `m2_baseline.py` (panel -> feature table -> collection-fold NB/baseline) and
  `m3_ranker.py` (conditional logit + conformal calibration + artifact writer);
  both run with `uv run python -m train.<script>` (runtime deps only).
  `train/.cache/` is gitignored. `prediction/train.py` (marker-based NB) was
  removed with the M2/M3 cutover.
- `prediction/model.json`: artifact `version 2, kind: linear` — features,
  weights, snapshot, cache provenance, leave-one-collection-out evaluation with
  purity/depth strata, conformal `q`.
  `prediction/features.py::score_rows` computes every feature for both training
  and serving, so the two cannot diverge.
- `backend/`: the **serving** app (Streamlit). `app.py` imports
  `prediction/` and `dataIngestion/`, takes a tissue plus marker genes, and
  renders the ranked list, the calibrated set and its LCA, lineage support,
  competing lineages and optional `/markers` verification. It needs the pinned
  SQLite cache, provided with `CELLXGENE_DB` (file) or `CELLXGENE_DB_URL`
  (download); it never writes expression. `Dockerfile` runs
  `streamlit run app.py --server.port=7860`.
  Deployed at `danishritonga/annotacell`. The cache it reads is the slim
  artifact `danishritonga/annotacell-cache:cellxgene-slim.sqlite` (2.53 GB,
  15 marker tissues, 12.7 M rows, same snapshot; predictions are bit-identical
  to the full cache on every tissue it keeps). `CELLXGENE_DB_URL` points at it
  and `CELLXGENE_DB=/data/cellxgene.sqlite` (image default) receives the
  download. Free Spaces have no persistent storage, so every restart downloads
  it again (~15 s observed); the fetch is atomic (`.part` + size check).
- `scripts/sync_space.py`: uploads `backend/` **plus** the `prediction/` and
  `dataIngestion/` packages (the Space repo is flat, so the imports must sit
  beside `app.py`). One sync path:
  - **local**: `scripts/install_hooks.sh` installs a post-commit hook; every
    commit on `main` that touches `backend/`, `prediction/` or `dataIngestion/`
    uploads the payload via `scripts/sync_space.py`. No push to GitHub is
    required. The transport is `auto`: the API when a token exists (`HF_TOKEN`,
    `.env.hf`, or `hf auth login`), SSH otherwise. Both transports mirror
    deletions (API `delete_patterns`, SSH `rsync --delete`) and stage without
    `*.sqlite`/`*.part`. Note that HF rotated its SSH host keys on 2026-12-09; a
    stale `known_hosts` entry
    breaks the SSH transport, which the API path avoids. There is no GitHub
    Actions workflow.
- Required configuration:
  - panel builds: `HF_TOKEN` + `HF_DATASET` (`HF_DATASET_PRIVATE=1`) to publish,
    optional `ANNOTACELL_WORK` for the scratch root (default `/tmp/annotacell`);
  - serving Space: `CELLXGENE_DB_URL` (currently the slim artifact above);
    `CELLXGENE_DB` is baked into the image as `/data/cellxgene.sqlite`, optional
    `ANNOTACELL_MODEL`;
  - sync: `.env.hf` with `HF_SPACE`; `HF_TOKEN` only for `HF_TRANSPORT=api`.
- `dataIngestion/panels.py`: the local builder (`datasets`, `inspect`, `build`,
  `build-all`); the heavy AnnData stack lives in the `panels` dependency group,
  so the prediction runtime stays light.
- `backend/` is not a uv project; it builds from its own Dockerfile.

## 9. Milestones

| milestone | output | acceptance |
|---|---|---|
| M0 | repo/space setup | `uv sync` on 3.13; space builds; `/probe` reports limits |
| M1 | 12 datasets (done 2026-11-24) | panels/labels in the HF Dataset; manifests with peak RSS |
| M2 | baseline evaluation (done 2026-11-25; re-run under collection folds 2026-12-11) | 447 scored rows, 11 collection folds: NB(3) 0.584 anc@1 / 0.617 exact@1 vs `pc_wilson` 0.586 / 0.626 — nothing ships from M2 |
| M2b | data-volume ablation | add datasets to grow trainable rows per tissue; report learning curves of ancestor@k / exact@1 vs rows per tissue for the quadratic and a tuned MLP (train-vs-test gap included), plus the capacity-matched control; no reference-coverage claim |
| M3 | ranker + artifact + calibration (done 2026-12-10; protocol switched 2026-12-11; gate aligned 2026-12-12) | shipped the quadratic logit `{pc_rel, me_rel, pc_sq, me_sq, pc_me}`: pooled 0.549 / 0.597 under leave-one-collection-out vs 0.517 / 0.550 (`pc_wilson`) and 0.536 / 0.590 (linear); paired linear→quadratic p = 0.076 ancestor@1 / 0.307 exact@1, nested 2-arm 0.547/0.592, 7/12 folds. Best/tied-best of nine model classes. Conformal q = 2.574 at 0.902; serve parity 24/24 |
| M4 | full coverage | 64 tissues / markers fetched; retrain and re-evaluate |
| M5 | future: gene co-occurrence + pathway grounding | pathway coverage of panel genes measured first; module/pathway features only if they beat the M2–M3 ablation on identical rows |

## 10. Risks

- Load peak: the backed loader filters before materialising the matrix; observed
  7.6–13.0 GB. The no-`raw` `to_memory()` path (retina) is the high end; apply
  the per-cluster cap before `to_memory()` if a no-`raw` dataset exceeds ~14 GB.
- Space sleep/restart: `/tmp` is ephemeral; artifacts must reach the Hub.
- HF Space proxy: long HTTP requests may time out; `/build` is a background job
  for that reason.
- The 10% gene cache biases the verification universe and `tissue_leaves`; the
  full fetch is still pending.
- The marker cube and expression cube share a snapshot but not the same rows
  (34 marker rows have no expression row, 22 in plasma cell).
- Curation labels are not independent truth; external datasets are still needed
  for an accuracy claim.
- Label coverage is 82% overall and near-zero for the neural metatissue panels;
  the shortfall is in the WMG `(tissue, cell)` matrix, not the cache or the
  panels. Train on the resolvable rows and report the dropped fraction rather
  than padding features with defaults.

## 11. Definition of done for the next phase

- Six datasets built on the Space, artifacts on the Hub, manifests include
  timing and peak RSS.
- A linear ranker evaluated on real panels with ancestor@k, MRR, and set
  coverage, against the `pc_wilson` baseline.
- Bugs 1–3 fixed with tests.
- No claim of accuracy from the in-domain marker benchmark.
