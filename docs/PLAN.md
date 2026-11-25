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

## 4. ETL on the Hugging Face Space

Measured profile: **2 vCPU, 16 GB RAM**, 474 GB free disk, ~225 MB/s to the
CELLxGENE CDN, ~68 ms RTT to Census `us-west-2`, ~21 ms TLS to the H5AD host.
Colab is 46–116 MB/s; local is 0.6–1.3 MB/s. All ingestion runs in the Space.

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
   blacklist (`space/marker_gene_blacklist.json`), keep `logfc >= 0.5`,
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

The Space code is `space/` (`app.py`, `Dockerfile`, `requirements.txt`,
`README.md`). `/inspect` reports the h5ad structure (obs/var columns, raw vs X,
integer sample, group candidates, labels) before any build. `/build` starts a
background job; `/jobs/{id}` polls it. One build at a time; 2 vCPU/16 GB is
protected by the per-cluster cap.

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
`scripts/build_all.py --resume`/`--force` is the resumable driver.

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

Current: GaussianNB on `pc_wilson`, `me_norm`, `vote_frac`. Measured on the
reconstructed 514/223 group split: model 0.807 top-1, `pc_wilson` alone 0.789,
logistic 0.798, MLP 0.789, HistGBM 0.762; paired 6 vs 2, p = 0.29. Do not add
capacity on this feature set.

**Measured training surface (2026-11-24 panels):** 475 rows resolve against
`/query` over 18 tissues, giving 15,105 (row, candidate) pairs; median 28
eligible candidates per row; the truth passes the `n_present` gate in 416/475
rows (87.6%). Excluding panels below 50% label coverage leaves 437 rows, 13
tissues, 14,830 pairs, 391 top-1-reachable (89.5%); 46 rows have ≤1 eligible
candidate and are excluded from ranking metrics. At ~15k pairs the M2 model
stays GaussianNB — it also yields the log-odds margin the confidence contract
needs — and the linear conditional logit is M3. No capacity or new feature
family before the `gmax` skew is fixed: `pc_wilson` alone is within 0.018 of
the three-feature model, so the current family is saturated.

Next:

1. **Formulation**: rank, don't classify. Conditional logit / pairwise linear
   ranker over the tissue's candidates, per-group normalization.
2. **Features**: identity-aware marker overlap weighted by `specificity` and
   `marker_score`, best rank, counts in top 10/25/50; tissue-relative ranks of
   `pc`/`me`; panel quality (K, fraction present in tissue, score entropy);
   ontology context (depth, sibling max). Drop or decorrelate `vote_frac`
   (correlation 0.916 with `pc_wilson`).
3. **Calibration**: per-tissue conformal sets at 90% coverage; abstention from a
   precision–coverage curve, not a hand-set `margin < 1.5`.
4. **Complexity**: linear first; shallow GBM only after the benchmark shows a
   significant gap. No GMM/MLP/GNN.

**Feature study (2026-11-24 panels, single-feature ranking over eligible
candidates; ancestor@1 / exact@1 on leaf rows).** `log(pc)` 0.622/0.673,
`pc_wilson` 0.597/0.643 (z = 1.0: 0.610), `sqrt(pc)` 0.605/0.638, raw `pc`
0.589/0.618, `vote_frac` 0.456/0.477, `me_norm` 0.388–0.390/config,
`n_sum`/`tpc_mean` 0.358 (collinear, ρ = 0.73). Mean beats max (0.597 vs
0.368). Paired tests, exact@1 / ancestor@1: raw vs Wilson p = 0.27 / 0.69;
raw vs `log(pc)` p = 0.013 / 0.035; Wilson vs `log(pc)` p = 0.31 / 0.17 —
uncorrected, so suggestive, not settled. Feature
ρ: pc family 0.92–1.00, `vote_frac` 0.75, `me_norm_global` vs `_tissue` 0.82.
Consequences: the Wilson transform is defensive, not a ranking lever on this
data; M2 ablates `{pc_wilson, me_norm, vote_frac}` against
`{log(pc), me_norm, vote_frac}` on identical rows; add no cell-count features;
the `gmax` fix is a correctness fix with no expected metric gain.

**M2 result (2026-11-25, leave-one-dataset-out).** Row accounting: 578 rows ->
102 unreachable -> 58 with no eligible candidate, 4 with one, 19 without an
eligible positive -> 395 scored; 37,462 pairs, 1,114 positives, 15,358 eligible
(the metric fix excludes single-candidate rows). NB on
`{pc_wilson, me_norm, vote_frac}`: ancestor@1 0.585, @3 0.797, @5 0.868, MRR
0.708, exact@1 0.629. `pc_wilson` alone: 0.592, 0.818, 0.876, 0.717, 0.640.
`log(pc)` arm: 0.575, 0.792, 0.856, 0.703, 0.589. Feature ablation
(ancestor@1 / exact@1): `pc` 0.592/0.640, `pc+me` 0.587/0.635, `pc+vote`
0.585/0.619, all three 0.585/0.629, `me+vote` 0.527/0.528. Per dataset the
model wins only on brain (+0.079) and bone marrow (+0.027) and loses on heart
(−0.047) and skin (−0.077). **Conclusion: the two extra features double-count
correlated evidence and add noise; nothing from M2 ships.**

**M3 result (2026-11-25, same folds and rows).** Linear conditional logit on
`{pc_rel, pc_rank}`: ancestor@1 0.625, @3 0.803, @5 0.871, MRR 0.734, exact@1
0.665. Baseline `pc_wilson`: 0.592 / 0.818 / 0.876 / 0.717 / 0.640. Nested
selection (arm chosen inside each outer fold) picked `{pc_rel, pc_rank}` in all
12 folds and scored identically, so the gain is not arm-selection bias. Paired
ancestor@1: +23/−10, McNemar p = 0.035, bootstrap 95% CI [+0.005, +0.063].
`pc_rel` = mean over present genes of `pc / max pc` among the tissue's
candidates; `pc_rank` = mean percentile of the candidate's `pc` per gene. Both
are row-relative transforms of the same `/query` rows, no fitted weights.
Single-feature: `pc_rel` 0.610/0.650, `pc_rank` 0.600/0.665, `pc_wilson`
0.592/0.640, `pc_win` 0.516/0.538. Learned weights per fold: `pc_rel`
+4.08±0.13, `pc_rank` +3.60±0.36 (no intercept; a per-row constant cannot
change the order). The gain is at the top: @3/@5 do not improve. Not shippable yet — `prediction/features.py` and `predict` do not
compute the specificity transforms, and the artifact is NB-shaped.

**Why the specificity transforms win (checked 2026-11-25).** Not because
high-reading genes are non-specific: across 6,716 `(row, gene)` instances,
ρ(max `pc`, `(max−median)/max`) = −0.01, ρ(global max `me`, specificity) =
−0.07, and both are slightly *negative* for the truth being the top expresser
(ρ = −0.13 for max `pc`). Restricting the ranking to the panel's more specific
half leaves top-1 unchanged (0.474 → 0.474); the background half is worse
(0.425). The mechanism is weight equalisation: absolute `pc` weights each gene
by its expression magnitude, which carries no specificity, so genes that read
high everywhere consume the average. Panels built from highly expressed genes
are harder (baseline top-1 0.54 / 0.49 / 0.49 / 0.38 across `me` quartiles,
ρ = −0.12, p = 0.009), and the best row-level predictor of absolute-scoring
success is the share of genes on which the truth is the top expresser
(ρ = 0.66). The truth is the top expresser on only 38.4% of genes.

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
- Protocol as implemented in `train/m2_baseline.py`: leave-one-dataset-out over
  the 12 datasets; rank only eligible candidates; average-rank ties; the truth
  counts as reached when any descendant leaf ranks; `exact@1` only on leaf
  truths; identical row sets for every scorer.
- Report **reachable rows** separately: a row whose truth fails the `n_present`
  gate cannot be ranked top-1 (59/475 today). Report per-tissue tables; 5 of the
  22 panels are below 50% label coverage and 46 rows have ≤1 eligible candidate.
- The real-cluster number is the headline; 0.80 is a plumbing test (it came from
  a marker-based split and does not transfer to these panels).

## 7. Bugs to fix before trusting outputs

1. **Verification universe**: `matched > draws` is possible (plasma cell:
   matched 22, draws 1, enrichment 2767, p = 1.0). Intersect the marker list and
   matches with the tissue universe; assert `matched <= draws`.
2. **Gate denominator**: `min_present` counts genes expressed anywhere, not in
   the tissue; a tissue-mismatched panel makes the gate unreachable. Use the
   tissue's present genes; align `n_present_ratio`.
3. **Offline prediction**: `predict` hits the network for any resolved gene
   without cached rows. Add `allow_network=False`/strict-cache mode, per-gene
   failure isolation, and report unavailable genes.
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
- `train/`: panel/benchmark scripts (to be written) run with
  `uv run --group train python -m train.<script>`.
- `space/`: the Docker Space service. One sync path:
  - **local**: `scripts/install_hooks.sh` installs a post-commit hook; every
    commit on `main` that touches `space/` uploads it to the Space via
    `scripts/sync_space.py`. No push to GitHub is required. SSH is the default
    transport; it clones `git@hf.co:spaces/<HF_SPACE>`, mirrors `space/`,
    commits and pushes. Credentials come from `.env.hf` (gitignored) or the
    environment; only `HF_SPACE` is required for SSH. There is no GitHub
    Actions workflow.
- Required configuration:
  - local `.env.hf` with `HF_SPACE`; `HF_TOKEN` only for `HF_TRANSPORT=api`;
  - Space secrets `HF_TOKEN`, `HF_DATASET`, optional `HF_DATASET_PRIVATE`,
    optional `BUILD_TOKEN`.
- `scripts/build_all.py`: resumable panel-batch driver (`--resume`, `--only`,
  `--k`, `--cap`); reads `/datasets`, skips existing manifests, records failures.
- `space/` is not a uv project; it builds from its own Dockerfile.

## 9. Milestones

| milestone | output | acceptance |
|---|---|---|
| M0 | repo/space setup | `uv sync` on 3.13; space builds; `/probe` reports limits |
| M1 | 12 datasets (done 2026-11-24) | panels/labels in the HF Dataset; manifests with peak RSS |
| M2 | baseline evaluation (done 2026-11-25) | 398 scored rows, 12 LODO folds: NB(3 features) 0.588 anc@1 / 0.633 exact@1 vs `pc_wilson` 0.595 / 0.643 — the model does not beat the baseline, so nothing ships from M2 |
| M2b | data-volume ablation | hold features/model/snapshot fixed; add datasets to grow trainable rows per tissue; report the learning curve of ancestor@k vs rows per tissue (no reference-coverage claim) |
| M3 | ranker + calibration (ranker done 2026-11-25) | conditional logit `{pc_rel, pc_rank}`: 0.625 anc@1 / 0.665 exact@1 (+0.033/+0.025 over `pc_wilson`, p = 0.035), stable under nested selection; serve-time features and conformal sets still to do |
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
