# MODEL — cell-type ranking from a marker-gene list

The task: given a cluster's DE gene list and the tissue it came from, rank the
cell types that tissue can express and return a calibrated shortlist. The model
is a five-feature linear ranker over relative expression, not a classifier over
genes. This document covers the formulation, the features, the fit, the
calibration, the evaluation, and what the numbers do not mean.

Related: [SCHEMA.md](SCHEMA.md) for the result and artifact formats,
[PIPELINE.md](PIPELINE.md) for how the training data is built, [APP.md](APP.md)
for serving, [PLAN.md](PLAN.md) for the experiment history.

## 1. Formulation

For a tissue `t`, the candidate set is the *leaves* of the tissue in the
CELLxGENE expression summary: cell types with data in `t` that have no observed
descendant in `t`. Ancestors are excluded because rollup rows are subtree
aggregates, not a cell type's own profile.

For each candidate `c` and the input genes `G` that `c` expresses:

- `n_present(c)` = |genes of `G` that `c` has a row for|
- only genes some candidate can express enter the denominator: `|G|` excludes
  genes that appear only on internal/rollup terms
- the gate marks `c` eligible when `n_present(c) >= min_present`, with
  `min_present = min(max(1, ceil(0.6 * |G|)), best attainable n_present)`. The
  clamp keeps the shortlist non-empty when gene patterns are disjoint;
  `gate_relaxed` reports that the nominal threshold was lowered.

Candidates are ranked by a linear score over five features, and the top `k`
are returned with the calibrated set described in §4.

The tissue is a required prior. The model never decides the tissue; it only
ranks cell types within one.

## 2. Features

All features are computed by `prediction/features.py::score_rows` (and the
serving wrapper `score_cells`), so training and inference cannot drift.

| feature | definition | why |
|---|---|---|
| `pc_rel` | mean over present genes of `pc / max_c pc[c']` | detection relative to the best cell type in the tissue |
| `me_rel` | mean over present genes of `me / max_(tissue candidates) me` | intensity relative to the gene's strongest cell type in that tissue |
| `pc_sq` | `pc_rel²` | curvature: a marginal gain early, saturating later |
| `me_sq` | `me_rel²` | same for intensity |
| `pc_me` | `pc_rel · me_rel` | a gene detected *and* strong should count more than either alone |

`pc` is the fraction of a cell type's cells expressing the gene, so `0 <= pc <= 1`.
Both relative features divide by the maximum among the **tissue's candidates**, so
each gene's contribution is relative to the strongest cell type for that gene;
the snapshot-wide `gmax` is used only by `me_norm`, which is not one of the five
shipped features.

Two earlier feature families are not shipped: `pc_rank`/`me_rank` (per-gene
percentiles) scored similarly but added a second normalization surface, and
`pc_unif`/`me_unif`/`pc_weak`/`me_weak` (profile-shape statistics) did not beat
the relative means. The grid searches are recorded in
`train/results/feature_search_*.csv`.

## 3. The fit

`train/m3_ranker.py` fits a **conditional logit** (listwise softmax over each
row's eligible candidates) with L2 regularisation, via L-BFGS on the packed
batch. Weights are shared across rows; the loss is the negative log-likelihood
of the positive candidate under the row's softmax.

Shipped weights (`prediction/model.json`, fit on all 1,182 rows):

```
pc_rel  5.070
me_rel 22.955
pc_sq  -5.818
me_sq -12.781
pc_me   6.881
```

`me_rel` dominates. The positive quadratic weights mean intensity saturates; the
negative `me_sq` is what bends the score over. `pc_sq` is negative for the same
reason on detection. A linear arm (two features) scores 0.538 ancestor@1 against
0.549 for the quadratic; the quadratic was best or tied-best of nine model classes on
identical folds (`train/results/model_classes.csv`).

Model selection is data-limited: a nested search over 298 degree-2 arms chooses
a different arm in most folds and scores **worse** than the fixed quadratic
(0.525 vs 0.549 ancestor@1, paired 71 up / 93 down, p = 0.101; exact@1 0.603 vs 0.597, p = 0.813). The
five-feature arm is chosen a priori, not selected by the search.

## 4. Calibration and the calibrated set

The score is not a probability; the interpretable output is a set.

Split-conformal calibration fits a threshold `q` on out-of-fold score margins
(best wrong candidate minus best positive). The set is every eligible candidate
within `q` of the top eligible score; `set_coverage` is the nominal coverage
(90%), and `set_node_name` is the lowest common ancestor of the set.

- `q = 2.574` pooled, empirical coverage 0.902 on 924 out-of-fold rows.
- Per-tissue `q` is used when a tissue has at least 20 calibration rows
  (13 of 18 tissues); otherwise the pooled `q` applies. Keys are tissue ids, so
  a tissue absent from the artifact falls back cleanly.
- The set is a *confidence* device: a mixed cluster yields a larger set whose LCA
  is higher in the ontology, which is the intended behaviour.

## 5. Derived outputs

- **Margin** (`confidence.margin`) = raw top1 − top2 score. Label-free; useful
  only relative to the artifact's weight scale.
- **Lineage support** (`lineage`) = softmax shares over eligible leaves, summed
  per ancestor, reported root first with each level's strongest disjoint sibling
  as `rival` (sibling leaves the term does not own). `support - rival` is a
  per-level margin over disjoint shares. The displayed chain follows one parent
  path; the calibrated-set and alternative LCAs use full ancestor closures.
- **Alternatives** = top-ranked candidates outside the winner's subtree, with
  the LCA against the winner and `lca_depth` (index of the LCA along the
  canonical parent chain, 0 = only the root is shared). A
  high-scoring alternative is the signature of a mixed cluster.
- **Verification** (optional, stage two) fetches `/markers` for each returned
  cell type and reports coverage (share of the input genes the tissue's cache can
  evaluate that are markers), enrichment over a random draw from those cached
  genes, and an exact hypergeometric tail. It annotates; it never reorders.

## 6. Evaluation protocol

Folds are whole **CELLxGENE collections**, not datasets. One collection
(`854c0855`, the HCA harmonization umbrella) contributes two datasets —
skeletal muscle and pancreas — with disjoint donors (32 vs 20, no shared ids),
so holding out one while the sibling trained would leak processing across the
fold. The pool is 12 datasets over 11 collections.

The split key can be changed with `--folds dataset` to reproduce older numbers;
the key change alone moves the shipped model by one row (0.550 → 0.549
ancestor@1, 0.599 → 0.597 exact@1).

Rows are `(cluster, candidate)` pairs built from the panels (see
[PIPELINE.md](PIPELINE.md) §3). 1,182 rows → 206 unreachable (no positive among
the tissue's candidates) → 52 without a usable ranking → **924 scored**, 76,530
pairs, 2,263 positives, 44,198 eligible. Training and serving use the same
candidate-scoped gate, so the calibration and evaluation pools are the ones the
app sees. Metrics are rank-based: `ancestor@k` counts the best positive
candidate ranked at `k`; `exact@1` is defined only for leaf truths (464 rows),
since a parent label is never a candidate.

### Shipped model

| metric | value |
|---|---|
| ancestor@1 / @3 / @5 | 0.549 / 0.768 / 0.841 |
| ancestor MRR / median rank | 0.680 / 1 |
| exact@1 (464 leaf rows) | 0.597 |
| conformal coverage at 90% | 0.902 |

### Baselines (same folds, same rows)

| scorer | ancestor@1 | exact@1 |
|---|---:|---:|
| logit quadratic (shipped) | **0.549** | **0.597** |
| fixed linear, 2 features | 0.538 | 0.591 |
| GaussianNB, 3 features | 0.519 | 0.554 |
| `pc_wilson` alone | 0.517 | 0.550 |

### Stratified (shipped model, from `prediction/model.json`)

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

Reading: label depth (ancestor-closure size, the `closure_depth` stratum in the
artifact) is the dominant error axis (0.833 → 0.524), and mixed clusters
are hard but rare (88 rows below 0.80 purity). The ≥0.99 purity band scoring
below 0.90–0.99 is composition — it is dominated by deep labels — not a purity
effect. `unreachable` rows are excluded, not scored.

## 7. Gene input handling

`CellTypePredictor._resolve_genes` resolves each input in order:

1. Ensembl id (case-insensitive), then exact symbol (case-insensitive);
2. HGNC `alias_symbol` / `prev_symbol` from `dataIngestion/gene_aliases.json`
   (56,016 aliases filtered to the cached vocabulary), accepted only when
   exactly one candidate exists in the vocabulary;
3. otherwise the gene is reported in `missing_genes`; an ambiguous alias is
   refused, never guessed.

Substitutions are reported in `synonym_genes` (`BCMA → TNFRSF17`). Genes that
resolve but have no expression rows at the snapshot are reported in
`uncached_genes`; they are skipped, not treated as absent.

## 8. Known limits

- **Cache coverage**: the cache holds 6,331 of ~60k genes (marker-biased), so
  some input genes are never scored. Panels required 77.5% (expression) and
  68.7% (intensity) coverage.
- **Relative maxima are transductive**: `pc_rel`/`me_rel` divide by maxima over
  the tissue's candidates in the cache, which aggregates every dataset, so
  evaluation rows contribute to their own normalization. The effect is bounded —
  for panel genes the top two cell types are within 10% for 85% of genes (median
  1.01) — and cannot be removed without rebuilding the cache per dataset. The
  snapshot-wide `gmax` is *not* involved: it feeds only `me_norm`, which the
  shipped model does not use.
- **Candidate set comes from the cache**, so an unseen tissue is silently
  limited to the cell types the snapshot holds.
- **Labels are dataset annotations**: parental labels are common (458 of 921
  rows) and purity is not filtered at training time. The stratified table is the
  honest way to read those rows.
- **Tissue prior**: the model is not robust to a wrong tissue; it ranks within
  whatever tissue it is given.
- **Verification null**: the hypergeometric universe is the tissue's genes *in
  the cache* (a marker-biased subset), not the full transcriptome, so p-values
  and enrichment are computed against a richer-than-random null and are
  conservative relative to a 20k-gene universe.

## 9. Reproducing

```bash
# panels -> pair table -> metrics (baseline) ; --panel both is the union the
# shipped model is trained on, --folds dataset reproduces the old split key
uv run python -m train.m2_baseline --panel both
uv run python -m train.m2_baseline --panel both --folds dataset

# fit + write the artifact (prints the folds, weights and calibration)
uv run python -m train.m3_ranker --panel both \
  --features pc_rel,me_rel,pc_sq,me_sq,pc_me --artifact prediction/model.json

# nested arm selection (298 degree-2 arms, 11 collection folds, ~22 min)
uv run python -m train.nested_quadratic_search
```

Caches live in `train/.cache/` (gitignored): `panels*.parquet`,
`pairs*.parquet`, `m2_results*.json`, `m3_results*.json`.
