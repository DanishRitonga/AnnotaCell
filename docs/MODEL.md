# MODEL — rank cell types from a gene list

The model receives one gene list and one tissue. The gene list comes from one
cluster. The model ranks the cell types that the tissue can contain. The output
is a shortlist with a calibrated set. The model is a linear ranker with five
features. The model does not classify genes.

Related: [SCHEMA.md](SCHEMA.md) gives the result and artifact formats.
[PIPELINE.md](PIPELINE.md) gives the training data build.
[APP.md](APP.md) gives the serving app. [PLAN.md](PLAN.md) gives the experiment
history.

## 1. Definition

For one tissue `t`, the candidate set is the set of *leaves* in the CELLxGENE
expression summary. A leaf is a cell type with data in `t` and no observed
descendant in `t`. The model excludes ancestors. An ancestor row is a subtree
aggregate. It is not the profile of one cell type.

For each candidate `c` and the input genes `G`:

- `n_present(c)` is the number of genes in `G` that `c` has a row for.
- The gate denominator `|G|` has only genes that a candidate can express. A
  gene that occurs only on an internal row does not count.
- A candidate is eligible when `n_present(c) >= min_present`.
- `min_present = min(max(1, ceil(0.6 * |G|)), best attainable n_present)`.
  The limit keeps the shortlist not empty when the gene patterns do not
  intersect. `gate_relaxed` shows that the nominal threshold was decreased.

The model ranks candidates with a linear score over five features. The output
contains the top `k` candidates and the calibrated set from §4.

The tissue is a mandatory input. The model does not select the tissue. It ranks
cell types inside one tissue.

## 2. Features

`prediction/features.py::score_rows` calculates all features. The serving
function `score_cells` uses the same code. Thus training and inference cannot
differ.

| feature | definition | function |
|---|---|---|
| `pc_rel` | mean over present genes of `pc / max_c pc[c']` | detection relative to the best cell type in the tissue |
| `me_rel` | mean over present genes of `me / max over tissue candidates me` | intensity relative to the strongest cell type for that gene in the tissue |
| `pc_sq` | `pc_rel²` | curvature: gain at low values, saturation at high values |
| `me_sq` | `me_rel²` | same effect for intensity |
| `pc_me` | `pc_rel · me_rel` | a gene with detection and strength counts more than a gene with one of them |

`pc` is the fraction of the cells of a cell type that express the gene. Thus
`0 <= pc <= 1`. Both relative features divide by the maximum among the
**candidates in the tissue**. Thus the contribution of a gene is relative to
the strongest cell type for that gene. The snapshot maximum `gmax` is used only
by `me_norm`. `me_norm` is not one of the five shipped features.

Two earlier feature families are not shipped. `pc_rank` and `me_rank` are
percentiles for each gene. They gave similar scores but added a second
normalization. `pc_unif`, `me_unif`, `pc_weak` and `me_weak` are profile-shape
statistics. They did not beat the relative means. The grid searches are in
`train/results/feature_search_*.csv`.

## 3. Fit

`train/m3_ranker.py` fits a **conditional logit**. The loss is a listwise
softmax over the eligible candidates of each row. The fit uses L2
regularization and L-BFGS on the packed batch. All rows share one weight
vector. The loss is the negative log-likelihood of the positive candidate.

Shipped weights (`prediction/model.json`, fit on all 1,182 rows):

```
pc_rel  5.070
me_rel 22.955
pc_sq  -5.818
me_sq -12.781
pc_me   6.881
```

`me_rel` has the largest weight. The positive quadratic weights make intensity
saturate at high values. The negative `me_sq` weight makes the score bend.
`pc_sq` is negative for the same reason on detection. A linear arm with two
features gives 0.538 ancestor@1. The quadratic gives 0.549. The quadratic was
best or equal-best of nine model classes on the same folds
(`train/results/model_classes.csv`).

The data limits the model selection. A nested search over 298 degree-2 arms
selects a different arm in most folds. The search gives a **worse** result than
the fixed quadratic. The result is 0.525 against 0.549 ancestor@1 (paired
71 up / 93 down, p = 0.101). The exact@1 result is 0.603 against 0.597
(p = 0.813). The five-feature arm is selected before the search. The search
does not select it.

## 4. Calibration

The score is not a probability. The interpretable output is a set.

Split-conformal calibration calculates a threshold `q` from the score margins
of other folds. A margin is the best wrong candidate minus the best positive
candidate. The set contains every eligible candidate within `q` of the top
score. `set_coverage` is the nominal coverage (90%). `set_node_name` is the
lowest common ancestor of the set.

- `q = 2.574` for the pooled data. The measured coverage is 0.902 on 924 rows
  from other folds.
- The model uses a `q` for each tissue when the tissue has 20 or more
  calibration rows (13 of 18 tissues). If not, the model uses the pooled `q`.
  The keys are tissue ids. Thus a tissue that is absent from the artifact uses
  the pooled value.
- The set is a *confidence* device. A mixed cluster gives a larger set. The
  lowest common ancestor of that set is higher in the ontology. This behavior
  is correct.

## 5. Outputs

- **Margin** (`confidence.margin`) is the raw top1 score minus the top2 score.
  The margin has no label. Use it only with the weight scale of the artifact.
- **Lineage support** (`lineage`) is the sum of the softmax shares of the
  eligible leaves below an ancestor. The output starts at the root. Each level
  shows the strongest disjoint sibling as `rival`. A disjoint sibling does not
  contain the leaves of the term. `support - rival` is the margin of the level.
  The displayed chain follows one parent path. The calibrated-set and
  alternative LCAs use all ancestors.
- **Alternatives** are the top candidates outside the subtree of the winner.
  Each alternative gives the LCA with the winner and `lca_depth`. `lca_depth`
  is the index of the LCA on the canonical parent chain. 0 means that only the
  root is shared. A high score for an alternative shows a mixed cluster.
- **Verification** is optional. It gets `/markers` for each output cell type.
  It reports coverage, enrichment and an exact hypergeometric tail. Coverage is
  the fraction of the input genes that the cache can evaluate and that are
  markers. Enrichment compares the matches with a random draw from the cached
  genes. Verification adds information. It does not change the order.

## 6. Evaluation protocol

Each fold is one whole **CELLxGENE collection**. A fold is not one dataset.
One collection (`854c0855`, the HCA harmonization collection) contains two
datasets: skeletal muscle and pancreas. The donors do not intersect (32 against
20). If one dataset is held out and the other stays in training, the fold
leaks processing. The pool is 12 datasets in 11 collections.

Use `--folds dataset` to reproduce older numbers. The change of the key moves
the shipped model by one row (0.550 to 0.549 ancestor@1, 0.599 to 0.597
exact@1).

The rows are `(cluster, candidate)` pairs from the panels. Read
[PIPELINE.md](PIPELINE.md) §3. The counts are:

1. 1,182 rows
2. 206 unreachable rows (no positive candidate in the tissue)
3. 52 rows with no usable ranking
4. **924 scored rows**

The table has 76,530 pairs, 2,263 positives and 44,198 eligible pairs.
Training and serving use the same candidate-scoped gate. Thus the calibration
and evaluation pools are the pools that the app uses. The metrics use ranks.
`ancestor@k` counts the best positive candidate at rank `k` or better.
`exact@1` is defined only for leaf truths (464 rows). A parent label is never
a candidate.

### Shipped model

| metric | value |
|---|---|
| ancestor@1 / @3 / @5 | 0.549 / 0.768 / 0.841 |
| ancestor MRR / median rank | 0.680 / 1 |
| exact@1 (464 leaf rows) | 0.597 |
| conformal coverage at 90% | 0.902 |

### Baselines on the same folds and rows

| scorer | ancestor@1 | exact@1 |
|---|---:|---:|
| logit quadratic (shipped) | **0.549** | **0.597** |
| fixed linear, 2 features | 0.538 | 0.591 |
| GaussianNB, 3 features | 0.519 | 0.554 |
| `pc_wilson` alone | 0.517 | 0.550 |

### Strata (shipped model, from `prediction/model.json`)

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

The label closure size is the `closure_depth` stratum in the artifact. This
size is the most important error axis (0.833 to 0.524). Mixed clusters are
difficult but not frequent (88 rows below 0.80 purity). The purity band ≥0.99
gives a lower score than the band 0.90–0.99. The cause is the composition: deep
labels are more frequent in the ≥0.99 band. The cause is not the purity.
`unreachable` rows are not scored.

## 7. Gene input

`CellTypePredictor._resolve_genes` resolves each input in this order:

1. An Ensembl id, then an exact symbol. The match ignores the letter case.
2. An HGNC `alias_symbol` or `prev_symbol` from
   `dataIngestion/gene_aliases.json`. The file contains 56,016 aliases, filtered
   to the cached vocabulary. The resolver accepts an alias only when exactly
   one candidate exists in the vocabulary.
3. If no rule matches, the gene goes to `missing_genes`. The resolver refuses
   an ambiguous alias. It does not guess.

The model reports each substitution in `synonym_genes` (`BCMA → TNFRSF17`).
A gene that resolves but has no expression rows at the snapshot goes to
`uncached_genes`. The model skips that gene. The model does not treat the gene
as absent.

## 8. Limits

- **Cache coverage**: the cache contains 6,331 of approximately 60,000 genes.
  The selection of these genes is marker-biased. Thus the model cannot score
  some input genes. The panels required 77.5% coverage (expression) and 68.7%
  coverage (intensity).
- **The relative maxima use all datasets**: `pc_rel` and `me_rel` divide by the
  maxima of the candidates in the tissue. The cache contains all datasets.
  Thus the evaluation rows also set their own normalization. The effect is
  small. For the panel genes, the top two cell types are within 10% for 85% of
  the genes (median 1.01). To remove the effect, you must rebuild the cache for
  each dataset. The snapshot maximum `gmax` is not involved. It feeds only
  `me_norm`, and the shipped model does not use `me_norm`.
- **The candidate set comes from the cache**: for a tissue that is absent from
  the cache, the candidates are only the cell types in the snapshot.
- **The labels are dataset annotations**: parent labels are frequent (460 of
  924 rows). The training does not filter on purity. Use the strata table to
  read these rows.
- **The tissue is a prior**: the model is not robust to a wrong tissue. It
  ranks the cell types inside the tissue that you supply.
- **Verification null**: the hypergeometric universe is the set of genes of the
  tissue *in the cache*. This set is marker-biased. It is not the full
  transcriptome. Thus the p-values and the enrichment use a null that is
  richer than random. The values are conservative against a 20,000-gene
  universe.

## 9. Reproduce

```bash
# panels -> pair table -> metrics (baseline). --panel both is the union that
# the shipped model uses. --folds dataset reproduces the old split key.
uv run python -m train.m2_baseline --panel both
uv run python -m train.m2_baseline --panel both --folds dataset

# fit and write the artifact. The script prints the folds, the weights and the
# calibration.
uv run python -m train.m3_ranker --panel both \
  --features pc_rel,me_rel,pc_sq,me_sq,pc_me --artifact prediction/model.json

# nested arm selection: 298 degree-2 arms, 11 collection folds, about 22 min
uv run python -m train.nested_quadratic_search
```

The caches are in `train/.cache/`. Git ignores this directory. The files are
`panels*.parquet`, `pairs*.parquet`, `m2_results*.json` and
`m3_results*.json`.
