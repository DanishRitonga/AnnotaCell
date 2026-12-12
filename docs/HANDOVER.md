# HANDOVER

> **Historical (generation 1).** This describes the marker-based
> GaussianNB pipeline and is kept for context only. The current system is in
> [MODEL.md](MODEL.md), [PIPELINE.md](PIPELINE.md) and [SCHEMA.md](SCHEMA.md).

Context for the next agent. Written 2026-11-20 against commit `5dfd362` (`main` == `origin/main`, https://github.com/DanishRitonga/AnnotaCell).

---

## 1. What this project is

AnnotaCell annotates scRNA-seq clusters. You give it a list of marker genes (or a `cluster,gene` CSV) **and the tissue the sample came from**; it returns a ranked shortlist of cell types, an ontology lineage path, and evidence for/against each candidate.

This repo currently contains **two generations** of code:

| | Generation 1 (legacy) | Generation 2 (current work) |
|---|---|---|
| Location | `AnnotaCell.ipynb`, `AnnotaCell.py`, `backend/`, `frontend/` | `dataIngestion/`, `prediction/`, `scripts/` |
| Data | CELLxGENE HTTP API + **Postgres** + LLM web search | CELLxGENE HTTP API + **local SQLite cache**, no LLM, no Postgres |
| Logic | weighted sum of tuned constants (abundance-biased) | learned model over tissue-relative features + marker verification |
| Status | works, but the decision logic is known-bad; do not extend | **This is the project** |

This file is `docs/HANDOVER.md`; `docs/HANDOVER-generation1.md` is an untracked review of generation 1. Its findings drove the rewrite; its closing "metric definitions from the API" section is still the clearest reference for `me`/`pc`/`tpc`/`n` semantics and the `/markers` output. Read it, but ignore its status claims.

---

## 2. Status snapshot

Working, committed, pushed:

- `dataIngestion/client.py` — `CellxGeneClient`: SQLite write-through cache over the CELLxGENE Discover API, plus ontology helpers (`is_leaf`, `leaves`, `tissue_leaves`, `ancestors`, `lineage_path`).
- `prediction/` — two-stage predictor: GaussianNB ranking over 3 features, then `/markers` verification with exact hypergeometric enrichment.
- `prediction/model.json` — trained artifact (snapshot `1762972271`, 15 tissues; 735 groups, of which 514 trained / 221 held out).
- `scripts/fetch_all_genes.py` — resumable cache warmer.

Not started / incomplete:

- No CSV → predictions driver (`cluster,gene` in, table out). This is the smallest useful next step.
- Only **15 of 64** tissues have marker data (796 `(tissue, cell)` groups). Full fetch never run.
- `backend/app.py` is still the `{"Hello": "World!"}` stub; `frontend/` still has a no-op button. Nothing is wired to `prediction/`.
- `psycopg2-binary` and `dotenv` remain in `pyproject.toml` only for legacy `backend/annotacell.py`.

---

## 3. Quick start

Requires `uv` (project is `requires-python = ">=3.14"`). Nothing needs `.env`, Postgres, or network for prediction — only the SQLite file.

```bash
# Train (writes prediction/model.json). ~90 s on the current 26.8M-row cache.
uv run python -m prediction.train --db cellxgene.sqlite --out prediction/model.json

# Add missing expression rows for marker genes (resumable; API-bound, ~0.15 genes/s).
uv run python scripts/fetch_all_genes.py --db cellxgene.sqlite --batch-size 6
```

```python
from dataIngestion.client import CellxGeneClient
from prediction import CellTypePredictor, MarkerVerifier

client = CellxGeneClient("cellxgene.sqlite")   # NOTE: default is "ontology.sqlite"
predictor = CellTypePredictor(client)

result = predictor.predict(
    ["CD14", "LYZ", "S100A8", "S100A9", "FCN1"],
    "bone marrow",           # name, exact id, or substring (ambiguity raises)
    top_n=10,
)
result = MarkerVerifier(client).verify(result)   # annotates; never reorders

for p in result.predictions[:5]:
    v = p.verification
    print(p.rank, p.cell_name, round(p.score, 3),
          None if v is None else (v.coverage, v.p_value))
print(result.lineage[-1].cell_name, result.confidence.margin)
```

`predict.py` has no `__main__`; it is a library, not a CLI.

Smoke tests (with the committed `model.json` and current cache):

| tissue | genes | expected top-1 | margin |
|---|---|---|---|
| bone marrow | `MZB1, JCHAIN, IGHG1, IGKC, XBP1` | plasmablast (alt: plasma cell) | 5.96 |
| bone marrow | `CD14, LYZ, S100A8, S100A9, FCN1` | classical monocyte | 6.23 |
| skin | `DSP, S100A14, AQP3, KRT14, LY6D` | prickle cell | 4.08 |

---

## 4. Architecture

```
genes + tissue name
        │
        ├─ resolve symbols → Ensembl          (client.gene_to_ensembl; local `gene` table)
        ├─ resolve tissue → UBERON id         (exact id / exact name / substring)
        │
   STAGE 1  candidate set = client.tissue_leaves(tissue_id)
        │   fetch /query expression for the genes (cache first)
        │   per (candidate cell type) compute pc_wilson, me_norm, vote_frac
        │   rank by GaussianNB log-odds  →  predictions, lineage, alternatives, confidence
        │
   STAGE 2  for top-N: fetch /markers(tissue, cell_type, 50)
        │   coverage, enrichment, exact hypergeometric p_value, per-gene evidence
        │   annotate only — does not reorder
        ▼
   PredictionResult (pydantic, prediction/schemas.py)
```

Two design decisions to preserve:

1. **The tissue is a mandatory prior.** It defines the candidate set. There is no cross-tissue search and no fallback to "all cell types".
2. **No hand-tuned weights.** The only learned component is a 3-feature GaussianNB. Constants that remain (`z`, `min_present_frac`, `BATCH_SIZE`) are convention-derived, not fitted.

---

## 5. Data layer

### Tables (`cellxgene.sqlite`, gitignored)

```sql
tissue(id PK, name)            -- from /filters tissue_terms
cell(id PK, name)              -- from /filters cell_type_terms, extended by ids observed in /query
gene(id PK, name)              -- Ensembl id → symbol (60,810 rows, from /primary_filter_dimensions)
meta(key PK, value)            -- organism=NCBITaxon:9606, snapshot_id=1762972271
marker(tissue_id, cell_id, gene_id, marker_score, specificity, snapshot_id,
       PK(tissue_id, cell_id, gene_id))
expression(gene_id, tissue_id, cell_id, me, n, pc, tpc, snapshot_id,
       PK(gene_id, tissue_id, cell_id))
```

All child tables have `REFERENCES ... ON DELETE CASCADE`. `get_ontology(refresh=True)` wipes **every** table (including `expression` and `marker`) before refilling the vocabularies — it is a destructive full reset, not a merge.

### Current contents (measured)

| item | value |
|---|---|
| file size | 5.66 GB |
| expression rows | 26,833,306 |
| distinct genes in expression | 6,305 |
| tissues / cell types | 64 / 874 |
| marker rows | 32,621 over **15 tissues**, 796 `(tissue, cell)` groups |
| marker genes cached | 5,836 of 5,858 (**22 missing**) |

The DB is **not in git**. A fresh clone has no data; you must rebuild it by iterating `client.get_markers(...)` over tissues (hours) and then `scripts/fetch_all_genes.py` (more hours).

### Invariants and traps

- **Snapshot pinning.** `meta.snapshot_id` is set on first write; every write and read is filtered by it. Never mix snapshots — CELLxGENE aggregate values change between builds, and `model.json` records the snapshot it was trained on.
- **Marker caching is conditional.** `get_markers` only persists when `n_markers == 50 (FULL_MARKERS)` *and* `test == "ttest"`. A truncated or differently-tested call must not overwrite the cached list.
- **`/query` gene limit.** Send at most 6 genes per request (`BATCH_SIZE = 6`); batch and upsert.
- **No ENSEMBL mapping in the ontology package.** `cellxgene-ontology-guide` supplies only the DAG (`_ancestors`, `_children`, `_parents`); it has no gene cross-reference. The local `gene` table is filled from `/primary_filter_dimensions → gene_terms`, and symbols resolve through it.
- **Cell ids are seeded, then observed.** `/filters` gives the vocabulary; `_observe_cell_types()` adds ids that only appear in `/query` responses (rollup ancestors). It must invalidate `_tissue_leaves` (it does) — otherwise `tissue_leaves` returns stale ids.
- **`tissue_leaves()` is not `leaves()`.** This is the single highest-value correction in the codebase (see §7).
- **Missing evidence is `None`, never `0.0`.** The legacy pipeline cached `0.0` when a web search returned nothing, turning "no literature" into a permanent negative. Do not reintroduce that.

---

## 6. Model

`prediction/model.json` (tracked):

```json
{"version":1, "snapshot_id":"1762972271",
 "features":["pc_wilson","me_norm","vote_frac"],
 "z":1.959963984540054, "min_present_frac":0.6,
 "markers_per_group":5, "prior":[0.99038,0.00962],
 "trained_on":{"groups":514,"rows":267110,"positives":2570,"tissues":15}}
```

Feature definitions (`prediction/features.py`):

All three features are computed by `score_rows` over **only the input genes the candidate actually expresses** (there are `n_present` of them, and each feature is a mean over that subset, so a candidate is not punished for genes it does not express — the gate handles that):

- `pc_wilson` — mean of the Wilson lower bound (z=1.96) of `pc`, with `total = n / pc` (the cell type's cell count, recovered exactly). One expressing cell out of one is not the same evidence as 500/500; raw `pc` is never ranked on.
- `me_norm` — mean of `me / gmax[gene]`, where `gmax` is the largest `me` observed for that gene **across every tissue and cell type** in the fetched summary (`per_gene_max` / `per_gene_max_from_summary`). Per-gene scaling stops high-dynamic-range genes from dominating; the legacy global min–max across the whole long table is not repeated.
- `vote_frac` — share of those present genes whose Wilson bound clears `VOTE_THRESHOLD = 0.5`. It measures how *decisively* the candidate expresses the panel, not how many rivals it beat (it is not an argmax vote).
- Eligibility: `n_present >= min_present`, with `min_present = min(K, ceil(0.6 * K))`. If no candidate passes, the gate is relaxed and `result.gate_relaxed = True` rather than returning an empty list.

`n` and `tpc` were **tested and rejected** as features: `tpc` is negatively correlated with specificity (ubiquitous genes), and `n` is redundant with `pc × abundance`, which is the abundance bias the rewrite exists to remove.

Confidence (`Confidence` in `schemas.py`):

- `margin` = top1 − top2 **raw log-odds** from `decision_scores`, not the sigmoid output (which saturates and destroys the gap). `margin < 1.5` flags a mixed cluster: 13/19 impure clusters caught, 0/7 false alarms on hand-checked clusters.
- `n_present_ratio` — fraction of the input genes the winner actually expresses. Informative on a 20k-gene input, weak on a 461-gene panel.
- `alternatives` — top predictions outside the winner's subtree, with `lca_depth`; two deep lineages both scoring well is the doublet signal.

Verification (`prediction/verify.py`):

- `coverage = matched / k` — size-dependent; for display only.
- `enrichment = matched / expected`, `expected = draws * len(markers) / len(universe)`, where `universe` = genes expressible in that tissue. A single lucky match at small `k` reads ~25×, so **threshold on `p_value`**, not enrichment.
- `p_value` = exact hypergeometric tail `P(X >= matched)`.
- No marker list ⇒ `coverage is None`. Absence of a marker list is not evidence against.

---

## 7. Evaluation: what the numbers mean

`model.json → evaluation` (221 held-out groups of 735; 514 trained) — **from the model.json currently in git**:

| input | top1 | r@5 | MRR |
|---|---|---|---|
| clean markers | 0.801 | 1.000 | 0.886 |
| 1 swapped (ambient) | 0.769 | 1.000 | 0.862 |
| 2 swapped (ambient) | 0.643 | 0.977 | 0.783 |
| 1 swapped (cross-type) | 0.706 | 0.995 | 0.823 |
| 2 swapped (cross-type) | 0.584 | 0.982 | 0.735 |

**Retraining is not reproducible while the cache grows.** A retrain on the current 6,305-gene cache (2026-11-20) keeps clean top-1 at 0.801 but moves the swap rows: ambient 0.765 / 0.656, cross-type 0.679 / 0.602, and the fitted `theta` shifts in the third decimal. `per_gene_max` is computed over all cached rows, so added genes change `me_norm`. Decide deliberately whether to retrain-and-commit; do not assume the artifact matches a fresh clone's cache.

By input size `K` (top1 / ancestor@1): K=1 `0.62 / 0.00`, K=2 `0.75 / 0.13`, K=3 `0.75 / 0.35`, K=20 `0.92 / 0.90`.

**These are in-domain and optimistic**: the input panel is the true cell type's own `/markers` output, and the candidate set is derived from the same data. Real clusters supply differential-expression panels that are noisier, often mix neighbours, and sometimes contain no genes for the true type at all. Use §7's real-cluster numbers for field expectations.

Real HCC bone-marrow clusters (Leiden + Wilcoxon, K=20, 26 clusters, mean purity 0.61): exact@1 0.269, ancestor@1 0.308, exact@5 0.654, ancestor@5 0.846. Stratified by purity: ≥0.8 → 0.57/0.71/1.00; 0.5–0.8 → 0.33/0.33/0.67; <0.5 → 0.00/0.14/0.71 (exact@1/ancestor@1/ancestor@5).

Lymph node (7 clusters): exact@1 0.000, ancestor@1 0.286, ancestor@5 0.429 — **every ground-truth label there is a non-leaf**, so exact@1 is the wrong metric; report ancestor@k for such datasets.

Observed failure modes: ground truth unreachable from the candidate set; genuinely mixed clusters; sibling confusion (CD4 → CD8 memory, Treg → Tfh). `K <= 2` is largely unrecoverable regardless of model.

---

## 8. Highest-value traps (things that cost real debugging time)

1. **Candidate set must be `tissue_leaves(tissue_id)`.** `leaves()` = ontology leaves, which omits cell types that occur in a tissue but are never subdivided *there* (plasma cell, classical monocyte, erythroid progenitor). This was the largest single real-data win — do not "simplify" it back to `leaves()`.
2. **Cache the snapshot, and refuse mixed snapshots.** Silent value drift otherwise.
3. **`INSERT OR IGNORE`/`REPLACE` + cascade deletes** are load-bearing in `client.py`.
4. **Don't rank on `score` alone when margin is small** — surface `confidence.margin` and `alternatives`.
5. **Don't quote 0.80 as accuracy.** See §7.
6. **`ok`-looking verify output can be noise.** With K=5, one match gives 20% coverage.

---

## 9. Next steps, in effort order

### A. CSV → predictions driver (small, ~1 hour)
`scripts/predict_csv.py --csv clusters.csv --tissue "bone marrow" [--top 10]`, expecting `cluster,gene` (optionally `cluster,gene,score`). Group + dedupe per cluster, order genes by score if present, call `predict` + `verify`, emit one row per `(cluster, rank)` with `cell_name, score, margin, coverage, p_value, lineage`. This is the acceptance test for everything else and the input shape the frontend will produce.

### B. Full 64-tissue marker fetch (large, hours)
`scripts/fetch_all_markers.py`, resumable, modelled on `fetch_all_genes.py`: enumerate `tissue` × candidate `cell` ids (from `/primary_filter_dimensions` or by querying expression), call `get_markers(FULL_MARKERS, "ttest")`. ~5,570 `(tissue, cell)` calls at ~0.15/s ≈ 2–6 h. Then `fetch_all_genes.py` for the new genes (~4–10 h; DB grows to ~10–15 GB). Then retrain and re-run §7's real-cluster eval before trusting it.

### C. Wire backend + frontend (deferred until A)
Replace the FastAPI stub with `POST /predict` (tissue + genes → `PredictionResult.model_dump()`), then point the Streamlit button at it. The FE already does upload → cluster extraction → symbol mapping; it lacks only the call, a tissue selector (**mandatory**), and a results table.

### D. Optional: analytical export (see §10)
Only if training/analysis speed becomes a problem.

### E. Modelling follow-ups
The sibling confusions (CD4→CD8 memory, Treg→Tfh) are the largest remaining real-data error class. Options: add discriminating marker features for the top-2 pair, or a pairwise re-ranker trained on the confusion pairs. Do not add `n`/`tpc`.

---

## 10. DuckDB / Parquet (investigated, not adopted)

Measured on this DB (16 cores; DuckDB 2.0.0):

| query | SQLite | DuckDB via SQLite scanner | native DuckDB |
|---|---|---|---|
| `DISTINCT gene_id` (26.8M rows) | 1,137 ms | 294 ms | 11 ms |
| `tissue_leaves` | 1,524 ms | 382 ms | 10 ms |
| training rows, 15 tissues | 2,826 ms | 328 ms | 19 ms |
| `MAX(me) GROUP BY gene_id` | 3,896 ms | 321 ms | 10 ms |
| gene+tissue point lookup | **0.1 ms** | 12 ms | 20 ms (Parquet) |

- Analytic scans: **100–375×** faster (columnar + 16-thread intra-query parallelism).
- Point lookups: **200× slower** — the serve path stays on SQLite.
- Size: 5.66 GB SQLite → 3.11 GB DuckDB mirror (full `COPY FROM DATABASE` = 91.7 s) → **442 MB** Parquet for `expression` (zstd).
- Dependency: `duckdb` = **1 package, 0 transitive deps, 66 MB on disk, +120 ms import**.
- Blockers for replacing SQLite: no `ON DELETE CASCADE` (parse error), `INSERT OR IGNORE` → `ON CONFLICT`, single-writer file lock, and the `sqlite` scanner extension is downloaded at runtime (fails in a no-egress image).
- Caveat: training is ~87 s total, only ~13 s of which is SQL; the rest is Python feature assembly. The 100× only materialises if the aggregation moves into SQL (`GROUP BY tissue, cell` joined to a `VALUES` gene list).

Recommendation if pursued: SQLite stays authoritative; add `scripts/export_mirror.py` writing **Parquet** (not a DuckDB mirror), and a `--source parquet|sqlite` switch in `train.py` defaulting to SQLite. Do not dual-write.

---

## 11. File map

| path | role |
|---|---|
| `dataIngestion/client.py` | `CellxGeneClient`: API + SQLite cache + ontology. All I/O goes through here. |
| `dataIngestion/models.py` | Pydantic `Marker`, `MarkerList`, `ExpressionSummary`, `ExpressionRow`, `TISSUE_STATS`. |
| `prediction/features.py` | Pure scoring core: wilson, `minimum_present`, per-gene max, `score_rows`/`score_cells`, `order_candidates`, `build_lineage`, `decision_scores`, `sigmoid`. No I/O. |
| `prediction/predict.py` | Stage 1: `CellTypePredictor.predict(genes, tissue, top_n)`. |
| `prediction/verify.py` | Stage 2: `MarkerVerifier.verify(result, top_n)`, `hyper_tail`. |
| `prediction/train.py` | Offline trainer CLI (`--db --out --seed --markers-per-group`). |
| `prediction/schemas.py` | Output contracts (`PredictionResult`, `Prediction`, `Verification`, `Confidence`, `AlternativeLineage`, `LineagePrediction`, `GeneEvidence`). |
| `prediction/model.json` | Trained artifact; tracked; records snapshot + eval. |
| `scripts/fetch_all_genes.py` | Resumable missing-gene fetcher (has `sys.path` bootstrap for direct execution). |
| `cellxgene.sqlite` | Gitignored cache, 5.66 GB. |
| `AnnotaCell.ipynb`, `backend/`, `frontend/` | Legacy generation 1. Read-only reference. |
| `docs/HANDOVER-generation1.md` | Untracked review of generation 1; API metric definitions still useful. |

Scratch evaluation assets (not in repo): `/tmp/opencode/cluster_eval.py`, `cd4c96bb.h5ad` (bone marrow), `ln.h5ad`, `clusters_bm.json`, `clusters_ln.json`. Real-cluster eval:

```bash
uv run --with scanpy --with leidenalg --with anndata \
  python /tmp/opencode/cluster_eval.py /tmp/opencode/cd4c96bb.h5ad UBERON:0002371 1.0
```

`scanpy`/`leidenalg`/`anndata` are deliberately **not** project dependencies; use `uv run --with`.

---

## 12. Ground rules from the project owner

- No deep learning.
- No predetermined/fitted weights; anything weighted must be learned from data.
- The tissue is always a user-supplied prior.
- Absent evidence is `None`, never `0.0`.
- SQLite for every component; Postgres is being retired.
- Backend/frontend and HF sync wait until prediction works end to end.
