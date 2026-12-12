# AUDIT — correctness review of the generation-2 pipeline

Review date 2026-12-12, against `HEAD = 5acf9ff`. Scope: `prediction/`,
`dataIngestion/`, `train/`, `space/`, `scripts/`, `pyproject.toml`, and the
claims in [MODEL.md](MODEL.md), [PIPELINE.md](PIPELINE.md),
[SCHEMA.md](SCHEMA.md), [APP.md](APP.md), [PLAN.md](PLAN.md),
[HANDOVER.md](HANDOVER.md), and the READMEs. No code was changed; every finding
below was reproduced or read directly from the cited lines.

Related: [MODEL.md](MODEL.md), [PIPELINE.md](PIPELINE.md),
[SCHEMA.md](SCHEMA.md), [APP.md](APP.md).

## Findings

| id | severity | location | issue |
|---|---|---|---|
| A1 | high | `prediction/predict.py:118-126` | the presence gate can be mathematically unsatisfiable at serving |
| A2 | high | `prediction/features.py:270-310` | lineage `rival`/`margin` double-count the winner through the DAG; margins go negative |
| A3 | high | `prediction/predict.py:177-199` | `alternatives.lca_*` uses a different ancestry notion than `set_node_*` |
| A4 | medium | `prediction/features.py:222-231`, [MODEL.md](MODEL.md) §2/§8 | `me_rel` is not `me/gmax`; the "transductive gmax" limit is misattributed |
| A5 | medium | `client.py:401-416`, `verify.py:120-130`, `m2_baseline.py:193-197` | tissue/candidate/universe queries ignore `snapshot_id` |
| A6 | medium | `client.py:570-583` | one stale-snapshot row makes a gene set permanently un-cacheable |
| A7 | medium | `client.py:401-416,601` | `_tissue_leaves` is not invalidated after new expression rows |
| A8 | medium | `prediction/verify.py:95-101` | enrichment numerator and hypergeometric denominator disagree; `p = 0.0` is reachable |
| A9 | medium | `pyproject.toml:5` | `readme = "README.md"` but no root README exists |
| A10 | medium | [APP.md](APP.md) §2 | the app is not read-only; "connection opened once per process" is false |
| A11 | low | `train/m2_baseline.py:142` | evaluation `depth` is ancestor-closure size, not path depth |
| A12 | low | `dataIngestion/panels.py:288-320` | `labels.csv` purity/`n_total` are measured before cap and cell filtering |
| A13 | low | docs | HANDOVER / train README / space README / `predict.py` docstring are superseded |
| A14 | low | `space/requirements.txt` | `pandas` is imported directly but only installed transitively |
| A15 | low | `scripts/sync_space.py:106-130`, [APP.md](APP.md) §5 | staging ships dead files; the documented `install_hooks.sh` does not exist |

---

## A1 — the gate can be unsatisfiable

`prediction/predict.py` computes the gate denominator over the whole snapshot,
while `n_present` is counted within one tissue:

```python
present = [g for g in resolved
           if any(cell != "tissue_stats"
                  for cells in expression.get(g, {}).values() for cell in cells)]
min_present = minimum_present(len(present), 0.6)      # ceil(0.6 · |G|)
```

`minimum_present` (`prediction/features.py:75`) is `min(k, ceil(0.6k))`, but a
candidate can never exceed `|G ∩ tissue|`. When an input gene exists only in
another tissue, `|G ∩ tissue| < |present|` and the gate can exceed the maximum
attainable `n_present`.

Measured on `cellxgene-slim.sqlite`, bone marrow (`UBERON:0002371`):

| input | `min_present` | max attainable `n_present` | `n_eligible` |
|---|--:|--:|--:|
| 6 marrow marker genes | 4 | 6 | 53 |
| 6 + 1 gene with no marrow rows | 5 | 6 | 42 |
| 6 + 5 genes with no marrow rows | **7** | **6** | **0** (`gate_relaxed`) |

`MODEL.md` §1 defines the denominator as "genes of G present in **t**", so the
code does not implement the documented definition. Training never sees this
because panel genes are, by construction, expressed in their own tissue.

Fix: compute `present` from the query tissue's rows, or clamp `min_present` to
`max(feature.n_present for feature in features.values())`.

## A2 — lineage support and rival are not disjoint

`build_lineage` sums leaf scores under a term through the full ancestor closure:

```python
def support(term):
    return sum(v for cell, v in scores.items()
               if cell == term or term in ancestors_of(cell)) / total
```

`rival` is `support(sibling)` for every child of `path[-2]`. Under a DAG a
sibling can be an ancestor of the winner, so the rival subtree contains the
winner's own leaves. The margin is then not a decision margin and can be
negative for the winning branch.

Reproduced on the documented sample (bone marrow,
`MZB1,JCHAIN,IGHG1,IGHG2,DERL3,TNFRSF17`):

```
d3 professional antigen presenting cell  support=0.626 rival=0.947 margin=-0.321
d1 motile cell                           support=0.949 rival=0.994 margin=-0.045
```

`APP.md` §3 and `MODEL.md` §5 present `support − rival` as "how decisively this
branch beats its alternatives". A uniform single-leaf input shows
`rival >= support` at some level for **505 of 874** vocabulary terms (383 terms
have more than one direct parent).

Fix: compare disjoint sets (`support(sibling) − overlap(sibling, winner)`), or
compute per-level shares over mutually exclusive siblings only.

## A3 — two incompatible ancestry definitions

`_lowest_common_ancestor` uses full ancestor sets, but `alternatives` walks only
`lineage_path(winner)`, which follows `parents[0]` at each step. The lineage
chain uses the same arbitrary path, so all three outputs can disagree.

Verified for `CL:0000980` plasmablast:

- parents: `CL:0000785` mature B cell and `CL:0000946` antibody secreting cell;
  `lineage_path` picks mature B cell.
- `set_node_name` = **antibody secreting cell** (the set is
  {plasmablast, plasma cell}).
- `alternatives[0]` (plasma cell, whose only parent is antibody secreting cell)
  reports `lca_name = leukocyte`, `lca_depth = 2`.
- the rendered lineage is `cell → motile cell → leukocyte → professional
  antigen presenting cell → mature B cell → plasmablast`, never passing through
  antibody secreting cell.

The page therefore says both "collapses to antibody secreting cell" and
"plasma cell diverges at leukocyte". Fix: derive the alternative LCA from the
two terms' ancestor closures, as `_lowest_common_ancestor` already does, and
derive `lca_depth` from that closure (or enumerate all parents for the chain).

## A4 — `me_rel` is not `me / gmax`

`score_rows` normalizes `me` by the per-gene maximum **among the tissue's
candidates** (`_relative_stats(gene_me)`), not by `gmax`. `gmax` only feeds
`me_norm`, which is not one of the five shipped features.

Evidence: `MAX(me)` differs for **3,240 of 6,331 genes (51.2 %)** between the
full and slim caches (median ratio 0.91, mean |Δ| 10.8 % of the full max), yet
predictions are bit-identical across 18 tissue × gene-set combinations. With
`me_rel` carrying weight 22.87, a gmax-based normalization would move scores.

Consequences for the docs:

- `MODEL.md` §2's `me_rel` row (`me / gmax[gene]`, "peak anywhere in the
  snapshot") is wrong; `pc_rel` is correctly documented.
- §8's "`gmax` is transductive … evaluation rows influenced their own
  normalization" describes a feature the shipped model does not use. The
  shipped ranker has no transductive normalization.
- The slim-cache parity claim is true, but because features are tissue-relative,
  not because of the stated gmax behaviour.

Fix the docs. Changing the code would retrain the model.

## A5–A7 — snapshot handling is not uniform (latent)

Both caches currently hold exactly one snapshot (`1762972271`), so these are
latent, but they violate the "every read is filtered by it" invariant in
`HANDOVER.md` §5 and `SCHEMA.md` §2.

- **A5.** `tissue_leaves` (`client.py:405`), `MarkerVerifier._universe`
  (`verify.py:127`), and `m2_baseline.build_table` (`m2_baseline.py:193`) select
  `WHERE tissue_id = ?` with no `snapshot_id` predicate. `cached_genes`
  (`client.py:278`) does filter. Add `AND snapshot_id = ?` to all three.
- **A6.** `_cached_expression` (`client.py:580`) requires every row of the
  requested genes to match `current`. `expression` is keyed
  `(gene, tissue, cell)` **without** snapshot, so after a snapshot change, rows
  for combinations absent from the new response keep the old id forever; those
  genes then fail the check on every call and refetch over the network each
  request. Delete the old snapshot's rows for the batch on refresh, or include
  the snapshot in the key.
- **A7.** `_tissue_leaves` is cleared only when new *cell names* are observed
  (`client.py:601`), not after `INSERT` of new rows. With
  `allow_network=True`, a later fetch that adds candidates to an already-cached
  tissue leaves the candidate list stale.

## A8 — verification null is inconsistent

```python
draws = sum(1 for g in result.input_genes if g in universe)   # restricted
expected = draws * len(markers) / len(universe)
enrichment = matched / expected                               # unrestricted
p_value = hyper_tail(len(universe), len(markers), draws, matched)
```

`matched` counts every input gene in the marker list, including marker genes
with no expression row in that tissue (marker and expression tables are
populated by different filters; `HANDOVER.md` already notes 22 marker genes not
cached). Those inflate `enrichment`; when `matched > draws` or
`matched > len(markers)`, `hyper_tail` returns `0.0` because only the
`observed > draws` guard exists (`verify.py:20`).

Fix: restrict `matched` to genes in `universe` (or derive both from the same
set), and guard `observed > successes` as well.

## A9 — packaging references a missing file

`pyproject.toml:5` declares `readme = "README.md"`; there is no `README.md` at
the repo root (only `docs/`, `train/`, `space/`, `backend/`). `uv sync` works,
but `uv build` / any sdist build fails. Also `prediction/__init__.py` imports
`AlternativeLineage` and `Confidence` without exporting them in `__all__`.

## A10 — the serving app is not read-only

[APP.md](APP.md) §2 says the app is "read-only against the cache" and that the
connection is "opened once per process". Both are false:

- `CellxGeneClient.__init__ → _init_db` runs `executescript(SCHEMA)` and
  `_migrate`, which can `DROP TABLE` (`client.py:150-166`) — DDL on every start.
- Verification calls `get_markers`, which inserts marker rows
  (`client.py:459-490`) and, on a miss, performs a live `/markers` request.
- Every query opens a fresh `sqlite3` connection (`closing(self._connect())`);
  only the client object is `@st.cache_resource`.

Consequences: a read-only mount fails at boot, and concurrent verifications
across Streamlit sessions can hit `database is locked`. Either update the doc or
open the DB read-only for serving and disable live marker fetch.

## A11–A15 — lower severity

- **A11.** `depth` has two meanings in one contract. `m2_baseline.py:142` uses
  `len(get_term_ancestors(truth)) + 1` (ancestor-closure size, so a multi-parent
  label counts deeper than its path depth); `LineagePrediction.depth` is the
  index in the `parents[0]` chain. `MODEL.md` §6's bands are closure size, not
  ontology path depth.
- **A12.** `majority_labels` runs on `src.obs` before `cap_per_group` and before
  `sc.pp.filter_cells(min_genes=200)`, so `labels.csv` `n_total`/`purity`
  describe cells the panel no longer contains. `SCHEMA.md` §3 defines them as
  the cluster's cells; purity also drives the stratified evaluation bands.
- **A13.** Stale docs:
  - `HANDOVER.md` describes a 3-feature GaussianNB, `prediction/train.py`
    (does not exist), and 735 groups / 514 trained. The artifact is a 5-feature
    linear ranker over 1,182 rows / 921 scored.
  - `train/README.md` lists a non-existent `train/build_panels.py`; its M3
    example writes the shipped artifact with `--features pc_wilson` (wrong), and
    "the shipped artifact is the a-priori two-feature arm" contradicts its own
    later section.
  - `space/README.md` says "needs `--group panels`"; the flag is
    `uv run --group panels`, and the builder takes `--panel`.
  - `prediction/predict.py:1-8` still describes features as `pc_rel, pc_rank`.
  - `SCHEMA.md` §2's "`pc=0` is a real zero" is unobservable: neither cache has
    a `pc = 0` row or a `NULL me/n/pc`.
  - `SCHEMA.md` §5 lists `weights[1] = 22.874`; the artifact holds `22.8726`
    (rounded to 22.873 in `MODEL.md`).
- **A14.** `space/app.py` imports `pandas`; `space/requirements.txt` does not
  list it (satisfied only transitively by Streamlit).
- **A15.** `sync_space.stage` ignores only `__pycache__`, `*.pyc`, `*.ipynb`,
  `.cache`, and `cellxgene.sqlite`, so it uploads the unused 4.3 MB
  `dataIngestion/ontology_index.json`, `dataIngestion/dataIngestion.py`, and
  `panels.py` (which imports scanpy). [APP.md](APP.md) §5 references
  `scripts/install_hooks.sh`, which does not exist; only
  `scripts/hooks/post-commit` exists, installed untracked into `.git/hooks`.
  That hook fires on `space/` changes only, although `prediction/model.json`
  and `dataIngestion/` are deployed, so a retrain does not sync the Space.

---

## What checked out

- The shipped model reproduces exactly: `anc@1 0.5494`, `exact@1 0.6004`,
  921 scored rows, 76,530 pairs, 2,263 positives. Dataset folds give
  `0.5516 / 0.6026`, matching the documented 0.552 / 0.603. The artifact's
  stratified table matches `MODEL.md` cell for cell. Nested selection matches
  `train/results/nested_quadratic_search.json` (0.523 vs 0.549, p = 0.0739).
- Calibration is honest on the served scorer: `q = 2.573` from out-of-fold fold
  margins gives 90.1 % coverage; re-scoring with the shipped weights gives
  **90.45 %**. Caveat: fold weights are normalized by each fold's training
  scale (norm 21.6–45.2 vs shipped 28.2; ratios 0.77–1.61), so `q` pools
  slightly different score scales, and per-tissue empirical coverage ranges
  83.3–100 %. Worth stating, not a failure.
- Alias index matches `SCHEMA.md` §4 (56,016 aliases, 54,392 single-candidate,
  1.69 MB); `BCMA → ENSG00000048462`; ambiguous aliases are refused.
- Cache invariants hold: no orphan FK rows, `pc ∈ (0,1]`, one snapshot, slim
  cache 15 tissues / 12,697,518 rows, full 64 / 26,913,571.
- `n/pc` recovers the cell count to an integer (mean deviation 0.1 %), so
  `pc_wilson`'s denominator is sound.
- The bone marrow sample reproduces `MODEL.md` / `APP.md` exactly: 71 scored
  candidates, 53 eligible, set of 2, LCA antibody secreting cell, top
  plasmablast.

## Reproducing the measurements

```bash
# gmax divergence between caches (A4)
uv run python - <<'EOF'
import sqlite3
f=sqlite3.connect("file:cellxgene.sqlite?mode=ro",uri=True)
s=sqlite3.connect("file:cellxgene-slim.sqlite?mode=ro",uri=True)
gf=dict(f.execute("select gene_id,max(me) from expression group by gene_id"))
gs=dict(s.execute("select gene_id,max(me) from expression group by gene_id"))
print(sum(abs(gf[g]-gs[g])>1e-12 for g in gf), "of", len(gf))
EOF

# impossible gate (A1): 6 marrow markers + 5 genes with no marrow rows
uv run python - <<'EOF'
import sqlite3
from dataIngestion.client import CellxGeneClient
from prediction import CellTypePredictor
BM="UBERON:0002371"
con=sqlite3.connect("file:cellxgene-slim.sqlite?mode=ro",uri=True)
extra=[r[0] for r in con.execute(
    "select distinct gene_id from expression where gene_id not in "
    "(select gene_id from expression where tissue_id=?) limit 5",(BM,))]
c=CellxGeneClient("cellxgene-slim.sqlite"); p=CellTypePredictor(c)
base=["MZB1","JCHAIN","IGHG1","IGHG2","DERL3","TNFRSF17"]
resolved=[c.resolve_gene(g)[0] for g in base]
attainable=sum(1 for g in resolved+extra if con.execute(
    "select 1 from expression where tissue_id=? and gene_id=? limit 1",(BM,g)).fetchone())
r=p.predict(base+extra,BM)
print("min_present=%d max_attainable=%d n_eligible=%d relaxed=%s" % (
    r.min_present, attainable, r.n_eligible, r.gate_relaxed))
EOF

# lineage margins (A2, A3)
uv run python - <<'EOF'
from dataIngestion.client import CellxGeneClient
from prediction import CellTypePredictor
c=CellxGeneClient("cellxgene-slim.sqlite"); p=CellTypePredictor(c)
r=p.predict(["MZB1","JCHAIN","IGHG1","IGHG2","DERL3","TNFRSF17"],"UBERON:0002371")
for n in r.lineage:
    print(n.depth, n.cell_name, round(n.support,3), round(n.rival,3), round(n.margin,3))
print("set:", r.set_node_name, "alt LCA:", r.alternatives[0].lca_name)
EOF

# conformal coverage with the served weights
uv run python - <<'EOF'
import json, numpy as np, pandas as pd
from train.m2_baseline import pair_tables, leave_one_fold_out
feats=["pc_rel","me_rel","pc_sq","me_sq","pc_me"]
W=np.array(json.load(open("prediction/model.json"))["weights"])
q=json.load(open("prediction/model.json"))["calibration"]["global_q"]
table=pair_tables(["expression","intensity"])
scored,_=leave_one_fold_out(table,"collection")
gaps=[]
for rid,g in scored.groupby("row"):
    e=g[g.eligible]
    if len(e)<2 or not e.y.any(): continue
    s=e[feats].to_numpy(float)@W
    gaps.append(s.max()-s[e.y.to_numpy()==1].max())
print(q, float((np.array(gaps)<=q).mean()))
EOF
```

---

## Resolution (2026-12-12)

All actionable findings were fixed. Three audit sub-claims did not reproduce and
are corrected below.

| id | status | change |
|---|---|---|
| A1 | fixed | gate denominator counts genes present in the query tissue; 6 marrow markers + 5 foreign genes: `min_present` 7→4, eligible 0→53 |
| A2 | fixed | `rival` is measured over sibling leaves the term does not own; sample margins all non-negative (d1 −0.045→+0.904) |
| A3 | fixed | alternative LCA uses the same ancestor-closure rule as the calibrated set; plasmablast/plasma cell report antibody secreting cell |
| A4 | fixed (docs) | MODEL.md: `me_rel` is tissue-relative; `gmax` feeds only `me_norm`; the transductive caveat is restated for the relative maxima |
| A5 | fixed | snapshot predicate on `tissue_leaves`, the verification universe and the training table queries |
| A6 | fixed | rows for the fetched genes at other snapshots are deleted on refresh; verified with a synthetic snapshot bump (second call served from cache, one fetch) |
| A7 | not reproducible | `_observe_cell_types` clears `_tissue_leaves` after every labelled fetch; `predict` fetches before reading candidates. Only a response without `term_id_labels` skips the clear |
| A8 | fixed | matched/draws/successes now use one universe; `hyper_tail` guards `observed > min(draws, successes)`. `p=0` was **not** reachable: the guard returned 1.0 and `matched ≤ len(markers)` always holds |
| A9 | fixed | root `README.md` added; `AlternativeLineage`/`Confidence` exported; explicit setuptools packages and package data, so `uv build` succeeds and ships `model.json`, the alias index and the blacklist |
| A10 | fixed | `read_only=True` client: `mode=ro`, no DDL/migrations, cache-only markers, no expression fetch; the app uses it. APP.md corrected (per-query connections) |
| A11 | fixed | evaluation stratum renamed `closure_depth` (ancestor-closure size); lineage `depth` stays a chain index; docs distinguish them |
| A12 | fixed | labels measured after cap and cell/group filters; 450 cells with cap 100 → `n_total` 100, mixed purity 0.71 |
| A13 | fixed | train/README, space/README, `predict.py` docstring, SCHEMA (pc=0 rows, weight value), HANDOVER marked historical |
| A14 | fixed | `pandas` added to `space/requirements.txt` |
| A15 | fixed | staging excludes `panels.py`, `ontology_index.json`, `dataIngestion.py`; the hook triggers on `space/`, `prediction/` and `dataIngestion/`. The installer **does** exist (`scripts/install_hooks.sh`, 442 B) |

### Re-verification

- `m2 --panel both`: 1,182 rows, 206 unreachable, 924 scored, 76,530 pairs;
  NB 0.519 ancestor@1 / 0.554 exact@1; strata keys `kind`, `purity`,
  `closure_depth` (re-run 2026-12-12 after the gate alignment).
- `m3 --panel both`: weights `[5.0704, 22.9554, -5.8180, -12.7813, 6.8814]`,
  pooled 0.549 / 0.597 on 924 rows, conformal q 2.574 / coverage 0.902,
  13 per-tissue q.
- Read-only client: prediction works, `INSERT` raises "attempt to write a
  readonly database", cached markers return 50, an uncached marker list returns
  `[]`, an uncached gene raises instead of fetching.
- App (local, read-only): BCMA → TNFRSF17, antibody secreting cell / plasmablast,
  verification table renders.
- Panels: 450 cells, cap 100 → `n_total` 100 with mixed-cluster purity 0.71.
- Dataset folds give 0.5498 / 0.5991, so the protocol switch is a one-row
  effect on the current table.

---

## Second round (independent subagent review, 2026-12-12)

Four reviewers audited disjoint slices after the first round: core math,
data layer, serving/docs, runtime edges. All confirmed defects were fixed in the
same working tree; this section records them.

| id | severity | finding | fix |
|---|---|---|---|
| C1 | P2 | the tissue-scoped gate still counted genes present only on internal/rollup terms, so no candidate could reach it (blood: `min_present=3`, eligible 0) | denominator now counts genes a **candidate** can express, and `min_present` is clamped to the best attainable; blood sample now eligible 94 / set 85 |
| C2 | P2 | training gate used genes known **anywhere**, serving used genes in the tissue; 73 of 577 rows had different gates, so calibration/evaluation pools differed from serving | `build_table` now derives the gate from the same candidate-present set and clamps identically; tables rebuilt, artifact regenerated (924 scored rows) |
| C3 | P2 | `_lowest_common_ancestor` broke equal-depth ties by set iteration order, so `lca_name` changed with `PYTHONHASHSEED` | deterministic tie-break `(depth, term)`; identical output under seeds 1–3 |
| D1 | P2 | `/markers` responses at a newer snapshot overwrote valid cached rows, which `_cached_markers` then rejected forever (and read-only serving silently lost marker evidence) | same guard as `/query`: no cache write when the snapshot is absent or differs; verified with an S1/S2 fixture (0 rows cached, warning each call) |
| D2 | P2 | multi-tissue root manifests recorded `group_col: null` although the tissues used `leiden`/`clusters.high.res` | root manifest now records the resolved column (and warns when tissues disagree); published root manifests corrected |
| D3 | P3 | `get_ontology` on a read-only client still issued HTTP requests and died with an opaque SQL error | early `RuntimeError` |
| S1 | P2 | API sync only added files; the Space kept `panels.py`, `ontology_index.json`, `dataIngestion.py` and a retired blacklist | `upload_folder(delete_patterns=["*"])`, mirroring the SSH path |
| S2 | P2 | the `space/` half of the payload ignored `*.sqlite`, so a URL-downloaded cache could be uploaded | the space copy now ignores `*.sqlite`, `*.part`, `*.ipynb`, pycache |
| S3 | P2 | `ANNOTACELL_WORK` was documented but ignored | `WORK = Path(os.getenv(...))` |
| S4–S11 | P3 | stale claims: env-var consumers, sidebar contents, per-gene evidence table, PLAN's shipped-model/sync/ingestion/bug-list text, space README training commands | docs corrected; the app now renders the evidence expander |
| S12 | P3 | payload shipped the unused `marker_gene_blacklist.json` | excluded |
| S13 | P3 | `parse_genes` docstring promised whitespace splitting the code did not do | split on `[,;\s]+` |
| R1 | P3 | `m3 --panel both` raised `FileNotFoundError` when one pair table was missing | `SystemExit` with the rebuild command |
| R2 | P3 | `--table` was silently ignored with `--panel both` | parser error |
| R3 | latent | the dead second multi-tissue branch called `_run_multi` without `panel` | argument passed |

Documentation numbers were regenerated from the new artifact: weights
`[5.0704, 22.9554, -5.8180, -12.7813, 6.8814]`, 924 scored rows, ancestor@1
0.549, exact@1 0.597, q 2.574 / coverage 0.902. The nested rerun on the new
table: selected 0.525 vs quadratic 0.549 ancestor@1 (71 up / 93 down,
p = 0.101), exact@1 0.603 vs 0.597 (p = 0.813), 10 distinct arms in 11 folds.
