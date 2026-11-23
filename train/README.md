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

## Panel filtering (training input)

The Space builder ranks by Wilcoxon score; at large n that puts ribosomal and
mitochondrial genes above real markers. `/markers` avoids this with:

- a blacklist of Ensembl genes annotated with GO:0005840 (ribosome) and
  GO:0005739 (mitochondrion): `marker_gene_blacklist.txt` (3,956 IDs, copied
  from `chanzuckerberg/single-cell-data-portal`; the human subset is `ENSG…`);
- effect-size ranking (Cohen's d, bootstrapped lower percentile) instead of
  significance: `marker_score > 0.5`, `nnz >= 25`, top 100 per group;
- `specificity` = fraction of other non-colinear cell types with a lower effect.

For the current panels: drop genes in the blacklist and rank by `logfc` (the
column is present), not `score`; take the top K. Future Space builds should
apply the same filter before writing panels.
