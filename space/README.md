---
title: AnnotaCell
emoji: 🧬
colorFrom: indigo
colorTo: purple
sdk: docker
app_port: 7860
pinned: false
---

# AnnotaCell serving app

Streamlit front end for `prediction.CellTypePredictor`: paste a cluster's marker
genes and a tissue, get a ranked shortlist of leaf cell types, the calibrated
set (and its lowest common ancestor), lineage support, competing lineages, and
optional `/markers` verification. Genes are accepted as symbols, Ensembl ids,
or HGNC aliases and previous symbols (BCMA → TNFRSF17); ambiguous aliases are
refused rather than guessed.

The ranking model is `prediction/model.json` (linear over
`pc_rel, me_rel, pc_sq, me_sq, pc_me`). Panels are **not** built here anymore —
that moved to `dataIngestion.panels` and runs locally.

## Required artifact: the expression cache

The app reads a pinned SQLite cache (`cellxgene.sqlite`, ~5 GB) and never writes
to it. It is not in this repo; provide it one of these ways:

- `CELLXGENE_DB=/data/cellxgene.sqlite` — mount or copy the file.
- `CELLXGENE_DB_URL=https://...` — downloaded to `CELLXGENE_DB` on first use.

The deployed Space uses the slim artifact
`danishritonga/annotacell-cache:cellxgene-slim.sqlite` (2.53 GB): the 15
tissues that have `/markers` labels, same snapshot, predictions identical to
the full cache. `scripts/` does not publish it; it was produced by copying the
full cache, deleting the non-marker tissues and vacuuming.

Local run from the repo root:

```bash
uv sync
CELLXGENE_DB=cellxgene.sqlite uv run streamlit run space/app.py
```

## Deploying to the Space

`scripts/sync_space.py` uploads `space/` and also the local packages the app
imports (`prediction/`, `dataIngestion/`), so the Space repo is self-contained.

```bash
uv run python scripts/sync_space.py
```

Set the Space variables `CELLXGENE_DB` and (optionally) `CELLXGENE_DB_URL`, plus
`ANNOTACELL_MODEL` if the artifact is not at `prediction/model.json`.

## Panels and training

- panels: `python -m dataIngestion.panels build-all --resume` (run it with `uv run --group panels`)
- training: `python -m train.m2_baseline --panel both` then
  `python -m train.m3_ranker --panel both --features pc_rel,me_rel,pc_sq,me_sq,pc_me --artifact prediction/model.json`
- metrics: `train/.cache/`; exploratory grids: `train/results/`
