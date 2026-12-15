---
title: AnnotaCell
emoji: 🧬
colorFrom: indigo
colorTo: purple
sdk: docker
app_port: 7860
pinned: false
---

# AnnotaCell backend

This directory is the backend of AnnotaCell. It contains the serving app for
`prediction.CellTypePredictor`, the cache prefetcher and the deployment files.
The app receives the marker genes of one cluster and one tissue. It shows a
ranked shortlist of leaf cell types, the calibrated set and its lowest common
ancestor, the lineage support, the competing lineages and the optional
`/markers` verification. The gene field accepts symbols, Ensembl ids and HGNC
aliases or previous symbols (`BCMA → TNFRSF17`). The app refuses an ambiguous
alias. It does not guess.

The serving app in this directory is Streamlit now. The SvelteKit frontend
will live in `frontend/`.

The ranking model is `prediction/model.json`. It is a linear model over
`pc_rel, me_rel, pc_sq, me_sq, pc_me`. The app does **not** build panels now.
That function moved to `dataIngestion.panels` and runs locally.

## Required artifact: the expression cache

The app reads a pinned SQLite cache (`cellxgene.sqlite`, approximately 5 GB).
The app never writes to this file. The repository does not contain the file.
Use one of these methods:

- `CELLXGENE_DB=/data/cellxgene.sqlite`: mount or copy the file.
- `CELLXGENE_DB_URL=https://...`: the app downloads the file to `CELLXGENE_DB`
  at the first use.

The deployed Space uses the slim artifact
`danishritonga/annotacell-cache:cellxgene-slim.sqlite` (2.53 GB). It contains
the 15 tissues with `/markers` labels and the same snapshot. The predictions
are identical to the full cache. `scripts/` does not publish this file. It was
made by a copy of the full cache, a delete of the tissues without markers and a
vacuum.

To start the app from the repository root:

```bash
uv sync
CELLXGENE_DB=cellxgene.sqlite uv run streamlit run backend/app.py
```

## Send the app to the Space

`scripts/sync_space.py` uploads the deployment files and the code in this
directory, plus the local packages that the app imports (`prediction/`,
`dataIngestion/`). Thus the Space repository is self-contained.

```bash
uv run python scripts/sync_space.py
```

Set the Space variables `CELLXGENE_DB` and, if necessary, `CELLXGENE_DB_URL`.
Set `ANNOTACELL_MODEL` if the artifact is not at `prediction/model.json`.

## Panels and training

- Panels: `python -m dataIngestion.panels build-all --resume` (run it with
  `uv run --group panels`).
- Training: `python -m train.m2_baseline --panel both`. Then run
  `python -m train.m3_ranker --panel both --features pc_rel,me_rel,pc_sq,me_sq,pc_me --artifact prediction/model.json`.
- Metrics: `train/.cache/`. The exploration grids are in `train/results/`.
