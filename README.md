# AnnotaCell

Rank cell types for a scRNA-seq cluster from its differential-expression gene
list and the tissue it came from. A five-feature linear ranker over
tissue-relative expression, with a calibrated shortlist and optional
CELLxGENE `/markers` verification.

## Quick start

```bash
uv sync
# the expression cache (cellxgene.sqlite, ~5 GB) is not in the repo
CELLXGENE_DB=cellxgene.sqlite uv run streamlit run space/app.py
```

Or from Python:

```python
from dataIngestion.client import CellxGeneClient
from prediction import CellTypePredictor

predictor = CellTypePredictor(CellxGeneClient("cellxgene.sqlite"))
result = predictor.predict(["MZB1", "JCHAIN", "IGHG1", "DERL3"], "bone marrow")
print(result.predictions[0].cell_name, result.set_node_name)
```

## Layout

| path | role |
|---|---|
| `prediction/` | features, scorer, calibration, verification, `model.json` |
| `dataIngestion/` | CELLxGENE client, SQLite cache, panel builder, alias index |
| `train/` | panel → feature table → evaluation → artifact |
| `space/` | Streamlit serving app and its Docker image |
| `scripts/` | cache filler, alias builder, Space sync, git hook |
| `docs/` | [MODEL](docs/MODEL.md), [SCHEMA](docs/SCHEMA.md), [PIPELINE](docs/PIPELINE.md), [APP](docs/APP.md), [PLAN](docs/PLAN.md), [AUDIT](docs/AUDIT.md) |

## Deployment

Public Space: <https://danishritonga-annotacell.hf.space>. It reads a 2.53 GB
slim cache from `danishritonga/annotacell-cache` on container start. Sync code
with `scripts/sync_space.py`; the post-commit hook does it when `space/`,
`prediction/` or `dataIngestion/` changes.

## Data

Expression summaries and marker lists come from the CELLxGENE Discover WMG API
(pinned snapshot); panels are built from public CELLxGENE datasets. See
[SCHEMA.md](docs/SCHEMA.md) for formats and units.
