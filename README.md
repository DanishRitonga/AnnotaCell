# AnnotaCell

AnnotaCell ranks cell types for one scRNA-seq cluster. The input is one gene
list and one tissue. The gene list comes from a differential-expression test.
The output is a cell-type shortlist with scores and a calibrated set. The app
can also compare the input genes with the CELLxGENE `/markers` list.

## Start the app

1. Install the dependencies.

   ```bash
   uv sync
   ```

2. Get the expression cache. The repository does not include the cache. The
   cache is one SQLite file of approximately 5.3 GB.

3. Start the app.

   ```bash
   CELLXGENE_DB=cellxgene.sqlite uv run streamlit run backend/app.py
   ```

## Use the model from Python

```python
from dataIngestion.client import CellxGeneClient
from prediction import CellTypePredictor

predictor = CellTypePredictor(CellxGeneClient("cellxgene.sqlite"))
result = predictor.predict(["MZB1", "JCHAIN", "IGHG1", "DERL3"], "bone marrow")
print(result.predictions[0].cell_name, result.set_node_name)
```

The `predict` method takes the gene list first and the tissue second.

## Repository contents

| path | contents |
|---|---|
| `prediction/` | features, scorer, calibration, verification, `model.json` |
| `dataIngestion/` | CELLxGENE client, SQLite cache, panel builder, alias index |
| `train/` | panel to feature table, evaluation, artifact |
| `backend/` | serving app (`app.py`), cache prefetcher, Dockerfile, requirements, Space card |
| `legacy/` | generation-1 code, read-only reference |
| `scripts/` | cache filler, alias builder, Space sync, git hook |
| `docs/` | [MODEL](docs/MODEL.md), [SCHEMA](docs/SCHEMA.md), [PIPELINE](docs/PIPELINE.md), [APP](docs/APP.md), [INTERFACE](docs/INTERFACE.md), [PLAN](docs/PLAN.md), [AUDIT](docs/AUDIT.md) |

## Deployment

The public Space is <https://danishritonga-annotacell.hf.space>. At container
start, the app reads a slim cache of 2.53 GB from
`danishritonga/annotacell-cache`. To send new code to the Space, run
`scripts/sync_space.py`. A post-commit hook does this automatically when a
commit changes `backend/`, `prediction/` or `dataIngestion/`.

## Data sources

The expression summaries and the marker lists come from the CELLxGENE Discover
WMG API. The data uses one pinned snapshot. The panels come from public
CELLxGENE datasets. Read [SCHEMA.md](docs/SCHEMA.md) for the formats and the
units.
