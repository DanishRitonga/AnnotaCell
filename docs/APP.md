# APP — the serving app

The app is a Streamlit application. It receives the gene list of one cluster
and one tissue. It returns a ranked shortlist of cell types and a calibrated
set. The public deployment is
<https://danishritonga-annotacell.hf.space>.

Related: [MODEL.md](MODEL.md) gives the scoring. [SCHEMA.md](SCHEMA.md) gives
the result format. [PIPELINE.md](PIPELINE.md) gives the artifact build.

## 1. Files

| file | function |
|---|---|
| `backend/app.py` | the user interface and the predictor connections |
| `backend/fetch_cache.py` | the cache downloader. The entrypoint and the app use it |
| `backend/Dockerfile` | the image, port 7860, the health check and the prefetch command |
| `backend/requirements.txt` | streamlit, requests, pydantic, numpy, pandas, ontology guide |
| `backend/README.md` | the Space card. The YAML front matter **is** the Space configuration |
| `prediction/`, `dataIngestion/` | synced to the Space root. The app adds the repository path to `sys.path` for a local run |

The serving is strictly read-only. `get_client` makes the client with
`read_only=True`. This client opens SQLite in `mode=ro`, skips the schema
creation and the migrations, and does not fetch or write marker lists. If the
cache has no marker list, the app treats the list as absent. The app never
fetches expression. Thus the features at serving are the features of the
training. The client object and the artifact stay in memory for the process.
Each query opens a short connection.

## 2. Request flow

```mermaid
sequenceDiagram
    participant U as Browser
    participant S as Streamlit
    participant C as fetch_cache.py
    participant D as SQLite cache
    participant P as CellTypePredictor
    U->>S: open page
    S->>C: ensure_db (if file absent)
    C-->>D: 2.53 GB stream to .part, rename after size check
    S->>D: tissue list, client (cache_resource)
    U->>S: tissue + genes, Predict
    S->>P: predict(genes, tissue)
    P->>D: expression for the input genes
    P-->>S: PredictionResult + calibrated set + lineage
    S-->>U: tables, badges, verification (optional)
```

- `get_client` and `get_predictor` use `@st.cache_resource`. Thus the app makes
  the client object and the artifact one time for each process. The
  connections are short and occur for each query. SQLite is fast with this
  pattern.
- `ensure_db` has no side effect when the file exists. The app uses the file
  as it is.
- The entrypoint runs `python fetch_cache.py` **before** `streamlit`. Thus the
  download occurs while the container starts (`APP_STARTING`). The first page
  view has no delay.

## 3. Page contents

1. **Inputs** (sidebar): the `top_n` slider and the optional `/markers` toggle.
   The captions show the cache path and the model file name. The candidate,
   eligible and set counts are in the main area.
2. **Tissue and genes**: the tissue is a select box. The cache vocabulary fills
   the list. The gene field accepts symbols, Ensembl ids and HGNC aliases or
   previous symbols (`BCMA → TNFRSF17`). The page shows the text "Read as
   synonyms" for a substitution.
3. **Counts**: candidates, eligible, set size and target coverage.
4. **Ranked table**: rank, cell type, ontology id, score, `pc_rel`, `me_rel`,
   gene count and eligible flag.
5. **Calibrated set**: the text shows the set size at 90% and the lowest common
   ancestor. It also shows the top single type.
6. **Expanders**: lineage support (root first, with rival and margin),
   competing lineages (LCA depth against the winner), confidence and
   provenance (snapshot, input counts, gate).
7. **Marker verification** (optional): coverage, enrichment, p-value and the
   evidence table for each gene. Coverage is the fraction of the input genes
   that the cache can evaluate. Verification adds data. It does not change the
   order. The marker lists come only from the cache.

## 4. Configuration

| variable | default | function |
|---|---|---|
| `CELLXGENE_DB` | `/data/cellxgene.sqlite` (image) or `cellxgene.sqlite` (repository) | cache path |
| `CELLXGENE_DB_URL` | not set | download the cache when the file is absent |
| `ANNOTACELL_MODEL` | `prediction/model.json` beside the app | artifact path |

The image sets `CELLXGENE_DB=/data/cellxgene.sqlite`. It limits the thread
count (`OMP/OPENBLAS/MKL=2`, for the 2 vCPU Space) and sets the Streamlit
headless mode. The image includes `curl` for the container health check.

## 5. Deployment

```bash
uv run --with "huggingface_hub>=0.27" python scripts/sync_space.py --reason "..."
```

- `scripts/sync_space.py` makes a staging directory. The deployment files
  (`Dockerfile`, `requirements.txt`, `README.md`, `.dockerignore`) go to the
  Space root. The code goes to `backend/` at the Space root, so the import path
  is the same locally and on the Space. `prediction/` and `dataIngestion/` also
  go to the Space root. The Space repository is flat. The script excludes
  `*.sqlite`, `*.part`, `__pycache__`, notebooks, `panels.py` (it needs the
  AnnData stack and the app never imports it) and the retired
  `ontology_index.json`.
- Transport: the API when a token is available (`HF_TOKEN` or the token from
  `hf auth login`), SSH when no token is available. HF changed the `hf.co` host
  keys on 2026-12-09. An old `known_hosts` entry stops the SSH path. For this
  reason, use the API transport.
- `scripts/install_hooks.sh` installs a post-commit hook. The hook syncs when a
  commit changes `backend/`, `prediction/` or `dataIngestion/`. These three paths
  are part of the deployed payload. Thus a retrain alone must also go to the
  Space. Each transport deletes the files that are not in the payload
  (`delete_patterns` or `rsync --delete`).
- The Space card is the YAML front matter of `backend/README.md` (`sdk: docker`,
  `app_port: 7860`). If you replace the README and do not keep the front
  matter, the Space goes to `CONFIG_ERROR`. Keep the front matter.

### Cache supply

A free Space has **no persistent storage**. The system deletes `/data` at each
restart (deploy, manual restart, wake after sleep). Thus the app downloads the
slim cache of 2.53 GB from this URL:

```
CELLXGENE_DB_URL=https://huggingface.co/datasets/danishritonga/annotacell-cache/resolve/main/cellxgene-slim.sqlite
```

The measured rate in the cluster is approximately 140 MB/s. The time is 15 to
20 seconds. The download occurs one time for each container. The download
writes to `<path>.part`. The app renames the file only after the content length
matches. Thus an interrupted download cannot leave a usable truncated
database. With persistent storage, the prefetch has no effect after the first
start.

## 6. Local run

```bash
uv sync
CELLXGENE_DB=cellxgene.sqlite uv run streamlit run backend/app.py
```

To reproduce the Space exactly:

```bash
CELLXGENE_DB=$PWD/cellxgene.sqlite uv run streamlit run backend/app.py \
  --server.port 8599 --server.address 127.0.0.1 --server.headless true
```

The app finds `prediction/` in both layouts: beside `app.py` (Space) or one
level above (repository).

## 7. Checks

- Local: bone marrow with `MZB1, JCHAIN, IGHG1, IGHG2, DERL3, TNFRSF17` gives
  71 candidates, 53 eligible and a set of 2. The LCA is antibody secreting
  cell. The top type is plasmablast.
- Alias input `BCMA` gives "Read as synonyms: BCMA → TNFRSF17" and the same
  ranking.
- The `/markers` path shows the verification table (10 rows on this sample).
- Deployed Space: after each rebuild, the prefetch writes `cache ready` to the
  log. The first page view has no download bar. The same prediction occurs.
- The slim cache and the full cache give the same results on five tissues:
  cell ids, scores and gene counts are identical.

## 8. Limits and troubleshooting

| symptom | cause | correction |
|---|---|---|
| `Expression cache not found` | no file and no URL | set `CELLXGENE_DB` or `CELLXGENE_DB_URL` |
| Space `CONFIG_ERROR` | the README front matter is absent | keep the YAML card in `backend/README.md` |
| sync fails at `git clone` | the HF host keys changed and `known_hosts` is old | use `--transport api` |
| first view is slow (about 20 s) | the container restarted and the prefetch runs | this is correct for a free Space |
| tissue list is empty | the cache is absent or empty | check the download and `PRAGMA integrity_check` |

Operational limits: 15 tissues (slim cache) and public access without
authentication. The app uses one container (2 vCPU, 16 GB). It does not store
the results. It does not check the input on the server beyond the values that
the predictor reports (`missing_genes`, `uncached_genes`).
