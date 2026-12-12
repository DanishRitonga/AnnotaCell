# APP — the serving web app

A Streamlit app that turns a cluster's marker list and a tissue into a ranked,
calibrated cell-type shortlist. Public deployment:
<https://danishritonga-annotacell.hf.space>.

Related: [MODEL.md](MODEL.md) for what the scoring means, [SCHEMA.md](SCHEMA.md)
for the result contract, [PIPELINE.md](PIPELINE.md) for how the artifacts are
produced.

## 1. Layout

| file | role |
|---|---|
| `space/app.py` | the whole UI and the predictor wiring |
| `space/fetch_cache.py` | cache downloader, used by the entrypoint and by the app |
| `space/Dockerfile` | image, port 7860, health check, prefetch command |
| `space/requirements.txt` | streamlit, requests, pydantic, numpy, pandas, ontology guide |
| `space/README.md` | Space card (YAML front matter **is** the Space config) |
| `prediction/`, `dataIngestion/` | synced beside `app.py`; the repo path is added to `sys.path` for local runs |

Serving is genuinely read-only: `get_client` constructs the client with
`read_only=True`, which opens SQLite in `mode=ro`, skips schema creation and
migrations, and neither fetches nor writes marker lists (a marker list missing
from the cache is treated as "no evidence"). Expression is never fetched, so the
features at serving are the ones the model was trained on. The client object and
the artifact are cached per process; each query opens a short-lived connection.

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

- `get_client` and `get_predictor` are `@st.cache_resource`, so the client object
  and the artifact are created once per process. Connections are per query and
  short-lived; SQLite handles that cheaply.
- `ensure_db` is idempotent: an existing file is used as-is.
- The entrypoint runs `python fetch_cache.py` **before** `streamlit`, so the
  download happens while the container is starting (`APP_STARTING`), and the
  first page view is immediate.

## 3. What the page shows

1. **Inputs** (sidebar): the `top_n` slider, the optional `/markers`
   verification toggle, and captions with the cache path and the model filename.
   Candidate/eligible/set counts are the metrics in the main area.
2. **Tissue + genes**: tissue is a select box populated from the cache's
   vocabulary; genes accept symbols, Ensembl ids, and HGNC aliases/previous
   symbols (`BCMA → TNFRSF17`), reported as "Read as synonyms".
3. **Counts**: candidates, eligible, set size, target coverage.
4. **Ranked table**: rank, cell type, ontology id, score, `pc_rel`, `me_rel`,
   gene count, eligible flag.
5. **Calibrated set line**: "set of N at 90% collapses to <LCA>; top single
   type <leaf>".
6. **Expanders**: lineage support (root first, with rival and margin),
   competing lineages (LCA depth vs the winner), confidence and provenance
   (snapshot, input counts, gate).
7. **Marker verification** (optional): coverage (of the input genes the cache
   can evaluate), enrichment, p-value, and the per-gene evidence table; it
   annotates and never reorders. Marker lists come from the cache only.

## 4. Configuration

| variable | default | purpose |
|---|---|---|
| `CELLXGENE_DB` | `/data/cellxgene.sqlite` (image) or repo `cellxgene.sqlite` | cache path |
| `CELLXGENE_DB_URL` | unset | download the cache when the file is absent |
| `ANNOTACELL_MODEL` | `prediction/model.json` beside the app | artifact path |

The image sets `CELLXGENE_DB=/data/cellxgene.sqlite`, thread caps
(`OMP/OPENBLAS/MKL=2`, matching the 2 vCPU Space), and Streamlit headless mode.
`curl` is installed for the container health check.

## 5. Deployment

```bash
uv run --with "huggingface_hub>=0.27" python scripts/sync_space.py --reason "..."
```

- `scripts/sync_space.py` builds a staging directory: `space/*` plus
  `prediction/` and `dataIngestion/` at the root (Space repos are flat), without
  `*.sqlite`, `__pycache__`, notebooks, `panels.py` (needs the AnnData stack and
  is never imported by the app) or the retired `ontology_index.json`.
- Transport: API by default when a token is available (`HF_TOKEN` or the token
  stored by `hf auth login`), SSH otherwise. HF rotated `hf.co` host keys on
  2026-12-09; a stale `known_hosts` entry breaks the SSH path, which is why the
  API transport is preferred.
- `scripts/install_hooks.sh` installs a post-commit hook that syncs when a
  commit touches `space/`, `prediction/` or `dataIngestion/` — all three are part
  of the deployed payload, so a retrain alone must also reach the Space. Both
  transports mirror deletions (`delete_patterns` / `rsync --delete`), and the
  staged payload excludes `*.sqlite`, `*.part`, `panels.py` and the blacklist.
- The Space card lives in `space/README.md` YAML front matter (`sdk: docker`,
  `app_port: 7860`). Overwriting the README without the front matter puts the
  Space into `CONFIG_ERROR` — keep it.

### Cache provisioning

Free Spaces have **no persistent storage**: `/data` is wiped on every restart
(deploy, manual restart, wake from sleep). The app therefore downloads the slim
2.53 GB cache from:

```
CELLXGENE_DB_URL=https://huggingface.co/datasets/danishritonga/annotacell-cache/resolve/main/cellxgene-slim.sqlite
```

Measured in-cluster: 2.53 GB at ~140 MB/s, ~15–20 s, once per container. The
download streams to `<path>.part` and renames only after the content-length
matches, so an interrupted fetch can never leave a usable truncated database.
With persistent storage enabled the prefetch becomes a no-op after the first
start.

## 6. Local run

```bash
uv sync
CELLXGENE_DB=cellxgene.sqlite uv run streamlit run space/app.py
```

Or reproduce the Space exactly:

```bash
CELLXGENE_DB=$PWD/cellxgene.sqlite uv run streamlit run space/app.py \
  --server.port 8599 --server.address 127.0.0.1 --server.headless true
```

The app resolves `prediction/` in either layout: beside `app.py` (Space) or one
level up (repo).

## 7. Verification performed

- Local: bone marrow + `MZB1, JCHAIN, IGHG1, IGHG2, DERL3, TNFRSF17` → 71
  candidates, 53 eligible, set of 2, LCA antibody secreting cell, top
  plasmablast.
- Alias input `BCMA` → "Read as synonyms: BCMA → TNFRSF17", identical ranking.
- `/markers` path renders the verification table (10 rows on the sample).
- Deployed Space: after each rebuild the prefetch logs `cache ready`, the first
  page view has no download bar, and the same prediction reproduces.
- Slim-cache parity with the full cache on five tissues (cell ids, scores and
  gene counts identical).

## 8. Limits and troubleshooting

| symptom | cause | fix |
|---|---|---|
| `Expression cache not found` | no file, no URL | set `CELLXGENE_DB` or `CELLXGENE_DB_URL` |
| Space `CONFIG_ERROR` | README front matter lost | keep the YAML card in `space/README.md` |
| sync fails on `git clone` | HF host keys rotated, stale `known_hosts` | use `--transport api` |
| first view stalls ~20 s | container restarted, prefetch running | expected on free tier |
| empty tissue list | cache missing/empty | check the download and `PRAGMA integrity_check` |

Operational limits: 15 tissues (slim cache), public and unauthenticated, single
container (2 vCPU / 16 GB), no result persistence, and no server-side input
validation beyond what the predictor reports (`missing_genes`,
`uncached_genes`).
