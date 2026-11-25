---
title: AnnotaCell Panel Builder
sdk: docker
app_port: 7860
pinned: false
---

# AnnotaCell Panel Builder

Downloads a CELLxGENE Discover dataset, extracts raw counts, runs one-vs-rest
Wilcoxon on an existing cluster column, and emits `panels.csv`, `labels.csv`
and `manifest.json`. Dataset cells are mapped to coarse tissues through the
ontology (CLO/UBERON ancestor query) and written per tissue under
`panels/{dataset_id}/{tissue_slug}/` (or `panels-intensity/` for the intensity
variant); a root `manifest.json` lists the tissues.
Panel selection is ETL-side: drop the ribosome/mitochondrion blacklist
(`marker_gene_blacklist.json`, grouped by organism), keep `logFC >= 0.5`, `nnz >= min(25, n_cells)`,
`pct_group >= 0.1`, and `pct_rest <= 0.5`, then take the top `k` by `logFC`.
Labels are standardized as
`cluster,tissue_id,tissue_name,label_id,label_name,n_majority,n_total,purity`.
Built for a 2 vCPU / 16 GB Docker Space.

## Endpoints

| method | path | purpose |
|---|---|---|
| GET | `/` | cgroup limits and endpoints |
| GET | `/probe?mb=50` | RTT + range throughput to CELLxGENE and Census S3 |
| GET | `/datasets` | recommended batches and the skip list |
| GET | `/inspect?dataset_id=...` | download and report obs/var/raw/X format before building |
| POST | `/build?dataset_id=...` | start a background build, returns `job_id` |
| GET | `/jobs/{job_id}` | status and result |

`/build` query parameters:

- `dataset_id` (required) — CELLxGENE dataset UUID
- `group_col` — cluster column; auto-detected from `clusters.high.res`,
  `clusters.low.res`, `integrated_snn_res.0.1`, `leiden`, `cluster`, `clusters`,
  then cell type
- `k` — top genes per cluster (default 20, max 50)
- `cap` — max cells per cluster before DE (default 2000)
- `min_cells` — minimum cells per cluster (default 3; small clusters are kept)
- `min_purity` — minimum majority-label fraction (default 0.0)
- `min_genes` — minimum genes per cell (default 200)
- `upload` — upload artifacts to the HF dataset (default true)
- `panel` — `expression` (default; detection-filtered, ranked by logfc, written
  under `panels/`) or `intensity` (no detection floor, ranked by mean expression
  among the cluster's expressing cells, written under `panels-intensity/`)

Example:

```bash
curl -X POST "https://<space>.hf.space/build?dataset_id=5500c673-1610-40a0-86d9-64d987ae50e6&k=20&cap=2000"
# {"job_id":"a1b2c3d4","status":"running"}
curl "https://<space>.hf.space/jobs/a1b2c3d4"
```

## Space secrets and variables

| name | kind | purpose |
|---|---|---|
| `HF_TOKEN` | secret | write token for the dataset repo |
| `HF_DATASET` | variable | e.g. `user/annotacell-panels` |
| `HF_DATASET_PRIVATE` | variable | `1` (default) or `0` |
| `BUILD_TOKEN` | secret | optional; requires `X-Build-Token` header on `/build` |

Without `HF_TOKEN`/`HF_DATASET`, the CSVs stay in `/tmp/annotacell/panels/...`
and are lost when the Space restarts.

## Hardware

The container is 2 vCPU / 16 GB (`cpu.max`, `memory.max`), regardless of what
`os.cpu_count()` or `psutil` report. The Dockerfile caps OpenMP/numba threads
to 2. Do not build the 1M+ atlases here; see `/datasets` for the fit list.

## Repo sync

The Space code lives in `space/` in the main repository. No push to GitHub is
required.

**Local (default).** SSH is used when `HF_TOKEN` is unset. Create `.env.hf` from
`.env.hf.example`, then install the hook once:

```bash
cp .env.hf.example .env.hf    # set HF_SPACE; HF_TOKEN only for api mode
bash scripts/install_hooks.sh
```

Every commit on `main` that touches `space/` runs `scripts/sync_space.py`, which
clones `git@hf.co:spaces/<HF_SPACE>` into a temp directory, mirrors `space/`
into it, commits and pushes to `main`. No token is involved. Set
`HF_TRANSPORT=api` (and `HF_TOKEN`) to use the Hub API instead. To sync another
branch, set `SPACE_SYNC_BRANCH=<branch>` or `SPACE_SYNC_BRANCH='*'`.
Rebase/merge does not run the post-commit hook; run the script manually in that
case.

The sync is local-only; there is no GitHub Actions workflow. The SSH transport
mirrors the folder with `rsync --delete`; the API transport adds and updates but
does not delete files removed from `space/`.
