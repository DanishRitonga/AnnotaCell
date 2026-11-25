"""CELLxGENE -> differential-expression panels for AnnotaCell.

Runs inside a Hugging Face Docker Space (2 vCPU / 16 GB). Endpoints:

    GET  /                 cgroup limits and endpoints
    GET  /probe?mb=50      RTT + range throughput to CELLxGENE and S3
    GET  /datasets         recommended dataset batches
    POST /build            start a background build (returns a job id)
    GET  /jobs/{job_id}    status and result of a build

Environment (Space secrets/variables):

    HF_TOKEN               write token for the dataset repo
    HF_DATASET             e.g. "user/annotacell-panels"
    HF_DATASET_PRIVATE     "1" (default) or "0"
    BUILD_TOKEN            optional; require X-Build-Token on /build

The build downloads one H5AD, extracts raw counts, filters to primary cells,
caps each cluster, runs one-vs-rest Wilcoxon, and writes panels.csv,
labels.csv and manifest.json. Artifacts are uploaded to the HF dataset repo
when HF_TOKEN and HF_DATASET are set; the h5ad is always deleted afterwards.
"""

from __future__ import annotations

import gc
import json
import logging
import os
import resource
import shutil
import threading
import time
import uuid
from contextlib import asynccontextmanager
from functools import lru_cache
from importlib.metadata import version as _pkg_version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import requests
import scanpy as sc
from fastapi import FastAPI, Header, HTTPException

try:
    import psutil
except ImportError:  # psutil is optional; cgroup files are the source of truth
    psutil = None

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
log = logging.getLogger("annotacell-space")

DATASETS_URL = "https://api.cellxgene.cziscience.com/curation/v1/datasets"
FILTERS_URL = "https://api.cellxgene.cziscience.com/wmg/v2/filters"
PROBE_URL = "https://datasets.cellxgene.cziscience.com/85f6cdae-10c2-4c97-8a95-cf03f87ecd2e.h5ad"
PROBE_HOSTS = [
    "datasets.cellxgene.cziscience.com",
    "api.cellxgene.cziscience.com",
    "cellxgene-census-public-us-west-2.s3.us-west-2.amazonaws.com",
]
WORK = Path("/tmp/annotacell")
H5AD_DIR = WORK / "h5ad"
OUT_DIR = WORK / "panels"
PANELS = {
    "expression": {
        "root": "panels",
        "selection": (
            "blacklist + logfc>=0.5 + nnz>=min(25,n_cells) + "
            "pct_group>=0.1 + pct_rest<=0.5, top k by logfc"
        ),
    },
    "intensity": {
        "root": "panels-intensity",
        "selection": (
            "blacklist + logfc>=0.5 + pct_rest<=0.5 (no detection floor), "
            "top k by mean expression among the cluster's expressing cells"
        ),
    },
}
DEFAULT_PANEL = "expression"
MAX_JOBS = 20
GROUP_CANDIDATES = [
    "clusters.high.res",
    "clusters.low.res",
    "integrated_snn_res.0.1",
    "leiden",
    "cluster",
    "clusters",
    "cell_type_ontology_term_id",
    "cell_type",
]

BLACKLIST_PATH = Path(__file__).with_name("marker_gene_blacklist.json")
try:
    _BLACKLIST = json.loads(BLACKLIST_PATH.read_text())
    MARKER_BLACKLIST = {
        gene for organism in _BLACKLIST["organisms"].values() for gene in organism["genes"]
    }
except (OSError, ValueError, KeyError):
    MARKER_BLACKLIST = set()

_WMG: dict[str, str] | None = None
_WMG_TS = 0.0
_ONTOLOGY = None


def wmg_tissues() -> dict[str, str]:
    global _WMG, _WMG_TS
    if _WMG is None or time.time() - _WMG_TS > 6 * 3600:
        response = requests.post(
            FILTERS_URL,
            json={"filter": {"organism_ontology_term_id": "NCBITaxon:9606"}},
            timeout=120,
        )
        response.raise_for_status()
        dims = response.json().get("filter_dims", {})
        mapping: dict[str, str] = {}
        for item in dims.get("tissue_terms", []):
            for term_id, label in item.items():
                mapping[term_id] = label
        _WMG = mapping
        _WMG_TS = time.time()
    return _WMG


def _ontology():
    global _ONTOLOGY
    if _ONTOLOGY is None:
        from cellxgene_ontology_guide.ontology_parser import OntologyParser

        _ONTOLOGY = OntologyParser()
    return _ONTOLOGY


@lru_cache(maxsize=None)
def coarse_tissue(term: str | None) -> str | None:
    if not term or term.lower() in {"unknown", "na"}:
        return None
    wmg = wmg_tissues()
    if term in wmg:
        return term
    try:
        ancestors = _ontology().get_term_ancestors(term)
    except Exception:  # noqa: BLE001
        return None
    for ancestor in ancestors:
        if ancestor in wmg:
            return ancestor
    return None

RECOMMENDED = {
    "batch1": [
        {"id": "b796f27e-e191-4f2d-b40c-e6ac58163b4e", "label": "skin (24k, smoke test)"},
        {"id": "5500c673-1610-40a0-86d9-64d987ae50e6", "label": "heart (61k)"},
        {"id": "644a578d-ffdc-446b-9679-e7ab4c919c13", "label": "spleen (94k)"},
        {"id": "881e0e6b-a185-45f1-9b56-81606e91e7ff", "label": "prostate (68k)"},
        {"id": "31f657dc-1875-4c4b-a5ca-ce63b3ef3a82", "label": "pancreas (122k)"},
        {"id": "093d3bfe-6f0f-4ac0-a7a1-829f94d0a49f", "label": "lung (193k)"},
        {"id": "cd2f23c1-aef1-48ae-8eb4-0bcf124e567d", "label": "bone marrow (263k)"},
    ],
    "batch2": [
        {"id": "58f43044-cd3c-42b8-bc0b-3498eb236359", "label": "brain (157k)"},
        {"id": "15d374d6-0dfd-4d8e-ade7-81f73dc921ee", "label": "muscle (202k)"},
        {"id": "ca46ffe6-0a26-4d8d-82fa-81722daf1102", "label": "adipose (166k)"},
        {"id": "5ed90bc0-12f3-4354-b314-0ce0dbb96458", "label": "retina (182k)"},
        {"id": "4ed927e9-c099-49af-b8ce-a2652d069333", "label": "breast snRNA (209k)"},
    ],
    "skip": [
        {"id": "53d208b0-2cfd-4366-9866-c3c6114081bc", "label": "Tabula Sapiens (1.14M, 45 GB)"},
        {"id": "3faad104-2ab8-4434-816d-474d8d2641db", "label": "blood eQTL (1.25M)"},
        {"id": "55003f67-c494-46f1-83fb-902745646379", "label": "breast (2.13M)"},
        {"id": "fd072bc3-2dfb-46f8-b4e3-467cb3223182", "label": "immune integrated (908k)"},
    ],
}


class EmptyTissue(Exception):
    """A per-tissue build produced no usable rows; skip it, not the dataset."""


_DATASETS: dict[str, dict] | None = None
_DATASETS_TS = 0.0
_BUILD_LOCK = threading.Lock()
_JOBS: dict[str, dict] = {}


# --------------------------------------------------------------------------- limits


def _read(path: str) -> str | None:
    try:
        return Path(path).read_text().strip()
    except OSError:
        return None


def limits() -> dict:
    cpu_quota = None
    raw = _read("/sys/fs/cgroup/cpu.max")
    if raw:
        quota, period = raw.split()[:2]
        if quota != "max":
            cpu_quota = round(int(quota) / int(period), 2)
    mem_bytes = None
    for path in ("/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"):
        raw = _read(path)
        if raw and raw != "max":
            mem_bytes = int(raw)
            break
    disk = shutil.disk_usage("/tmp")
    try:
        affinity = len(os.sched_getaffinity(0))
    except AttributeError:
        affinity = os.cpu_count()
    return {
        "cpu_quota": cpu_quota,
        "mem_gb": round(mem_bytes / 1e9, 1) if mem_bytes else None,
        "disk_gb": round(disk.total / 1e9, 1),
        "disk_free_gb": round(disk.free / 1e9, 1),
        "cpu_affinity": affinity,
        "cpu_count": os.cpu_count(),
    }


def peak_rss_gb() -> float:
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024, 2)


# --------------------------------------------------------------------------- probe


def _tls(host: str) -> dict:
    import socket
    import ssl

    t0 = time.perf_counter()
    socket.getaddrinfo(host, 443)
    t1 = time.perf_counter()
    sock = socket.create_connection((host, 443), timeout=15)
    t2 = time.perf_counter()
    ctx = ssl.create_default_context()
    wrapped = ctx.wrap_socket(sock, server_hostname=host)
    t3 = time.perf_counter()
    wrapped.close()
    return {
        "dns_ms": round(1000 * (t1 - t0), 1),
        "tcp_ms": round(1000 * (t2 - t1), 1),
        "tls_ms": round(1000 * (t3 - t2), 1),
    }


def probe(mb: int = 50) -> dict:
    out = {"hosts": {host: _tls(host) for host in PROBE_HOSTS}}
    t0 = time.perf_counter()
    response = requests.get(
        PROBE_URL, headers={"Range": f"bytes=0-{mb * 1_000_000 - 1}"}, timeout=180
    )
    elapsed = time.perf_counter() - t0
    out["range"] = {
        "mb": round(len(response.content) / 1e6, 1),
        "seconds": round(elapsed, 2),
        "mb_s": round(len(response.content) / 1e6 / elapsed, 2),
    }
    out.update(limits())
    return out


# --------------------------------------------------------------------------- datasets


def resolve_dataset(dataset_id: str) -> dict:
    global _DATASETS, _DATASETS_TS
    if _DATASETS is None or time.time() - _DATASETS_TS > 3600:
        log.info("fetching curation dataset index")
        response = requests.get(DATASETS_URL, timeout=180)
        response.raise_for_status()
        _DATASETS = {item["dataset_id"]: item for item in response.json()}
        _DATASETS_TS = time.time()
    item = _DATASETS.get(dataset_id)
    if item is None:
        raise KeyError(f"unknown dataset {dataset_id}")
    h5 = [asset for asset in item.get("assets") or [] if asset.get("filetype") == "H5AD"]
    if not h5:
        raise ValueError(f"dataset {dataset_id} has no H5AD asset")
    return {
        "id": dataset_id,
        "url": h5[0]["url"],
        "size": h5[0].get("filesize") or 0,
        "title": item.get("title"),
        "cell_count": item.get("cell_count"),
        "schema_version": item.get("schema_version"),
        "tissue": [t.get("label") for t in item.get("tissue") or []],
        "assay": [a.get("label") for a in item.get("assay") or []],
        "suspension_type": item.get("suspension_type"),
        "disease": [d.get("label") for d in item.get("disease") or []],
    }


def download(url: str, dest: Path, expected: int = 0) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        if expected and dest.stat().st_size == expected:
            return
        dest.unlink()
    part = dest.with_suffix(".part")
    for attempt in range(3):
        pos = part.stat().st_size if part.exists() else 0
        headers = {"Range": f"bytes={pos}-"} if pos else {}
        try:
            with requests.get(url, headers=headers, stream=True, timeout=(30, 600)) as response:
                if pos and response.status_code == 416:
                    part.replace(dest)
                    return
                if pos and response.status_code == 200:
                    part.unlink(missing_ok=True)
                    pos = 0
                response.raise_for_status()
                mode = "ab" if pos else "wb"
                with open(part, mode) as handle:
                    for chunk in response.iter_content(1 << 20):
                        handle.write(chunk)
        except Exception as exc:  # noqa: BLE001
            log.warning("download attempt %d failed: %s", attempt + 1, exc)
            time.sleep(2)
            continue
        if expected and part.stat().st_size < expected:
            log.warning("download incomplete: %d of %d bytes", part.stat().st_size, expected)
            continue
        part.replace(dest)
        return
    raise RuntimeError(f"download failed after 3 attempts: {url}")


def pick_group_col(obs: pd.DataFrame, preferred: str | None = None) -> str:
    if preferred:
        if preferred not in obs.columns:
            raise ValueError(f"group column {preferred!r} not in obs")
        if obs[preferred].nunique(dropna=True) < 2:
            raise ValueError(f"group column {preferred!r} has fewer than 2 groups")
        return preferred
    for column in GROUP_CANDIDATES:
        if column in obs.columns:
            n = obs[column].nunique(dropna=True)
            if 2 <= n <= 500:
                return column
    raise ValueError(
        "could not pick a cluster column; pass group_col explicitly. "
        f"obs columns: {list(obs.columns)}"
    )


def _mode(series: pd.Series) -> str | None:
    values = series.dropna()
    if values.empty:
        return None
    mode = values.mode()
    return str(mode.iloc[0]) if not mode.empty else None


def label_columns(obs: pd.DataFrame, group: str) -> tuple[str | None, str | None, bool]:
    id_col = (
        "cell_type_ontology_term_id"
        if "cell_type_ontology_term_id" in obs.columns
        else ("cell_type" if "cell_type" in obs.columns else None)
    )
    name_col = "cell_type" if "cell_type" in obs.columns else id_col
    return id_col, name_col, group == id_col


def majority_labels(
    obs: pd.DataFrame,
    group: str,
    id_col: str | None,
    name_col: str | None,
    group_is_id: bool,
    min_cells: int,
    min_purity: float,
) -> pd.DataFrame:
    if id_col is None:
        frame = obs.groupby(group, observed=True).size().rename("n_total").reset_index()
        frame["label_id"] = None
        frame["label_name"] = None
        frame["n_majority"] = frame["n_total"]
        frame["purity"] = 1.0
    elif group_is_id:
        frame = obs.groupby(group, observed=True).size().rename("n_total").reset_index()
        names = obs.groupby(group, observed=True)[name_col].agg(_mode)
        frame["label_id"] = frame[group].astype(str)
        frame["label_name"] = frame[group].map(names)
        frame["n_majority"] = frame["n_total"]
        frame["purity"] = 1.0
    else:
        counts = obs.groupby([group, id_col], observed=True).size().rename("n").reset_index()
        totals = counts.groupby(group, observed=True)["n"].sum().rename("n_total").reset_index()
        names = obs.groupby(id_col, observed=True)[name_col].agg(_mode)
        known = counts[
            ~counts[id_col].astype(str).str.lower().isin(["unknown", "na", ""])
        ]
        if known.empty:
            raise ValueError("no known cell-type labels")
        frame = (
            known.sort_values("n", ascending=False)
            .drop_duplicates(group)
            .rename(columns={id_col: "label_id", "n": "n_majority"})
        )
        frame["label_name"] = frame["label_id"].map(names)
        frame = frame.merge(totals, on=group, how="left")
        frame["purity"] = frame["n_majority"] / frame["n_total"]
    frame = frame[
        ~frame["label_id"].astype(str).str.lower().isin(["unknown", "na"])
        & (frame["n_total"] >= min_cells)
        & (frame["purity"] >= min_purity)
    ].reset_index(drop=True)
    if frame.empty:
        raise EmptyTissue("no clusters passed min_cells/min_purity")
    return frame


def cap_per_group(src: ad.AnnData, group: str, cap: int, seed: int = 0) -> ad.AnnData:
    rng = np.random.default_rng(seed)
    keep: list[np.ndarray] = []
    for _, idx in src.obs.groupby(group, observed=True).indices.items():
        idx = np.asarray(idx)
        if idx.size > cap:
            idx = rng.choice(idx, size=cap, replace=False)
        keep.append(idx)
    return src[np.sort(np.concatenate(keep))].copy()


# --------------------------------------------------------------------------- build


def _top(series: pd.Series, n: int = 10) -> dict:
    counts = series.astype(str).value_counts().head(n)
    return {str(key): int(value) for key, value in counts.items()}


def _describe_matrix(matrix, n_obs: int, n_vars: int) -> dict | None:
    if matrix is None:
        return None
    out = {"type": type(matrix).__name__, "dtype": str(getattr(matrix, "dtype", None))}
    try:
        block = matrix[: min(100, n_obs), : min(100, n_vars)]
        import scipy.sparse as sp

        data = block.data if sp.issparse(block) else np.asarray(block).ravel()
        data = data[np.isfinite(data)]
        out["sample_nonzeros"] = int(data.size)
        out["sample_all_integer"] = (
            bool(np.all(np.isclose(data, np.round(data)))) if data.size else None
        )
        out["sample_min"] = float(data.min()) if data.size else None
        out["sample_max"] = float(data.max()) if data.size else None
    except Exception as exc:  # noqa: BLE001
        out["sample_error"] = f"{type(exc).__name__}: {exc}"
    return out


def inspect_dataset(dataset_id: str) -> dict:
    log.info("inspect start %s", dataset_id)
    info = resolve_dataset(dataset_id)
    H5AD_DIR.mkdir(parents=True, exist_ok=True)
    dest = H5AD_DIR / f"{dataset_id}.h5ad"
    started = time.perf_counter()
    download(info["url"], dest, info.get("size") or 0)
    download_seconds = round(time.perf_counter() - started, 2)

    t0 = time.perf_counter()
    adata = ad.read_h5ad(dest, backed="r")
    obs, var = adata.obs, adata.var
    report = {
        "dataset": info,
        "shape": [int(adata.n_obs), int(adata.n_vars)],
        "obs_columns": list(obs.columns),
        "var_columns": list(var.columns),
        "var_names_head": [str(x) for x in adata.var_names[:5]],
        "uns_keys": list(adata.uns.keys()),
        "obsm_keys": list(adata.obsm.keys()),
        "layers": list(adata.layers.keys()),
        "raw": adata.raw is not None,
        "x": _describe_matrix(adata.X, adata.n_obs, adata.n_vars),
        "raw_x": (
            _describe_matrix(adata.raw.X, adata.n_obs, adata.n_vars)
            if adata.raw is not None
            else None
        ),
        "group_candidates": {
            column: int(obs[column].nunique(dropna=True))
            for column in GROUP_CANDIDATES
            if column in obs.columns
        },
        "obs_dtypes": {
            column: str(obs[column].dtype)
            for column in (
                "cell_type_ontology_term_id",
                "cell_type",
                "is_primary_data",
                "donor_id",
                "tissue_ontology_term_id",
            )
            if column in obs.columns
        },
        "cell_type_ids": (
            _top(obs["cell_type_ontology_term_id"])
            if "cell_type_ontology_term_id" in obs.columns
            else None
        ),
        "cell_type_labels": (
            _top(obs["cell_type"]) if "cell_type" in obs.columns else None
        ),
        "is_primary_data": (
            _top(obs["is_primary_data"]) if "is_primary_data" in obs.columns else None
        ),
        "tissue": (
            _top(obs["tissue_ontology_term_id"], 5)
            if "tissue_ontology_term_id" in obs.columns
            else None
        ),
        "assay": (
            _top(obs["assay_ontology_term_id"], 5)
            if "assay_ontology_term_id" in obs.columns
            else None
        ),
        "donors": (
            int(obs["donor_id"].nunique()) if "donor_id" in obs.columns else None
        ),
        "download_seconds": download_seconds,
        "inspect_seconds": round(time.perf_counter() - t0, 2),
    }
    del adata
    gc.collect()
    log.info(
        "inspect done %s: %d cells x %d genes in %.2fs",
        dataset_id,
        report["shape"][0],
        report["shape"][1],
        report["inspect_seconds"],
    )
    return report


def run_build(
    dataset_id: str,
    group_col: str | None = None,
    k: int = 20,
    cap: int = 2000,
    min_cells: int = 3,
    min_purity: float = 0.0,
    min_genes: int = 200,
    upload: bool = True,
    tissue_filter: str | None = None,
    tissue_id: str | None = None,
    tissue_name: str | None = None,
    output_slug: str | None = None,
    keep_h5ad: bool = False,
    panel: str = DEFAULT_PANEL,
) -> dict:
    if panel not in PANELS:
        raise ValueError(f"unknown panel mode {panel!r}; expected one of {sorted(PANELS)}")
    root_name = PANELS[panel]["root"]
    started = time.perf_counter()
    k = max(1, min(k, 50))
    cap = max(100, min(cap, 5000))
    log.info("build start dataset=%s group=%s k=%s cap=%s", dataset_id, group_col, k, cap)
    info = resolve_dataset(dataset_id)
    H5AD_DIR.mkdir(parents=True, exist_ok=True)
    dest = H5AD_DIR / f"{dataset_id}.h5ad"

    t0 = time.perf_counter()
    download(info["url"], dest, info.get("size") or 0)
    download_seconds = round(time.perf_counter() - t0, 2)
    log.info("downloaded %s in %.2fs", dataset_id, download_seconds)

    t0 = time.perf_counter()
    adata = ad.read_h5ad(dest, backed="r")
    n_cells_total = int(adata.n_obs)
    n_genes_total = int(adata.n_vars)
    obs = adata.obs
    group = pick_group_col(obs, group_col)
    label_id_col, label_name_col, group_is_id = label_columns(obs, group)
    label = label_id_col or group
    mask = pd.Series(True, index=obs.index)
    if "is_primary_data" in obs.columns:
        column = obs["is_primary_data"]
        if column.dtype == bool:
            mask &= column.fillna(False)
        else:
            mask &= column.astype(str).str.lower().isin(["true", "1", "primary", "yes"])
    mask &= obs[group].notna()
    if "tissue_ontology_term_id" not in obs.columns:
        if tissue_filter:
            raise ValueError("dataset has no tissue_ontology_term_id")
        tissue_series = pd.Series([None] * int(mask.sum()), index=obs.index[mask])
    else:
        coarse = obs["tissue_ontology_term_id"].map(coarse_tissue)
        if tissue_filter:
            mask &= coarse.eq(tissue_filter)
        tissue_series = coarse[mask]
    n_tissues = int(tissue_series.dropna().nunique())
    unmapped_cells = int(tissue_series.isna().sum())
    if n_tissues >= 1 and tissue_filter is None:
        load_seconds = round(time.perf_counter() - t0, 2)
        del obs, adata
        gc.collect()
        log.info("multi-tissue %s: %d coarse tissues", dataset_id, n_tissues)
        return _run_multi(
            dataset_id,
            info,
            group_col,
            k,
            cap,
            min_cells,
            min_purity,
            min_genes,
            upload,
            download_seconds,
            load_seconds,
            started,
            panel,
        )
    adata = adata[mask.to_numpy()]
    if adata.raw is not None:
        src = adata.raw.to_adata()
    else:
        src = adata.to_memory()
    del adata
    gc.collect()
    load_seconds = round(time.perf_counter() - t0, 2)
    log.info(
        "loaded %s: %d cells x %d genes in %.2fs",
        dataset_id,
        n_cells_total,
        n_genes_total,
        load_seconds,
    )

    if "tissue_ontology_term_id" in src.obs.columns:
        tissue_series = src.obs["tissue_ontology_term_id"].map(coarse_tissue)
    else:
        tissue_series = pd.Series([None] * src.n_obs, index=src.obs.index)
    n_tissues = int(tissue_series.dropna().nunique())
    unmapped_cells = int(tissue_series.isna().sum())
    if n_tissues >= 1 and tissue_filter is None:
        del src
        gc.collect()
        log.info("multi-tissue %s: %d coarse tissues", dataset_id, n_tissues)
        return _run_multi(
            dataset_id,
            info,
            group_col,
            k,
            cap,
            min_cells,
            min_purity,
            min_genes,
            upload,
            download_seconds,
            load_seconds,
            started,
        )
    if tissue_id is None and n_tissues == 1:
        tissue_id = str(tissue_series.dropna().iloc[0])
    if tissue_name is None and tissue_id:
        tissue_name = wmg_tissues().get(tissue_id, tissue_id)

    if src.n_obs == 0:
        raise ValueError("no cells left after primary/group filtering")

    labels = majority_labels(
        src.obs, group, label_id_col, label_name_col, group_is_id, min_cells, min_purity
    )
    valid = set(labels[group].astype(str))
    src = src[src.obs[group].astype(str).isin(valid)].copy()
    if cap and src.n_obs > cap:
        src = cap_per_group(src, group, cap)

    sc.pp.filter_cells(src, min_genes=min_genes)
    counts = src.obs[group].astype(str).value_counts()
    keep = counts[counts >= 3].index
    src = src[src.obs[group].astype(str).isin(keep)].copy()
    if src.n_obs < 20:
        raise EmptyTissue("too few cells after filtering")

    sc.pp.normalize_total(src, target_sum=1e4)
    sc.pp.log1p(src)
    src.obs[group] = pd.Categorical(src.obs[group].astype(str))
    src.obs[group] = src.obs[group].cat.remove_unused_categories()
    sc.tl.rank_genes_groups(
        src, groupby=group, method="wilcoxon", n_genes=src.n_vars, pts=True
    )

    cluster_intensity = {}
    if panel == "intensity":
        # Mean normalized expression among the cluster's expressing cells: the
        # per-cell intensity, which is not diluted by prevalence the way the
        # mean over all cells (`me`) is. `me = pc * me_pos` exactly, so `me_pos`
        # is the quantity a strong-in-few-cells panel should rank by.
        group_values = src.obs[group].astype(str).to_numpy()
        for cluster in src.obs[group].cat.categories:
            block = src.X[group_values == str(cluster)]
            totals = np.asarray(block.sum(axis=0)).ravel()
            positive = block.getnnz(axis=0) if hasattr(block, "getnnz") else (block != 0).sum(axis=0)
            positive = np.asarray(positive).ravel()
            with np.errstate(invalid="ignore", divide="ignore"):
                mean_positive = np.divide(totals, positive, out=np.zeros_like(totals), where=positive > 0)
            cluster_intensity[str(cluster)] = pd.Series(mean_positive, index=src.var_names)

    group_sizes = src.obs[group].astype(str).value_counts()
    symbols = src.var["feature_name"].to_dict() if "feature_name" in src.var else {}

    rows = []
    for cluster in src.obs[group].cat.categories:
        n_cells = int(group_sizes.get(str(cluster), 0))
        if n_cells == 0:
            continue
        frame = sc.get.rank_genes_groups_df(src, group=cluster)
        frame = frame.rename(
            columns={
                "names": "gene",
                "logfoldchanges": "logfc",
                "pct_nz_group": "pct_group",
                "pct_nz_reference": "pct_rest",
            }
        )
        frame["gene"] = frame["gene"].astype(str)
        frame["nnz"] = frame["pct_group"] * n_cells
        frame = frame[~frame["gene"].isin(MARKER_BLACKLIST)]
        if panel == "intensity":
            frame["me_pos"] = frame["gene"].map(cluster_intensity[str(cluster)])
            frame = frame[
                frame["logfc"].notna()
                & (frame["logfc"] >= 0.5)
                & (frame["pct_rest"] <= 0.5)
                & (frame["me_pos"] > 0)
            ]
            frame = frame.sort_values("me_pos", ascending=False).head(k)
        else:
            frame = frame[
                frame["logfc"].notna()
                & (frame["logfc"] >= 0.5)
                & (frame["nnz"] >= min(25, n_cells))
                & (frame["pct_group"] >= 0.1)
                & (frame["pct_rest"] <= 0.5)
            ]
            frame = frame.sort_values("logfc", ascending=False).head(k)
        for rank, row in enumerate(frame.itertuples(index=False), start=1):
            item = {
                "cluster": str(cluster),
                "gene": row.gene,
                "symbol": symbols.get(row.gene),
                "score": float(row.scores),
                "logfc": float(row.logfc),
                "pct_group": float(row.pct_group),
                "pct_rest": float(row.pct_rest),
                "rank": rank,
            }
            if panel == "intensity":
                item["me_pos"] = float(row.me_pos)
            rows.append(item)
    panel_frame = pd.DataFrame(rows)
    if panel_frame.empty:
        raise EmptyTissue("empty panel")
    log.info(
        "DE done %s: %d clusters, %d cells used, %d panel rows",
        dataset_id,
        panel_frame["cluster"].nunique(),
        src.n_obs,
        len(panel_frame),
    )

    labels_out = labels[labels[group].astype(str).isin(panel_frame["cluster"].unique())].copy()
    labels_out = labels_out.rename(columns={group: "cluster"})
    labels_out["tissue_id"] = tissue_id
    labels_out["tissue_name"] = tissue_name
    labels_out = labels_out[
        [
            "cluster",
            "tissue_id",
            "tissue_name",
            "label_id",
            "label_name",
            "n_majority",
            "n_total",
            "purity",
        ]
    ]

    manifest = {
        "dataset_id": dataset_id,
        "title": info.get("title"),
        "asset_url": info["url"],
        "cell_count": info.get("cell_count"),
        "schema_version": info.get("schema_version"),
        "tissue": info.get("tissue"),
        "tissue_id": tissue_id,
        "tissue_name": tissue_name,
        "n_tissues": n_tissues,
        "unmapped_cells": unmapped_cells,
        "n_cells_tissue": int(src.n_obs),
        "assay": info.get("assay"),
        "suspension_type": info.get("suspension_type"),
        "disease": info.get("disease"),
        "group_col": group,
        "label_col": label,
        "label_name_col": label_name_col,
        "panel": panel,
        "panel_selection": PANELS[panel]["selection"],
        "blacklist_genes": len(MARKER_BLACKLIST),
        "k": k,
        "cap": cap,
        "min_cells": min_cells,
        "min_purity": min_purity,
        "min_genes": min_genes,
        "n_cells_total": n_cells_total,
        "n_cells_used": int(src.n_obs),
        "n_genes_total": n_genes_total,
        "n_genes_used": int(src.n_vars),
        "n_clusters": int(panel_frame["cluster"].nunique()),
        "download_seconds": download_seconds,
        "load_seconds": load_seconds,
        "build_seconds": round(time.perf_counter() - started, 2),
        "peak_rss_gb": peak_rss_gb(),
        "versions": {
            "scanpy": _pkg_version("scanpy"),
            "anndata": _pkg_version("anndata"),
            "pandas": _pkg_version("pandas"),
            "numpy": _pkg_version("numpy"),
        },
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }

    slug = output_slug or (
        tissue_id.replace(":", "_").replace("/", "_") if tissue_id else ""
    )
    out_dir_root = WORK / root_name
    outdir = out_dir_root / dataset_id / slug if slug else out_dir_root / dataset_id
    outdir.mkdir(parents=True, exist_ok=True)
    panel_frame.to_csv(outdir / "panels.csv", index=False)
    labels_out.to_csv(outdir / "labels.csv", index=False)
    (outdir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")

    uploaded = False
    hf_path = None
    token = os.getenv("HF_TOKEN")
    repo = os.getenv("HF_DATASET")
    if upload and token and repo:
        from huggingface_hub import HfApi

        api = HfApi(token=token)
        api.create_repo(
            repo_id=repo,
            repo_type="dataset",
            exist_ok=True,
            private=os.getenv("HF_DATASET_PRIVATE", "1") == "1",
        )
        api.upload_folder(
            folder_path=str(outdir),
            repo_id=repo,
            repo_type="dataset",
            path_in_repo=(
                f"{root_name}/{dataset_id}/{slug}" if slug else f"{root_name}/{dataset_id}"
            ),
            commit_message=f"panels {dataset_id} {slug}",
        )
        uploaded = True
        hf_path = f"{repo}/" + (
            f"{root_name}/{dataset_id}/{slug}" if slug else f"{root_name}/{dataset_id}"
        )
        log.info("uploaded %s to %s", dataset_id, hf_path)
    else:
        log.warning("not uploaded %s: HF_TOKEN/HF_DATASET missing", dataset_id)

    n_cells_tissue = int(src.n_obs)
    if not keep_h5ad:
        dest.unlink(missing_ok=True)
    del src
    gc.collect()

    return {
        "dataset_id": dataset_id,
        "group_col": group,
        "label_col": label,
        "label_name_col": label_name_col,
        "n_cells_total": n_cells_total,
        "n_cells_used": manifest["n_cells_used"],
        "n_genes_used": manifest["n_genes_used"],
        "n_clusters": manifest["n_clusters"],
        "panel_rows": len(panel_frame),
        "tissue_id": tissue_id,
        "tissue_name": tissue_name,
        "n_tissues": n_tissues,
        "unmapped_cells": unmapped_cells,
        "tissues": [
            {
                "tissue_id": tissue_id,
                "tissue_name": tissue_name,
                "slug": slug,
                "n_cells": n_cells_tissue,
                "n_clusters": manifest["n_clusters"],
                "panel_rows": len(panel_frame),
                "uploaded": uploaded,
                "hf_path": hf_path,
                "local_dir": str(outdir),
            }
        ],
        "k": k,
        "cap": cap,
        "download_seconds": download_seconds,
        "load_seconds": load_seconds,
        "build_seconds": manifest["build_seconds"],
        "peak_rss_gb": manifest["peak_rss_gb"],
        "uploaded": uploaded,
        "hf_path": hf_path,
        "local_dir": str(outdir),
    }


def _slug(tissue_id: str) -> str:
    return str(tissue_id).replace(":", "_").replace("/", "_")


def _run_multi(
    dataset_id,
    info,
    group_col,
    k,
    cap,
    min_cells,
    min_purity,
    min_genes,
    upload,
    download_seconds,
    load_seconds,
    started,
    panel,
) -> dict:
    root_name = PANELS[panel]["root"]
    H5AD_DIR.mkdir(parents=True, exist_ok=True)
    dest = H5AD_DIR / f"{dataset_id}.h5ad"
    download(info["url"], dest, info.get("size") or 0)
    obs = ad.read_h5ad(dest, backed="r").obs
    group = pick_group_col(obs, group_col)
    mask = pd.Series(True, index=obs.index)
    if "is_primary_data" in obs.columns:
        column = obs["is_primary_data"]
        if column.dtype == bool:
            mask &= column.fillna(False)
        else:
            mask &= column.astype(str).str.lower().isin(["true", "1", "primary", "yes"])
    mask &= obs[group].notna()
    series = obs["tissue_ontology_term_id"].map(coarse_tissue)[mask]
    counts = series.dropna().value_counts()
    unmapped = int(series.isna().sum())
    del obs
    gc.collect()
    wmg = wmg_tissues()
    results, skipped = [], []
    for tid, n in counts.items():
        tid = str(tid)
        if n < min_cells:
            skipped.append({"tissue_id": tid, "n_cells": int(n)})
            continue
        try:
            result = run_build(
                dataset_id,
                group_col=group_col,
                k=k,
                cap=cap,
                min_cells=min_cells,
                min_purity=min_purity,
                min_genes=min_genes,
                upload=upload,
                tissue_filter=tid,
                tissue_id=tid,
                tissue_name=wmg.get(tid, tid),
                output_slug=_slug(tid),
                keep_h5ad=True,
                panel=panel,
            )
        except EmptyTissue as exc:
            skipped.append({"tissue_id": tid, "n_cells": int(n), "reason": str(exc)})
            continue
        results.append(result)
    if not results:
        raise ValueError("no tissue passed min_cells/min_purity")
    root = WORK / root_name / dataset_id
    root.mkdir(parents=True, exist_ok=True)
    tissues = [
        {**r["tissues"][0], "path": f"{root_name}/{dataset_id}/{r['tissues'][0]['slug']}"}
        for r in results
    ]
    manifest = {
        "dataset_id": dataset_id,
        "title": info.get("title"),
        "asset_url": info["url"],
        "cell_count": info.get("cell_count"),
        "schema_version": info.get("schema_version"),
        "tissue": info.get("tissue"),
        "tissue_ids": list(counts.index),
        "assay": info.get("assay"),
        "suspension_type": info.get("suspension_type"),
        "disease": info.get("disease"),
        "group_col": group_col,
        "label_col": results[0]["label_col"],
        "label_name_col": results[0]["label_name_col"],
        "panel": panel,
        "panel_selection": PANELS[panel]["selection"],
        "blacklist_genes": len(MARKER_BLACKLIST),
        "k": k,
        "cap": cap,
        "min_cells": min_cells,
        "min_purity": min_purity,
        "min_genes": min_genes,
        "n_cells_total": int(info.get("cell_count") or counts.sum() + unmapped),
        "n_cells_used": sum(r["n_cells_used"] for r in results),
        "n_clusters": sum(r["n_clusters"] for r in results),
        "panel_rows": sum(r["panel_rows"] for r in results),
        "n_tissues": len(results),
        "unmapped_cells": unmapped,
        "skipped_tissues": skipped,
        "tissues": tissues,
        "download_seconds": download_seconds,
        "load_seconds": load_seconds,
        "build_seconds": round(time.perf_counter() - started, 2),
        "peak_rss_gb": peak_rss_gb(),
        "versions": {
            "scanpy": _pkg_version("scanpy"),
            "anndata": _pkg_version("anndata"),
            "pandas": _pkg_version("pandas"),
            "numpy": _pkg_version("numpy"),
        },
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    (root / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    uploaded = all(r["uploaded"] for r in results)
    hf_path = None
    token, repo = os.getenv("HF_TOKEN"), os.getenv("HF_DATASET")
    if upload and token and repo:
        from huggingface_hub import HfApi

        api = HfApi(token=token)
        api.create_repo(
            repo_id=repo,
            repo_type="dataset",
            exist_ok=True,
            private=os.getenv("HF_DATASET_PRIVATE", "1") == "1",
        )
        api.upload_file(
            path_or_fileobj=str(root / "manifest.json"),
            path_in_repo=f"{root_name}/{dataset_id}/manifest.json",
            repo_id=repo,
            repo_type="dataset",
            commit_message=f"manifest {dataset_id}",
        )
        for name in ("panels.csv", "labels.csv"):
            try:
                api.delete_file(
                    path_in_repo=f"{root_name}/{dataset_id}/{name}",
                    repo_id=repo,
                    repo_type="dataset",
                    commit_message=f"remove stale {name}",
                )
            except Exception:  # noqa: BLE001
                pass
        hf_path = f"{repo}/{root_name}/{dataset_id}"
    dest.unlink(missing_ok=True)
    gc.collect()
    return {
        "dataset_id": dataset_id,
        "group_col": group_col,
        "label_col": results[0]["label_col"],
        "label_name_col": results[0]["label_name_col"],
        "n_cells_total": manifest["n_cells_total"],
        "n_cells_used": manifest["n_cells_used"],
        "n_clusters": manifest["n_clusters"],
        "panel_rows": manifest["panel_rows"],
        "n_tissues": manifest["n_tissues"],
        "unmapped_cells": unmapped,
        "skipped_tissues": skipped,
        "tissues": tissues,
        "k": k,
        "cap": cap,
        "download_seconds": download_seconds,
        "load_seconds": load_seconds,
        "build_seconds": manifest["build_seconds"],
        "peak_rss_gb": manifest["peak_rss_gb"],
        "uploaded": uploaded,
        "hf_path": hf_path,
        "local_dir": str(root),
    }


def _prune_jobs() -> None:
    if len(_JOBS) <= MAX_JOBS:
        return
    for key in list(_JOBS)[: len(_JOBS) - MAX_JOBS]:
        _JOBS.pop(key, None)


def _run_job(job_id: str, params: dict) -> None:
    _JOBS[job_id] = {"status": "running", "started": time.time(), "params": params}
    log.info("job %s start %s", job_id, params)
    try:
        result = run_build(**params)
        _JOBS[job_id] = {
            "status": "done",
            "started": _JOBS[job_id]["started"],
            "finished": time.time(),
            "params": params,
            **result,
        }
        log.info("job %s done", job_id)
    except Exception as exc:  # noqa: BLE001
        log.exception("build failed")
        _JOBS[job_id] = {
            "status": "error",
            "started": _JOBS[job_id]["started"],
            "finished": time.time(),
            "params": params,
            "error": f"{type(exc).__name__}: {exc}",
        }
    finally:
        _BUILD_LOCK.release()
        _prune_jobs()


# --------------------------------------------------------------------------- app


@asynccontextmanager
async def lifespan(_: FastAPI):
    log.info("limits %s", json.dumps(limits()))
    try:
        log.info("startup probe %s", json.dumps(probe(50)))
    except Exception as exc:  # noqa: BLE001
        log.warning("startup probe failed: %s", exc)
    yield


app = FastAPI(title="AnnotaCell Panel Builder", lifespan=lifespan)


@app.get("/")
def root() -> dict:
    return {
        "ok": True,
        **limits(),
        "endpoints": [
            "/probe?mb=50",
            "/datasets",
            "/inspect?dataset_id=...",
            "/build",
            "/jobs/{job_id}",
        ],
    }


@app.get("/probe")
def probe_endpoint(mb: int = 50) -> dict:
    return probe(mb)


@app.get("/datasets")
def datasets_endpoint() -> dict:
    return RECOMMENDED


@app.get("/inspect")
def inspect_endpoint(dataset_id: str) -> dict:
    try:
        return inspect_dataset(dataset_id)
    except Exception as exc:  # noqa: BLE001
        raise HTTPException(status_code=500, detail=f"{type(exc).__name__}: {exc}")


@app.post("/build")
def build_endpoint(
    dataset_id: str,
    group_col: str | None = None,
    k: int = 20,
    cap: int = 2000,
    min_cells: int = 3,
    min_purity: float = 0.0,
    min_genes: int = 200,
    upload: bool = True,
    panel: str = DEFAULT_PANEL,
    x_build_token: str | None = Header(default=None),
) -> dict:
    if panel not in PANELS:
        raise HTTPException(status_code=400, detail=f"unknown panel {panel!r}")
    token = os.getenv("BUILD_TOKEN")
    if token and x_build_token != token:
        raise HTTPException(status_code=401, detail="bad build token")
    if not _BUILD_LOCK.acquire(blocking=False):
        raise HTTPException(status_code=409, detail="a build is already running")
    job_id = uuid.uuid4().hex[:8]
    params = {
        "dataset_id": dataset_id,
        "group_col": group_col,
        "k": k,
        "cap": cap,
        "min_cells": min_cells,
        "min_purity": min_purity,
        "min_genes": min_genes,
        "upload": upload,
        "panel": panel,
    }
    try:
        threading.Thread(target=_run_job, args=(job_id, params), daemon=True).start()
    except Exception:
        _BUILD_LOCK.release()
        raise
    return {"job_id": job_id, "status": "running"}


@app.get("/jobs/{job_id}")
def job_endpoint(job_id: str) -> dict:
    job = _JOBS.get(job_id)
    if job is None:
        raise HTTPException(status_code=404, detail="unknown job")
    return job
