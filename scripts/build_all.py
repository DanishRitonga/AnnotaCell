"""Build panels on the AnnotaCell Space for the recommended datasets.

Resumable: with --resume, datasets whose manifest already exists in the HF
dataset repo are skipped. Uses the Space endpoints only; no repo imports.

    uv run python scripts/build_all.py --resume
    uv run python scripts/build_all.py --resume --only <id> --only <id>
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from typing import Any

import requests

DEFAULT_SPACE = "https://danishritonga-annotacell.hf.space"
DEFAULT_DATASET_REPO = "danishritonga/annotacell"
RESULT_KEYS = (
    "status",
    "error",
    "uploaded",
    "hf_path",
    "n_clusters",
    "n_cells_used",
    "peak_rss_gb",
    "build_seconds",
    "panel_rows",
    "tissues",
)


def list_datasets(space: str) -> list[tuple[str, str]]:
    response = requests.get(f"{space}/datasets", timeout=30)
    response.raise_for_status()
    payload = response.json()
    items: list[tuple[str, str]] = []
    for batch in ("batch1", "batch2"):
        for item in payload.get(batch, []):
            items.append((item["id"], item.get("label") or item["id"]))
    return items


def manifest_exists(repo: str, dataset_id: str, root: str = "panels") -> bool:
    url = f"https://huggingface.co/datasets/{repo}/resolve/main/{root}/{dataset_id}/manifest.json"
    try:
        return requests.get(url, timeout=30).status_code == 200
    except requests.RequestException:
        return False


def build_one(
    space: str,
    dataset_id: str,
    k: int,
    cap: int,
    poll: int = 5,
    timeout: int = 1800,
    panel: str = "expression",
) -> dict[str, Any]:
    deadline = time.time() + timeout
    response = None
    while time.time() < deadline:
        try:
            response = requests.post(
                f"{space}/build",
                params={"dataset_id": dataset_id, "k": k, "cap": cap, "panel": panel},
                timeout=60,
            )
        except requests.RequestException as exc:
            print(f"  submit error: {exc}; retrying", flush=True)
            time.sleep(10)
            continue
        if response.status_code == 200:
            break
        if response.status_code == 409:
            print("  busy; waiting", flush=True)
            time.sleep(10)
            continue
        return {
            "status": "error",
            "error": f"HTTP {response.status_code}: {response.text[:200]}",
        }
    else:
        return {"status": "error", "error": "timeout waiting to submit"}

    job_id = response.json()["job_id"]
    print(f"  job {job_id}", flush=True)
    while time.time() < deadline:
        try:
            job = requests.get(f"{space}/jobs/{job_id}", timeout=30).json()
        except requests.RequestException as exc:
            print(f"  poll error: {exc}; retrying", flush=True)
            time.sleep(poll)
            continue
        if job.get("status") in ("done", "error"):
            return job
        if job.get("detail") == "unknown job":
            return {"status": "error", "error": "job lost (Space restarted)"}
        time.sleep(poll)
    return {"status": "error", "error": "timeout waiting for job"}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--space", default=DEFAULT_SPACE)
    parser.add_argument("--dataset-repo", default=DEFAULT_DATASET_REPO)
    parser.add_argument("--dataset", action="append", default=[], help="dataset id (repeatable)")
    parser.add_argument("--only", action="append", default=[], help="restrict to these ids")
    parser.add_argument("--k", type=int, default=20)
    parser.add_argument("--cap", type=int, default=2000)
    parser.add_argument("--resume", action="store_true", help="skip datasets with a manifest")
    parser.add_argument("--force", action="store_true", help="rebuild even when a manifest exists")
    parser.add_argument("--panel", default="expression", choices=["expression", "intensity"])
    parser.add_argument("--timeout", type=int, default=1800, help="seconds per dataset")
    args = parser.parse_args()

    if args.dataset:
        items = [(dataset_id, dataset_id) for dataset_id in args.dataset]
    else:
        items = list_datasets(args.space)
    if args.only:
        allowed = set(args.only)
        items = [item for item in items if item[0] in allowed]
    if not items:
        print("no datasets selected", file=sys.stderr)
        return 2

    root = "panels-intensity" if args.panel == "intensity" else "panels"
    failures: list[tuple[str, str, Any]] = []
    for dataset_id, label in items:
        if args.resume and not args.force and manifest_exists(args.dataset_repo, dataset_id, root):
            print(f"SKIP {label} {dataset_id}", flush=True)
            continue
        print(f"BUILD {label} {dataset_id}", flush=True)
        job = build_one(
            args.space, dataset_id, args.k, args.cap, timeout=args.timeout, panel=args.panel
        )
        summary = {key: job.get(key) for key in RESULT_KEYS}
        print("RESULT", label, json.dumps(summary, default=str), flush=True)
        if job.get("status") != "done" or not job.get("uploaded"):
            failures.append((label, dataset_id, job.get("error")))

    print("FAILURES", json.dumps(failures), flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
