"""Fetch the pinned SQLite cache without importing Streamlit.

The Space entrypoint runs this before Streamlit binds, so a restart pays the
download while the container is still starting instead of on the first
request. ``app.ensure_db`` reuses ``fetch`` for local runs, where nothing
prefetches.

Credits: the download is a plain HTTP stream to ``<path>.part``, renamed only
after the content-length matches, so an interrupted transfer can never leave a
truncated SQLite file behind.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import Callable

import requests

Report = Callable[[int, int], None]


def fetch(url: str, path: str | Path, report: Report | None = None) -> Path:
    """Stream ``url`` into ``path`` atomically."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    with requests.get(url, stream=True, timeout=120) as response:
        response.raise_for_status()
        total = int(response.headers.get("content-length") or 0)
        written = 0
        with part.open("wb") as handle:
            for chunk in response.iter_content(chunk_size=1 << 20):
                if not chunk:
                    continue
                handle.write(chunk)
                written += len(chunk)
                if report:
                    report(written, total)
    if total:
        size = part.stat().st_size
        if size != total:
            part.unlink(missing_ok=True)
            raise RuntimeError(f"cache download incomplete: {size} of {total} bytes")
    part.replace(path)
    return path


def main() -> int:
    path = Path(os.getenv("CELLXGENE_DB", "/data/cellxgene.sqlite"))
    url = os.getenv("CELLXGENE_DB_URL", "")
    if path.exists():
        print(f"cache present: {path} ({path.stat().st_size / 1e9:.2f} GB)", flush=True)
        return 0
    if not url:
        print("no CELLXGENE_DB_URL; starting without a cache", file=sys.stderr, flush=True)
        return 0
    print(f"fetching {url} -> {path}", flush=True)
    seen = -1

    def report(written: int, total: int) -> None:
        nonlocal seen
        if total and int(10 * written / total) != seen:
            seen = int(10 * written / total)
            print(f"  {written / 1e9:.2f} / {total / 1e9:.2f} GB", flush=True)

    fetch(url, path, report)
    print(f"cache ready: {path} ({path.stat().st_size / 1e9:.2f} GB)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
