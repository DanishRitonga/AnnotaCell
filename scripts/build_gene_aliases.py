"""Build ``dataIngestion/gene_aliases.json`` from the HGNC complete set.

Aliases and previous symbols are only useful for genes the cache knows, so the
output is filtered to the ``gene`` table of the local SQLite cache. Ambiguous
aliases keep every candidate; the resolver refuses them unless exactly one is
in the vocabulary.

    uv run python scripts/build_gene_aliases.py [--db cellxgene.sqlite]

The source file is the public HGNC export (17 MB, no authentication).
"""

from __future__ import annotations

import argparse
import csv
import json
import sqlite3
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
OUT = Path(__file__).resolve().parent.parent / "dataIngestion" / "gene_aliases.json"


def download(dest: Path) -> None:
    print(f"fetching {URL}", flush=True)
    with urllib.request.urlopen(URL, timeout=120) as response, dest.open("wb") as handle:
        while chunk := response.read(1 << 20):
            handle.write(chunk)
    print(f"downloaded {dest.stat().st_size / 1e6:.1f} MB", flush=True)


def build(source: Path, gene_ids: set[str]) -> dict:
    aliases: dict[str, set[str]] = {}
    genes = 0
    with source.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            ensembl = (row.get("ensembl_gene_id") or "").strip().upper()
            if ensembl not in gene_ids:
                continue
            canonical = (row.get("symbol") or "").strip().upper()
            genes += 1
            for field in ("alias_symbol", "prev_symbol"):
                for raw in (row.get(field) or "").split("|"):
                    alias = raw.strip().upper()
                    if not alias or alias == canonical:
                        continue
                    aliases.setdefault(alias, set()).add(ensembl)
    return {
        "source": "HGNC complete set",
        "url": URL,
        "generated": time.strftime("%Y-%m-%d"),
        "genes": genes,
        "aliases": {alias: sorted(ids) for alias, ids in sorted(aliases.items())},
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--db", default="cellxgene.sqlite", help="cache to read the gene vocabulary from")
    parser.add_argument("--out", default=str(OUT), help=f"output path (default: {OUT})")
    args = parser.parse_args()

    with sqlite3.connect(args.db) as conn:
        gene_ids = {row[0] for row in conn.execute("SELECT id FROM gene")}
    print(f"gene vocabulary: {len(gene_ids)}", flush=True)

    with tempfile.NamedTemporaryFile(suffix=".tsv", delete=False) as handle:
        path = Path(handle.name)
    try:
        download(path)
        payload = build(path, gene_ids)
    finally:
        path.unlink(missing_ok=True)

    out = Path(args.out)
    out.write_text(json.dumps(payload, separators=(",", ":"), sort_keys=False))
    unique = sum(1 for ids in payload["aliases"].values() if len(ids) == 1)
    print(f"aliases: {len(payload['aliases'])} ({unique} unique) -> {out} "
          f"({out.stat().st_size / 1e6:.2f} MB)", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
