"""M2 baseline: GaussianNB cell-type ranking from panel genes.

Reads the per-tissue panels from the HF dataset, joins each cluster label to the
local `/query` cache, builds one `(row, candidate)` feature table, and evaluates
with leave-one-dataset-out. The truth is reached by ranking any of its
descendant leaves, so internal-node labels need no extra model.

Reports ancestor@1/3/5, MRR, and exact@1 (leaf truths) for the model, the
`pc_wilson`-only baseline, and the `log(pc)` ablation, on identical rows.

    uv run python -m train.m2_baseline --db cellxgene.sqlite
"""

from __future__ import annotations

import argparse
import io
import json
import math
import sqlite3
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from sklearn.naive_bayes import GaussianNB

from dataIngestion.client import CellxGeneClient
from prediction.features import CellFeature, decision_scores, minimum_present, score_rows

REPO = "danishritonga/annotacell"
BASE = f"https://huggingface.co/datasets/{REPO}/resolve/main"
DATASETS_URL = "https://api.cellxgene.cziscience.com/curation/v1/datasets"
CACHE = Path(__file__).with_name(".cache")
FEATURES = ("pc_wilson", "me_norm", "vote_frac")
LOGPC_FEATURES = ("log_pc", "me_norm", "vote_frac")
ZERO = (0.0, 0.0, 0.0)


PANEL_ROOTS = {"expression": "panels", "intensity": "panels-intensity"}

# Columns every pair table must carry; older caches are rebuilt instead of
# crashing later in `stratified`.
REQUIRED_TABLE_COLUMNS = ("closure_depth", "collection", "purity", "kind")

PURITY_BANDS = (
    (0.0, 0.8, "<0.80"),
    (0.8, 0.9, "0.80-0.90"),
    (0.9, 0.99, "0.90-0.99"),
    (0.99, 1.01, ">=0.99"),
)


def collection_map(datasets, cache: Path = CACHE / "collections.json") -> dict[str, str]:
    """dataset_id -> collection_id, from the curation index. Cached on disk.

    Leave-one-collection-out exists because two datasets can come from one
    collection (an HCA harmonization umbrella, for instance); folds must keep
    such siblings together.
    """
    mapping = json.loads(cache.read_text()) if cache.exists() else {}
    if any(dataset not in mapping for dataset in datasets):
        index = requests.get(DATASETS_URL, timeout=120).json()
        mapping = {
            entry["dataset_id"]: entry.get("collection_id") or entry["dataset_id"]
            for entry in index
        }
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps(mapping))
    return {dataset: mapping.get(dataset, dataset) for dataset in datasets}


def pair_tables(panels) -> pd.DataFrame:
    """Concatenate the per-panel pair tables, keeping their row ids distinct."""
    frames = []
    for panel in panels:
        suffix = "" if panel == "expression" else "-intensity"
        frame = pd.read_parquet(CACHE / f"pairs{suffix}.parquet")
        if len(panels) > 1:
            frame["panel"] = panel
            frame["row"] = panel + ":" + frame["row"].astype(str)
        frames.append(frame)
    return pd.concat(frames, ignore_index=True) if len(frames) > 1 else frames[0]


def load_panels(repo: str = REPO, root: str = "panels") -> pd.DataFrame:
    """One row per cluster: dataset, tissue, truth label, and its panel genes."""
    tree = requests.get(
        f"https://huggingface.co/api/datasets/{repo}/tree/main/{root}", timeout=60
    ).json()
    datasets = sorted(e["path"].split("/")[-1] for e in tree if e["type"] == "directory")
    rows = []
    for dataset in datasets:
        manifest = requests.get(
            f"https://huggingface.co/datasets/{repo}/resolve/main/{root}/{dataset}/manifest.json",
            timeout=120,
        ).json()
        for tissue in manifest["tissues"]:
            labels = pd.read_csv(
                io.BytesIO(requests.get(f"{BASE}/{tissue['path']}/labels.csv", timeout=120).content)
            )
            panels = pd.read_csv(
                io.BytesIO(requests.get(f"{BASE}/{tissue['path']}/panels.csv", timeout=120).content)
            )
            for _, label in labels.iterrows():
                genes = sorted(panels.loc[panels.cluster == label["cluster"], "gene"].astype(str))
                if not genes:
                    continue
                rows.append(
                    {
                        "dataset": dataset,
                        "tissue": tissue["tissue_id"],
                        "cluster": str(label["cluster"]),
                        "truth": str(label["label_id"]),
                        "truth_name": label["label_name"],
                        "purity": float(label["purity"]),
                        "n_total": int(label["n_total"]),
                        "genes": genes,
                    }
                )
    frame = pd.DataFrame(rows)
    mapping = collection_map(sorted(frame.dataset.unique()))
    frame["collection"] = frame.dataset.map(mapping)
    return frame


def global_gmax(con: sqlite3.Connection, snapshot=None) -> dict[str, float]:
    """Per-gene peak `me` over every tissue and cell type (serve-time semantics)."""
    sql = "SELECT gene_id, MAX(me) FROM expression WHERE me IS NOT NULL"
    params: tuple = ()
    if snapshot is not None:
        sql += " AND snapshot_id = ?"
        params = (snapshot,)
    sql += " GROUP BY gene_id"
    return {gene: peak for gene, peak in con.execute(sql, params) if peak}


def build_table(rows: pd.DataFrame, client: CellxGeneClient, con: sqlite3.Connection, gmax):
    """One row per (cluster, leaf candidate) with features, gate, and target."""
    snapshot = client.snapshot_id()
    known_sql = "SELECT DISTINCT gene_id FROM expression"
    known_params: tuple = ()
    if snapshot is not None:
        known_sql += " WHERE snapshot_id = ?"
        known_params = (snapshot,)
    known = {gene for (gene,) in con.execute(known_sql, known_params)}
    from cellxgene_ontology_guide.ontology_parser import OntologyParser

    onto = OntologyParser()

    closure_depth = {
        truth: len(onto.get_term_ancestors(truth, include_self=False)) + 1
        for truth in rows.truth.unique()
    }
    pairs = []
    for row_idx, row in rows.iterrows():
        candidates = set(client.tissue_leaves(row.tissue))
        if not candidates:
            continue
        positives = {row.truth} & candidates
        kind = "leaf"
        if not positives:
            positives = candidates & set(onto.get_term_descendants(row.truth))
            kind = "internal" if positives else "unreachable"

        genes = [gene for gene in row.genes if gene in known]
        if not genes:
            continue
        query = (
            "SELECT gene_id, cell_id, me, n, pc FROM expression "
            f"WHERE tissue_id = ? AND gene_id IN ({','.join('?' * len(genes))})"
        )
        params: list = [row.tissue, *genes]
        if snapshot is not None:
            query += " AND snapshot_id = ?"
            params.append(snapshot)
        by_cell: dict[str, list[tuple]] = defaultdict(list)
        for gene, cell, me, n, pc in con.execute(query, params):
            if cell in candidates:
                by_cell[cell].append((gene, cell, me, n, pc))

        # Serve-time gate: only genes a candidate can express count, and the
        # threshold is clamped to the best attainable coverage. Training and
        # serving must select the same eligible pool.
        present = sorted({item[0] for items in by_cell.values() for item in items})
        if not present:
            continue
        k = len(present)
        gate = minimum_present(k)
        flat = [item for items in by_cell.values() for item in items]
        features = score_rows(flat, present, gmax) if flat else {}
        if not features:
            continue
        gate = min(gate, max(feature.n_present for feature in features.values()))
        log_pc: dict[str, float] = {}
        for cell, items in by_cell.items():
            valid = [pc for _g, _c, _me, n, pc in items if pc and pc > 0 and n and n > 0]
            if valid:
                log_pc[cell] = float(np.mean([math.log(pc) for pc in valid]))

        for cell in candidates:
            feature = features.get(cell) or CellFeature(cell, *ZERO)
            pairs.append(
                {
                    "row": row_idx,
                    "dataset": row.dataset,
                    "collection": row.collection,
                    "tissue": row.tissue,
                    "truth": row.truth,
                    "purity": float(row.purity),
                    "closure_depth": closure_depth.get(row.truth, 1),
                    "kind": kind,
                    "K": k,
                    "gate": gate,
                    "cell": cell,
                    "pc_wilson": feature.pc_wilson,
                    "me_norm": feature.me_norm,
                    "vote_frac": feature.vote_frac,
                    "log_pc": log_pc.get(cell, 0.0),
                    "pc_rel": feature.pc_rel,
                    "pc_rank": feature.pc_rank,
                    "me_rel": feature.me_rel,
                    "me_rank": feature.me_rank,
                    "pc_unif": feature.pc_unif,
                    "me_unif": feature.me_unif,
                    "pc_weak": feature.pc_weak,
                    "me_weak": feature.me_weak,
                    "pc_sq": feature.pc_sq,
                    "me_sq": feature.me_sq,
                    "pc_me": feature.pc_me,
                    "n_present": feature.n_present,
                    "y": int(cell in positives),
                }
            )
    table = pd.DataFrame(pairs)
    table["eligible"] = table.n_present >= table.gate
    return table


def fold_metrics(test: pd.DataFrame, column: str) -> dict:
    """Rank eligible candidates per row; ancestor@k, MRR, and exact@1 on leaf truths."""
    ancestor, exact = [], []
    for _rid, group in test.groupby("row"):
        eligible = group[group.eligible]
        if len(eligible) < 2 or not eligible.y.any():
            continue
        ranks = eligible[column].rank(ascending=False, method="average")
        best = float(ranks[eligible.y == 1].min())
        ancestor.append(best)
        if group.kind.iloc[0] == "leaf":
            truth = group.truth.iloc[0]
            hit = ranks[eligible.cell == truth]
            if len(hit):
                exact.append(float(hit.iloc[0]))
    out = {"rows": len(ancestor)}
    if ancestor:
        out.update(
            ancestor_top1=float(np.mean([r == 1 for r in ancestor])),
            ancestor_top3=float(np.mean([r <= 3 for r in ancestor])),
            ancestor_top5=float(np.mean([r <= 5 for r in ancestor])),
            ancestor_mrr=float(np.mean([1.0 / r for r in ancestor])),
            ancestor_median_rank=float(np.median(ancestor)),
        )
    if exact:
        out.update(
            leaf_rows=len(exact),
            exact_top1=float(np.mean([r == 1 for r in exact])),
            exact_mrr=float(np.mean([1.0 / r for r in exact])),
        )
    return out


def stratified(test: pd.DataFrame, column: str) -> dict:
    """Metrics by label kind, purity band and ontology depth of the truth."""
    out = {"kind": {}, "purity": {}, "closure_depth": {}}
    for kind, group in test.groupby("kind"):
        out["kind"][str(kind)] = fold_metrics(group, column)
    for low, high, name in PURITY_BANDS:
        group = test[(test.purity >= low) & (test.purity < high)]
        if not group.empty:
            out["purity"][name] = fold_metrics(group, column)
    bands = pd.cut(test.closure_depth, [0, 2, 4, 100], labels=["1-2", "3-4", "5+"])
    for name, group in test.groupby(bands, observed=True):
        out["closure_depth"][str(name)] = fold_metrics(group, column)
    return out


def leave_one_fold_out(table: pd.DataFrame, key: str = "collection") -> tuple[pd.DataFrame, list[dict]]:
    """Fit on the other folds, score the held-out one, with both feature sets.

    ``key`` is ``collection`` for the reported protocol; ``dataset`` reproduces
    the pre-2026-12 numbers and is kept for provenance.
    """
    scored = []
    per_fold = []
    for value in sorted(table[key].unique()):
        train = table[table[key] != value]
        test = table[table[key] == value].copy()
        if not test.y.any():
            continue
        fold = {
            key: value[:8],
            "datasets": int(test.dataset.nunique()),
            "rows": int(test.row.nunique()),
        }
        for name, columns, column in (
            ("model", FEATURES, "score"),
            ("log_pc", LOGPC_FEATURES, "score_logpc"),
            ("pc_wilson", ("pc_wilson",), "pc_wilson"),
        ):
            if name == "pc_wilson":
                test[column] = test.pc_wilson
            else:
                model = GaussianNB().fit(train[list(columns)].to_numpy(), train.y.to_numpy())
                test[column] = decision_scores(model, test[list(columns)].to_numpy())
            fold[name] = fold_metrics(test, column)
        per_fold.append(fold)
        scored.append(test)
    return pd.concat(scored), per_fold


def panel_table(panel: str, args) -> pd.DataFrame:
    """Load the cached pair table, or rebuild it from the panels and the cache."""
    suffix = "" if panel == "expression" else "-intensity"
    table_path = CACHE / f"pairs{suffix}.parquet"
    if table_path.exists() and not args.rebuild:
        table = pd.read_parquet(table_path)
        missing = [c for c in REQUIRED_TABLE_COLUMNS if c not in table.columns]
        if not missing:
            print(f"loaded {len(table)} pairs from {table_path}")
            return table
        print(f"cached {table_path} predates {missing}; rebuilding")
    con = sqlite3.connect(f"file:{args.db}?mode=ro", uri=True)
    client = CellxGeneClient(args.db)
    panels_path = CACHE / f"panels{suffix}.parquet"
    if panels_path.exists() and not args.refresh_panels:
        rows = pd.read_parquet(panels_path)
    else:
        rows = load_panels(args.repo, PANEL_ROOTS[panel])
        rows.to_parquet(panels_path)
    print(f"panels: {len(rows)} rows over {rows.dataset.nunique()} datasets")
    gmax = global_gmax(con, client.snapshot_id())
    print(f"gmax: {len(gmax)} genes")
    table = build_table(rows, client, con, gmax)
    table.to_parquet(table_path)
    print(f"wrote {len(table)} pairs to {table_path}")
    return table


def main() -> int:
    parser = argparse.ArgumentParser(description="M2 GaussianNB baseline on the real panels.")
    parser.add_argument("--db", default="cellxgene.sqlite")
    parser.add_argument("--repo", default=REPO)
    parser.add_argument("--out", help="results path (default: the panel's cache)")
    parser.add_argument("--rebuild", action="store_true", help="ignore the cached feature table")
    parser.add_argument("--refresh-panels", action="store_true", help="re-download panels")
    parser.add_argument(
        "--panel", default="expression", choices=sorted(PANEL_ROOTS) + ["both"],
        help="both trains on the union, which is what the shipped model uses",
    )
    parser.add_argument(
        "--folds", default="collection", choices=("collection", "dataset"),
        help="grouping key for the held-out folds (default: collection)",
    )
    args = parser.parse_args()

    CACHE.mkdir(parents=True, exist_ok=True)
    panels = ["expression", "intensity"] if args.panel == "both" else [args.panel]
    for panel in panels:
        panel_table(panel, args)
    table = pair_tables(panels)
    suffix = "" if args.panel == "expression" else "-intensity"
    if args.panel == "both":
        suffix = "-both"

    total_rows = int(table.row.nunique())
    unreachable = int(table.loc[table.kind == "unreachable", "row"].nunique())
    scored, per_fold = leave_one_fold_out(table, args.folds)

    def pooled(name: str) -> dict:
        column = {"model": "score", "log_pc": "score_logpc", "pc_wilson": "pc_wilson"}[name]
        return fold_metrics(scored, column)

    results = {
        "rows_total": total_rows,
        "rows_unreachable": unreachable,
        "protocol": f"leave-one-{args.folds}-out",
        "datasets": int(table.dataset.nunique()),
        "collections": int(table.collection.nunique()),
        "pairs": int(len(table)),
        "positives": int(table.y.sum()),
        "eligible_pairs": int(table.eligible.sum()),
        "pooled": {name: pooled(name) for name in ("model", "log_pc", "pc_wilson")},
        "stratified": {
            name: stratified(scored, column)
            for name, column in (("model", "score"), ("log_pc", "score_logpc"), ("pc_wilson", "pc_wilson"))
        },
        "folds": per_fold,
    }
    out_path = Path(args.out) if args.out else CACHE / f"m2_results{suffix}.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n")

    print(
        f"\nrows {total_rows} unreachable {unreachable} pairs {len(table)} "
        f"positives {int(table.y.sum())} eligible {int(table.eligible.sum())}"
    )
    header = f"{'scorer':10}{'rows':>6}{'anc@1':>8}{'anc@3':>8}{'anc@5':>8}{'mrr':>7}{'medRk':>7}{'exact@1':>9}"
    print("\n" + header)
    for name in ("model", "log_pc", "pc_wilson"):
        m = results["pooled"][name]
        print(
            f"{name:10}{m.get('rows', 0):6d}{m.get('ancestor_top1', float('nan')):8.3f}"
            f"{m.get('ancestor_top3', float('nan')):8.3f}{m.get('ancestor_top5', float('nan')):8.3f}"
            f"{m.get('ancestor_mrr', float('nan')):7.3f}{m.get('ancestor_median_rank', float('nan')):7.1f}"
            f"{m.get('exact_top1', float('nan')):9.3f}"
        )
    print(f"\nwrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
