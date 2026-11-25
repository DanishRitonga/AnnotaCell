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
CACHE = Path(__file__).with_name(".cache")
FEATURES = ("pc_wilson", "me_norm", "vote_frac")
LOGPC_FEATURES = ("log_pc", "me_norm", "vote_frac")
ZERO = (0.0, 0.0, 0.0)


def load_panels(repo: str = REPO) -> pd.DataFrame:
    """One row per cluster: dataset, tissue, truth label, and its panel genes."""
    tree = requests.get(
        f"https://huggingface.co/api/datasets/{repo}/tree/main/panels", timeout=60
    ).json()
    datasets = sorted(e["path"].split("/")[-1] for e in tree if e["type"] == "directory")
    rows = []
    for dataset in datasets:
        manifest = requests.get(
            f"https://huggingface.co/datasets/{repo}/resolve/main/panels/{dataset}/manifest.json",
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
                        "genes": genes,
                    }
                )
    return pd.DataFrame(rows)


def global_gmax(con: sqlite3.Connection) -> dict[str, float]:
    """Per-gene peak `me` over every tissue and cell type (serve-time semantics)."""
    return {
        gene: peak
        for gene, peak in con.execute(
            "SELECT gene_id, MAX(me) FROM expression WHERE me IS NOT NULL GROUP BY gene_id"
        )
        if peak
    }


def build_table(rows: pd.DataFrame, client: CellxGeneClient, con: sqlite3.Connection, gmax):
    """One row per (cluster, leaf candidate) with features, gate, and target."""
    from cellxgene_ontology_guide.ontology_parser import OntologyParser

    onto = OntologyParser()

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

        genes = list(row.genes)
        k = len(genes)
        gate = minimum_present(k)
        query = (
            "SELECT gene_id, cell_id, me, n, pc FROM expression "
            f"WHERE tissue_id = ? AND gene_id IN ({','.join('?' * k)})"
        )
        by_cell: dict[str, list[tuple]] = defaultdict(list)
        for gene, cell, me, n, pc in con.execute(query, (row.tissue, *genes)):
            if cell in candidates:
                by_cell[cell].append((gene, cell, me, n, pc))

        flat = [item for items in by_cell.values() for item in items]
        features = score_rows(flat, genes, gmax) if flat else {}
        log_pc: dict[str, float] = {}
        for cell, items in by_cell.items():
            valid = [pc for _g, _c, _me, n, pc in items if pc and pc > 0 and n and n > 0]
            if valid:
                log_pc[cell] = float(np.mean([math.log(pc) for pc in valid]))

        # Row-relative specificity: per gene, where does the candidate sit among
        # the tissue's candidates? Same rows as score_rows, no fitted weights.
        pc_by_cell = {
            cell: {gene: pc for gene, _c, _me, n, pc in items if pc and pc > 0 and n and n > 0}
            for cell, items in by_cell.items()
        }
        per_gene: dict[str, list[tuple[str, float]]] = defaultdict(list)
        for cell, values in pc_by_cell.items():
            for gene, pc in values.items():
                per_gene[gene].append((cell, pc))
        gene_max = {gene: max(pc for _c, pc in vals) for gene, vals in per_gene.items()}
        gene_rank = {}
        for gene, vals in per_gene.items():
            ordered = sorted(vals, key=lambda item: item[1])
            n = len(ordered)
            position = {cell: (rank / (n - 1) if n > 1 else 1.0) for rank, (cell, _pc) in enumerate(ordered)}
            gene_rank[gene] = position
        specificity = {}
        for cell, values in pc_by_cell.items():
            if not values:
                continue
            rel = [pc / gene_max[gene] for gene, pc in values.items()]
            win = [1.0 if pc == gene_max[gene] else 0.0 for gene, pc in values.items()]
            rank = [gene_rank[gene][cell] for gene in values]
            specificity[cell] = (
                float(np.mean(rel)),
                float(np.mean(win)),
                float(np.mean(rank)),
            )

        for cell in candidates:
            feature = features.get(cell) or CellFeature(cell, *ZERO)
            pairs.append(
                {
                    "row": row_idx,
                    "dataset": row.dataset,
                    "tissue": row.tissue,
                    "truth": row.truth,
                    "kind": kind,
                    "K": k,
                    "gate": gate,
                    "cell": cell,
                    "pc_wilson": feature.pc_wilson,
                    "me_norm": feature.me_norm,
                    "vote_frac": feature.vote_frac,
                    "log_pc": log_pc.get(cell, 0.0),
                    "pc_rel": specificity.get(cell, (0.0, 0.0, 0.0))[0],
                    "pc_win": specificity.get(cell, (0.0, 0.0, 0.0))[1],
                    "pc_rank": specificity.get(cell, (0.0, 0.0, 0.0))[2],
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


def leave_one_dataset_out(table: pd.DataFrame) -> tuple[pd.DataFrame, list[dict]]:
    """Fit on the other datasets, score the held-out one, with both feature sets."""
    scored = []
    per_fold = []
    for dataset in sorted(table.dataset.unique()):
        train = table[table.dataset != dataset]
        test = table[table.dataset == dataset].copy()
        if not test.y.any():
            continue
        fold = {"dataset": dataset[:8], "rows": int(test.row.nunique())}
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


def main() -> int:
    parser = argparse.ArgumentParser(description="M2 GaussianNB baseline on the real panels.")
    parser.add_argument("--db", default="cellxgene.sqlite")
    parser.add_argument("--repo", default=REPO)
    parser.add_argument("--out", default=str(CACHE / "m2_results.json"))
    parser.add_argument("--rebuild", action="store_true", help="ignore the cached feature table")
    parser.add_argument("--refresh-panels", action="store_true", help="re-download panels")
    args = parser.parse_args()

    CACHE.mkdir(parents=True, exist_ok=True)
    table_path = CACHE / "pairs.parquet"
    if table_path.exists() and not args.rebuild:
        table = pd.read_parquet(table_path)
        print(f"loaded {len(table)} pairs from {table_path}")
    else:
        con = sqlite3.connect(f"file:{args.db}?mode=ro", uri=True)
        client = CellxGeneClient(args.db)
        panels_path = CACHE / "panels.parquet"
        if panels_path.exists() and not args.refresh_panels:
            rows = pd.read_parquet(panels_path)
        else:
            rows = load_panels(args.repo)
            rows.to_parquet(panels_path)
        print(f"panels: {len(rows)} rows over {rows.dataset.nunique()} datasets")
        gmax = global_gmax(con)
        print(f"gmax: {len(gmax)} genes")
        table = build_table(rows, client, con, gmax)
        table.to_parquet(table_path)
        print(f"wrote {len(table)} pairs to {table_path}")

    total_rows = int(table.row.nunique())
    unreachable = int(table.loc[table.kind == "unreachable", "row"].nunique())
    scored, per_fold = leave_one_dataset_out(table)

    def pooled(name: str) -> dict:
        column = {"model": "score", "log_pc": "score_logpc", "pc_wilson": "pc_wilson"}[name]
        return fold_metrics(scored, column)

    results = {
        "rows_total": total_rows,
        "rows_unreachable": unreachable,
        "pairs": int(len(table)),
        "positives": int(table.y.sum()),
        "eligible_pairs": int(table.eligible.sum()),
        "pooled": {name: pooled(name) for name in ("model", "log_pc", "pc_wilson")},
        "folds": per_fold,
    }
    Path(args.out).write_text(json.dumps(results, indent=2) + "\n")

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
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
