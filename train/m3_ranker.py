"""M3 ranker: linear conditional logit over a row's eligible candidates.

Scores are `w · x` with one weight vector shared across candidates, trained with
a listwise softmax (target uniform over the row's positives). This removes the
independence assumption that made the NB double-count correlated features.

Evaluated with the same leave-one-dataset-out protocol as M2, on identical rows,
against the `pc_wilson` baseline and the M2 NB.

    uv run python -m train.m3_ranker --db cellxgene.sqlite
"""

from __future__ import annotations

import argparse
import json
import math
import sqlite3
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from dataIngestion.client import CellxGeneClient
from prediction.features import DEFAULT_MIN_PRESENT_FRAC
from train.m2_baseline import CACHE, FEATURES, fold_metrics, leave_one_dataset_out


def standardize(groups: list[tuple[np.ndarray, np.ndarray]]):
    stacked = np.vstack([x for x, _q in groups])
    mean = stacked.mean(axis=0)
    scale = stacked.std(axis=0)
    scale[scale == 0] = 1.0
    return mean, scale


def fit_conditional_logit(groups, lam: float = 1e-4) -> np.ndarray:
    """Listwise softmax over each row's candidates; L2-regularised L-BFGS."""
    mean, scale = standardize(groups)
    prepared = [((x - mean) / scale, q) for x, q in groups]
    dim = prepared[0][0].shape[1]

    def loss_grad(weights):
        loss = 0.5 * lam * float(weights @ weights)
        grad = lam * weights
        for x, q in prepared:
            score = x @ weights
            score = score - score.max()
            exp = np.exp(score)
            prob = exp / exp.sum()
            loss -= float((q * np.log(np.maximum(prob, 1e-300))).sum())
            grad += x.T @ (prob - q)
        return loss, grad

    result = minimize(
        loss_grad,
        np.zeros(dim),
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 500, "ftol": 1e-11},
    )
    return result.x / scale  # undo the scaling so scores use raw features


def eligible_groups(table: pd.DataFrame, features: list[str]):
    """Per-row eligible candidate matrices and the uniform positive target."""
    groups = {}
    for rid, group in table.groupby("row"):
        eligible = group[group.eligible]
        if len(eligible) < 2 or not eligible.y.any():
            continue
        x = eligible[list(features)].to_numpy(dtype=float)
        q = eligible.y.to_numpy(dtype=float)
        groups[rid] = (x, q / q.sum(), group.dataset.iloc[0], eligible.index)
    return groups


def score_folds(table: pd.DataFrame, features: list[str]):
    groups = eligible_groups(table, features)
    weights = []
    scores = pd.Series(np.nan, index=table.index)
    for dataset in sorted(table.dataset.unique()):
        train = [g[:2] for rid, g in groups.items() if g[2] != dataset]
        if not train:
            continue
        w = fit_conditional_logit(train)
        weights.append(dict(dataset=dataset[:8], weights=[float(v) for v in w]))
        test = table[(table.dataset == dataset) & table.eligible]
        for _rid, rows in test.groupby("row"):
            scores.loc[rows.index] = rows[list(features)].to_numpy(dtype=float) @ w
    return scores, weights




def conformal_rows(scored: pd.DataFrame) -> pd.DataFrame:
    """Per row: the margin by which the best wrong candidate beats the best positive."""
    out = []
    for _rid, group in scored.groupby("row"):
        eligible = group[group.eligible]
        if len(eligible) < 2 or not eligible.y.any():
            continue
        best_positive = float(eligible.loc[eligible.y == 1, "score_logit"].max())
        out.append(
            {
                "tissue": group.tissue.iloc[0],
                "gap": float(eligible["score_logit"].max()) - best_positive,
            }
        )
    return pd.DataFrame(out)


def conformal_quantile(gaps: np.ndarray, coverage: float) -> float:
    """Finite-sample split-conformal quantile (ceil((n+1)*coverage)-th smallest)."""
    ordered = np.sort(np.asarray(gaps, dtype=float))
    index = math.ceil((len(ordered) + 1) * coverage)
    return float(ordered[min(max(index, 1), len(ordered)) - 1])


def calibration(scored: pd.DataFrame, coverage: float, min_rows: int = 20) -> dict:
    rows = conformal_rows(scored)
    global_q = conformal_quantile(rows.gap.to_numpy(), coverage)
    per_tissue = {}
    for tissue, group in rows.groupby("tissue"):
        if len(group) >= min_rows:
            per_tissue[tissue] = {
                "q": conformal_quantile(group.gap.to_numpy(), coverage),
                "rows": int(len(group)),
            }
    inside = rows.gap <= global_q
    return {
        "coverage": coverage,
        "method": "split-conformal on the out-of-fold score margin",
        "global_q": global_q,
        "global_rows": int(len(rows)),
        "global_empirical_coverage": float(inside.mean()),
        "min_rows_per_tissue": min_rows,
        "per_tissue": per_tissue,
    }


def write_artifact(table: pd.DataFrame, features: list[str], scored: pd.DataFrame,
                   pooled: dict, coverage: float, db: str, path: Path) -> dict:
    groups = [group[:2] for group in eligible_groups(table, features).values()]
    if len(features) == 1:
        weights = np.ones(1)  # a single feature needs no fitted weight
    else:
        weights = fit_conditional_logit(groups)
    client = CellxGeneClient(db)
    con = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    cache = {
        "genes": con.execute("SELECT COUNT(DISTINCT gene_id) FROM expression").fetchone()[0],
        "expression_rows": con.execute("SELECT COUNT(*) FROM expression").fetchone()[0],
        "pairs": con.execute(
            "SELECT COUNT(*) FROM (SELECT DISTINCT tissue_id, cell_id FROM expression)"
        ).fetchone()[0],
    }
    payload = {
        "version": 2,
        "kind": "linear",
        "features": list(features),
        "weights": [float(value) for value in weights],
        "min_present_frac": DEFAULT_MIN_PRESENT_FRAC,
        "snapshot_id": client.snapshot_id(),
        "trained_on": {
            "rows": int(table.row.nunique()),
            "groups": len(groups),
            "pairs": int(len(table)),
            "positives": int(table.y.sum()),
            "tissues": int(table.tissue.nunique()),
            "datasets": int(table.dataset.nunique()),
        },
        "cache": cache,
        "calibration": calibration(scored, coverage),
        "evaluation": {"protocol": "leave-one-dataset-out", "pooled": pooled},
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n")
    return payload

def main() -> int:
    parser = argparse.ArgumentParser(description="M3 conditional-logit ranker.")
    parser.add_argument("--db", default="cellxgene.sqlite")
    parser.add_argument("--features", default=",".join(FEATURES))
    parser.add_argument("--panel", default="expression", choices=["expression", "intensity"])
    parser.add_argument("--table", help="pair table (default: the panel's cache)")
    parser.add_argument("--out", help="results path (default: the panel's cache)")
    parser.add_argument("--artifact", help="write the serve artifact (e.g. prediction/model.json)")
    parser.add_argument("--coverage", type=float, default=0.9, help="conformal target coverage")
    args = parser.parse_args()
    features = [f.strip() for f in args.features.split(",") if f.strip()]
    suffix = "" if args.panel == "expression" else "-intensity"
    table_path = Path(args.table) if args.table else CACHE / f"pairs{suffix}.parquet"
    out_path = Path(args.out) if args.out else CACHE / f"m3_results{suffix}.json"

    table = pd.read_parquet(table_path)
    missing = [f for f in features if f not in table.columns]
    if missing:
        raise SystemExit(f"missing feature columns: {missing}; rebuild the pair table")

    scored, _ = leave_one_dataset_out(table)
    if len(features) == 1:
        weights = [{"dataset": "unit", "weights": [1.0]}]
        scored["score_logit"] = table[features[0]].reindex(scored.index)
    else:
        logit_scores, weights = score_folds(table, features)
        scored["score_logit"] = logit_scores.reindex(scored.index)

    pooled = {
        "logit": fold_metrics(scored, "score_logit"),
        "nb": fold_metrics(scored, "score"),
        "pc_wilson": fold_metrics(scored, "pc_wilson"),
    }
    per_fold = []
    for dataset in sorted(scored.dataset.unique()):
        fold = {"dataset": dataset[:8]}
        for name, column in (("logit", "score_logit"), ("nb", "score"), ("pc_wilson", "pc_wilson")):
            fold[name] = fold_metrics(scored[scored.dataset == dataset], column)
        per_fold.append(fold)

    results = {"features": features, "pooled": pooled, "folds": per_fold, "weights": weights}
    out_path.write_text(json.dumps(results, indent=2) + "\n")

    print(f"features {features}")
    print(f"{'scorer':10}{'rows':>6}{'anc@1':>8}{'anc@3':>8}{'anc@5':>8}{'mrr':>7}{'exact@1':>9}")
    for name in ("logit", "nb", "pc_wilson"):
        m = pooled[name]
        print(
            f"{name:10}{m.get('rows', 0):6d}{m.get('ancestor_top1', float('nan')):8.3f}"
            f"{m.get('ancestor_top3', float('nan')):8.3f}{m.get('ancestor_top5', float('nan')):8.3f}"
            f"{m.get('ancestor_mrr', float('nan')):7.3f}{m.get('exact_top1', float('nan')):9.3f}"
        )
    w = np.array([entry["weights"] for entry in weights])
    print(f"\nweights mean±sd over {len(weights)} folds: " + ", ".join(
        f"{f} {m:+.3f}±{s:.3f}" for f, m, s in zip(features, w.mean(axis=0), w.std(axis=0))
    ))
    if args.artifact:
        payload = write_artifact(table, features, scored, pooled, args.coverage, args.db, Path(args.artifact))
        cal = payload["calibration"]
        print(
            f"artifact {args.artifact}: weights {[round(w, 4) for w in payload['weights']]} "
            f"snapshot {payload['snapshot_id']}"
        )
        print(
            f"  conformal q={cal['global_q']:.4f} coverage={cal['global_empirical_coverage']:.3f} "
            f"rows={cal['global_rows']} per-tissue={len(cal['per_tissue'])}"
        )
    print(f"wrote {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
