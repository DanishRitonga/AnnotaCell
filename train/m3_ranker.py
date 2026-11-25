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
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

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


def main() -> int:
    parser = argparse.ArgumentParser(description="M3 conditional-logit ranker.")
    parser.add_argument("--db", default="cellxgene.sqlite")
    parser.add_argument("--features", default=",".join(FEATURES))
    parser.add_argument("--table", default=str(CACHE / "pairs.parquet"))
    parser.add_argument("--out", default=str(CACHE / "m3_results.json"))
    args = parser.parse_args()
    features = [f.strip() for f in args.features.split(",") if f.strip()]

    table = pd.read_parquet(args.table)
    missing = [f for f in features if f not in table.columns]
    if missing:
        raise SystemExit(f"missing feature columns: {missing}; rebuild the pair table")

    scored, _ = leave_one_dataset_out(table)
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
    Path(args.out).write_text(json.dumps(results, indent=2) + "\n")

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
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
