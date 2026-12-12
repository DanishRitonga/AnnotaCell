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
from train.m2_baseline import (
    CACHE,
    FEATURES,
    fold_metrics,
    leave_one_fold_out,
    pair_tables,
    stratified,
)


def pack_groups(groups):
    """Pack per-row candidate matrices into padded arrays for batched softmax.

    Returns ``(X, Q, mask)`` with shapes ``(rows, max_candidates, features)``,
    ``(rows, max_candidates)`` and ``(rows, max_candidates)``. Padding is masked
    out of every reduction, so results match a per-row loop exactly.
    """
    rows = len(groups)
    dim = groups[0][0].shape[1]
    lengths = np.fromiter((len(x) for x, _q in groups), dtype=np.int64, count=rows)
    width = int(lengths.max())
    X = np.zeros((rows, width, dim), dtype=float)
    Q = np.zeros((rows, width), dtype=float)
    mask = np.zeros((rows, width), dtype=bool)
    for index, (x, q) in enumerate(groups):
        count = len(x)
        X[index, :count] = x
        Q[index, :count] = q
        mask[index, :count] = True
    return X, Q, mask


def _as_packed(groups):
    if isinstance(groups, tuple):
        return groups
    return pack_groups(groups)


def standardize(groups):
    """Column mean/scale over every real candidate row (padding excluded)."""
    X, _Q, mask = _as_packed(groups)
    values = X[mask]
    mean = values.mean(axis=0)
    scale = values.std(axis=0)
    scale[scale == 0] = 1.0
    return mean, scale


def fit_conditional_logit(groups, lam: float = 1e-4) -> np.ndarray:
    """Listwise softmax over each row's candidates; L2-regularised L-BFGS.

    Batched: one softmax over the whole padded batch per gradient evaluation,
    instead of a Python loop over rows.
    """
    X, Q, mask = _as_packed(groups)
    mean = X[mask].mean(axis=0)
    scale = X[mask].std(axis=0)
    scale[scale == 0] = 1.0
    Z = (X - mean) / scale
    dim = Z.shape[2]
    neg_inf = -np.inf

    def loss_grad(weights):
        scores = Z @ weights
        scores = np.where(mask, scores, neg_inf)
        scores = scores - scores.max(axis=1, keepdims=True)
        exp = np.exp(scores)
        total = exp.sum(axis=1, keepdims=True)
        prob = exp / total
        loss = -float((Q * np.log(np.maximum(prob, 1e-300))).sum())
        loss += 0.5 * lam * float(weights @ weights)
        diff = prob - Q
        grad = np.einsum("rc,rcf->f", diff, Z)
        grad += lam * weights
        return loss, grad

    result = minimize(
        loss_grad,
        np.zeros(dim),
        jac=True,
        method="L-BFGS-B",
        options={"maxiter": 500, "ftol": 1e-11},
    )
    return result.x / scale  # undo the scaling so scores use raw features


def pack_table(table: pd.DataFrame, features: list[str]):
    """Pack every row's eligible candidates once, for all requested features.

    Returns ``(X, Q, mask, datasets)`` where ``X`` is
    ``(rows, max_candidates, len(features))``. Fitting a subset of the columns is
    then a slice, so a grid search pays the groupby cost once instead of once
    per arm.
    """
    row_order = []
    chunks = []
    cache: dict[str, pd.DataFrame] = {}
    for rid, group in table.groupby("row", sort=True):
        eligible = group[group.eligible]
        if len(eligible) < 2 or not eligible.y.any():
            continue
        chunks.append((eligible[list(features)].to_numpy(dtype=float),
                       eligible.y.to_numpy(dtype=float)))
        row_order.append((rid, group.dataset.iloc[0]))
    X, Q, mask = pack_groups([(x, q / q.sum()) for x, q in chunks])
    return X, Q, mask, [dataset for _rid, dataset in row_order]


def fit_columns(packed, columns, lam: float = 1e-4) -> np.ndarray:
    """Fit the conditional logit on a subset of the packed feature columns."""
    X, Q, mask, _datasets = packed
    subset = X[:, :, list(columns)]
    return fit_conditional_logit((subset, Q, mask), lam=lam)


def eligible_groups(table: pd.DataFrame, features: list[str], key: str = "collection"):
    """Per-row eligible candidate matrices and the uniform positive target."""
    groups = {}
    for rid, group in table.groupby("row"):
        eligible = group[group.eligible]
        if len(eligible) < 2 or not eligible.y.any():
            continue
        x = eligible[list(features)].to_numpy(dtype=float)
        q = eligible.y.to_numpy(dtype=float)
        groups[rid] = (x, q / q.sum(), group[key].iloc[0], eligible.index)
    return groups


def score_folds(table: pd.DataFrame, features: list[str], key: str = "collection"):
    groups = eligible_groups(table, features, key)
    weights = []
    scores = pd.Series(np.nan, index=table.index)
    for value in sorted(table[key].unique()):
        train = [g[:2] for rid, g in groups.items() if g[2] != value]
        if not train:
            continue
        w = fit_conditional_logit(train)
        weights.append({key: value[:8], "weights": [float(v) for v in w]})
        test = table[(table[key] == value) & table.eligible]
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
                   pooled: dict, coverage: float, db: str, path: Path,
                   folds: str = "collection") -> dict:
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
            "collections": int(table.collection.nunique()),
        },
        "cache": cache,
        "calibration": calibration(scored, coverage),
        "evaluation": {
            "protocol": f"leave-one-{folds}-out",
            "folds": int(scored[folds].nunique()),
            "pooled": pooled,
            "stratified": {
                name: stratified(scored, column)
                for name, column in (("logit", "score_logit"), ("nb", "score"), ("pc_wilson", "pc_wilson"))
            },
        },
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2) + "\n")
    return payload

def main() -> int:
    parser = argparse.ArgumentParser(description="M3 conditional-logit ranker.")
    parser.add_argument("--db", default="cellxgene.sqlite")
    parser.add_argument("--features", default=",".join(FEATURES))
    parser.add_argument(
        "--panel", default="expression", choices=["expression", "intensity", "both"]
    )
    parser.add_argument(
        "--folds", default="collection", choices=("collection", "dataset"),
        help="grouping key for the held-out folds (default: collection)",
    )
    parser.add_argument("--table", help="pair table (default: the panel's cache)")
    parser.add_argument("--out", help="results path (default: the panel's cache)")
    parser.add_argument("--artifact", help="write the serve artifact (e.g. prediction/model.json)")
    parser.add_argument("--coverage", type=float, default=0.9, help="conformal target coverage")
    args = parser.parse_args()
    features = [f.strip() for f in args.features.split(",") if f.strip()]
    suffix = {"expression": "", "intensity": "-intensity", "both": "-both"}[args.panel]
    table_path = Path(args.table) if args.table else CACHE / f"pairs{suffix}.parquet"
    out_path = Path(args.out) if args.out else CACHE / f"m3_results{suffix}.json"

    if args.panel == "both":
        if args.table:
            parser.error("--table cannot be combined with --panel both")
        try:
            table = pair_tables(["expression", "intensity"])
        except FileNotFoundError as exc:
            raise SystemExit(
                f"missing pair table {exc.filename}; build it with "
                "`python -m train.m2_baseline --panel both --rebuild`"
            ) from None
    else:
        table = pd.read_parquet(table_path)
    required = [
        "row", "eligible", "y", "kind", "purity", "closure_depth",
        "collection", "dataset", "tissue", "truth", "cell",
    ]
    missing = [c for c in [*features, *required] if c not in table.columns]
    if missing:
        raise SystemExit(
            f"pair table is missing {missing}; rebuild it with "
            "`python -m train.m2_baseline --panel both --rebuild`"
        )

    scored, _ = leave_one_fold_out(table, args.folds)
    if len(features) == 1:
        weights = [{"collection": "unit", "weights": [1.0]}]
        scored["score_logit"] = table[features[0]].reindex(scored.index)
    else:
        logit_scores, weights = score_folds(table, features, args.folds)
        scored["score_logit"] = logit_scores.reindex(scored.index)

    pooled = {
        "logit": fold_metrics(scored, "score_logit"),
        "nb": fold_metrics(scored, "score"),
        "pc_wilson": fold_metrics(scored, "pc_wilson"),
    }
    per_fold = []
    for value in sorted(scored[args.folds].unique()):
        subset = scored[scored[args.folds] == value]
        fold = {
            args.folds: value[:8],
            "datasets": int(subset.dataset.nunique()),
        }
        for name, column in (("logit", "score_logit"), ("nb", "score"), ("pc_wilson", "pc_wilson")):
            fold[name] = fold_metrics(subset, column)
        per_fold.append(fold)

    stratified_scores = {
        name: stratified(scored, column)
        for name, column in (("logit", "score_logit"), ("nb", "score"), ("pc_wilson", "pc_wilson"))
    }
    results = {
        "features": features,
        "pooled": pooled,
        "stratified": stratified_scores,
        "folds": per_fold,
        "weights": weights,
    }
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
        payload = write_artifact(
            table, features, scored, pooled, args.coverage, args.db,
            Path(args.artifact), args.folds,
        )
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
