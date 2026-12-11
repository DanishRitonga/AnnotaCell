"""Exhaustive feature-subset search over the pooled panel tables.

Writes one CSV per grid to ``train/results/`` and prints the ranking. This is the
code behind the 2026-12-09 search; it is kept so the numbers in
``docs/PLAN.md`` can be reproduced, not because further search is expected to
resolve: at 921 scored rows nested selection ties the baseline (PLAN §5).

    uv run python -m train.feature_search --grid 63
    uv run python -m train.feature_search --grid 298
    uv run python -m train.feature_search --grid 63 --nested

``--grid 63`` covers every non-empty subset of ``{pc,me} x {rel,unif,weak}``;
``--grid 298`` covers every size-1..3 subset of the 12 candidate features. With
``--nested`` the arm is chosen inside each leave-one-dataset-out fold on an inner
held-out dataset, which is the honest estimate of the selection procedure.
"""

from __future__ import annotations

import argparse
import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

from train.m2_baseline import CACHE, fold_metrics
from train.m3_ranker import eligible_groups, fit_conditional_logit, score_folds

RESULTS = Path(__file__).with_name("results")
SHAPE_FEATURES = ["pc_rel", "me_rel", "pc_unif", "me_unif", "pc_weak", "me_weak"]
WIDE_FEATURES = [
    "pc_wilson", "pc_rel", "pc_rank", "pc_unif", "pc_weak",
    "me_norm", "me_rel", "me_rank", "me_unif", "me_weak",
    "vote_frac", "log_pc",
]


def pooled() -> pd.DataFrame:
    frames = []
    for panel in ("expression", "intensity"):
        suffix = "" if panel == "expression" else "-intensity"
        frame = pd.read_parquet(CACHE / f"pairs{suffix}.parquet")
        frame["panel"] = panel
        frame["row"] = panel + ":" + frame["row"].astype(str)
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)


def arms_for(grid: int) -> list[list[str]]:
    candidates = SHAPE_FEATURES if grid == 63 else WIDE_FEATURES
    sizes = range(1, len(candidates) + 1) if grid == 63 else range(1, 4)
    return [list(combo) for size in sizes for combo in itertools.combinations(candidates, size)]


def score_arm(table: pd.DataFrame, features: list[str]):
    if len(features) == 1:
        return pd.Series(table[features[0]].to_numpy(), index=table.index), None
    scores, weights = score_folds(table, features)
    return scores, np.array([entry["weights"] for entry in weights])


def fit_score(train: pd.DataFrame, target: pd.DataFrame, features: list[str]):
    if len(features) == 1:
        return target[features[0]].to_numpy(float)
    groups = [group[:2] for group in eligible_groups(train, features).values()]
    weights = fit_conditional_logit(groups)
    return target[features].to_numpy(float) @ weights


def exact1(frame: pd.DataFrame, column: str) -> float:
    hits = []
    for _rid, group in frame.groupby("row"):
        eligible = group[group.eligible]
        if len(eligible) < 2 or not eligible.y.any() or group.kind.iloc[0] != "leaf":
            continue
        truth = eligible[eligible.cell == group.truth.iloc[0]]
        if truth.empty:
            continue
        ranks = eligible[column].rank(ascending=False, method="average")
        hits.append(bool(ranks[truth.index[0]] == 1.0))
    return float(np.mean(hits)) if hits else -1.0


def hit_map(frame: pd.DataFrame, column: str, kind: str) -> dict:
    out = {}
    for rid, group in frame.groupby("row"):
        eligible = group[group.eligible]
        if len(eligible) < 2 or not eligible.y.any():
            continue
        ranks = eligible[column].rank(ascending=False, method="average")
        if kind == "anc":
            out[rid] = bool(ranks[eligible.y == 1].min() == 1.0)
        elif group.kind.iloc[0] == "leaf":
            truth = ranks[eligible.cell == group.truth.iloc[0]]
            if len(truth):
                out[rid] = bool(truth.iloc[0] == 1.0)
    return out


def run_grid(table: pd.DataFrame, grid: int) -> pd.DataFrame:
    arms = arms_for(grid)
    print(f"grid {grid}: {len(arms)} arms over {table.row.nunique()} rows", flush=True)
    rows = []
    for index, features in enumerate(arms, 1):
        scores, weights = score_arm(table, features)
        metrics = fold_metrics(table.assign(s=scores.reindex(table.index)), "s")
        rows.append(
            {
                "features": "+".join(features),
                "n": len(features),
                "anc1": metrics.get("ancestor_top1"),
                "anc3": metrics.get("ancestor_top3"),
                "mrr": metrics.get("ancestor_mrr"),
                "exact1": metrics.get("exact_top1"),
                "neg": int((weights < 0).any()) if weights is not None else 0,
                "wsd": float(np.abs(weights).std(axis=0).max()) if weights is not None else 0.0,
            }
        )
        if index % 40 == 0:
            print(f"  {index}/{len(arms)}", flush=True)
    frame = pd.DataFrame(rows).sort_values(["exact1", "anc1"], ascending=False)
    baseline = fold_metrics(table, "pc_wilson")
    print(
        f"  baseline anc@1 {baseline['ancestor_top1']:.3f} exact@1 {baseline['exact_top1']:.3f}; "
        f"{int((frame.exact1 > baseline['exact_top1']).sum())}/{len(frame)} arms beat it"
    )
    RESULTS.mkdir(exist_ok=True)
    frame.to_csv(RESULTS / f"feature_search_{grid}.csv", index=False)
    return frame


def run_nested(table: pd.DataFrame, grid: int) -> dict:
    arms = arms_for(grid)
    collections = sorted(table.collection.unique())
    chosen, scored = [], []
    for index, collection in enumerate(collections):
        others = [name for name in collections if name != collection]
        inner = others[index % len(others)]
        inner_train = table[(table.collection != collection) & (table.collection != inner)]
        inner_test = table[table.collection == inner].copy()
        best = None
        for features in arms:
            try:
                inner_test["s"] = fit_score(inner_train, inner_test, features)
            except Exception:  # noqa: BLE001
                continue
            value = exact1(inner_test, "s")
            if best is None or value > best[0]:
                best = (value, features)
        features = best[1]
        chosen.append(tuple(features))
        test = table[table.collection == collection].copy()
        test["s"] = fit_score(table[table.collection != collection], test, features)
        scored.append(test)
        print(f"  fold {collection[:8]:9} {'+'.join(features)}", flush=True)

    frame = pd.concat(scored)
    selected = fold_metrics(frame, "s")
    baseline = fold_metrics(frame, "pc_wilson")
    result = {
        "grid": grid,
        "arms": len(arms),
        "selected": {k: selected.get(k) for k in ("ancestor_top1", "ancestor_top3", "ancestor_mrr", "exact_top1")},
        "baseline": {k: baseline.get(k) for k in ("ancestor_top1", "ancestor_top3", "ancestor_mrr", "exact_top1")},
        "choices": [list(choice) for choice in chosen],
        "paired": {},
    }
    for kind in ("anc", "exact"):
        selected_hits = hit_map(frame, "s", kind)
        baseline_hits = hit_map(frame, "pc_wilson", kind)
        common = sorted(set(selected_hits) & set(baseline_hits))
        up = sum(1 for rid in common if selected_hits[rid] and not baseline_hits[rid])
        down = sum(1 for rid in common if baseline_hits[rid] and not selected_hits[rid])
        result["paired"][kind] = {
            "rows": len(common),
            "selected": float(np.mean([selected_hits[rid] for rid in common])),
            "baseline": float(np.mean([baseline_hits[rid] for rid in common])),
            "up": up,
            "down": down,
            "p": float(binomtest(min(up, down), up + down, 0.5).pvalue) if up + down else 1.0,
        }
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / f"nested_selection_{grid}.json").write_text(json.dumps(result, indent=2) + "\n")
    print(
        f"  nested anc@1 {result['selected']['ancestor_top1']:.3f} exact@1 {result['selected']['exact_top1']:.3f} "
        f"vs baseline {result['baseline']['ancestor_top1']:.3f} / {result['baseline']['exact_top1']:.3f}"
    )
    print(f"  choices: {Counter(chosen).most_common()}")
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, choices=(63, 298), default=63)
    parser.add_argument("--nested", action="store_true", help="also run nested selection")
    args = parser.parse_args()

    table = pooled()
    run_grid(table, args.grid)
    if args.nested:
        run_nested(table, args.grid)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
