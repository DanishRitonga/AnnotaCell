"""Nested selection over the degree-2 feature grid (fast, packed path).

For each leave-one-dataset-out fold: pack the training rows once, fit every
degree-2 arm on the inner held-out dataset via column slices, pick the arm with
the best exact@1 on that inner dataset, then refit it on the full outer-train and
score the outer-test rows. Reports the honest estimate of the selection
procedure against fixed linear, fixed quadratic, and `pc_wilson`.

    uv run python -m train.nested_quadratic_search
"""

from __future__ import annotations

import argparse
import itertools
import json
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

from train.m2_baseline import CACHE, fold_metrics
from train.m3_ranker import fit_columns, pack_table

RESULTS = Path(__file__).with_name("results")
BASE = [
    "pc_wilson", "pc_rel", "pc_rank", "pc_unif", "pc_weak",
    "me_norm", "me_rel", "me_rank", "me_unif", "me_weak", "vote_frac", "log_pc",
]
COLS = BASE + [f + "_sq" for f in BASE] + [f"{a}__{b}" for a, b in itertools.combinations(BASE, 2)]
INDEX = {name: position for position, name in enumerate(COLS)}


def pooled() -> pd.DataFrame:
    frames = []
    for panel in ("expression", "intensity"):
        suffix = "" if panel == "expression" else "-intensity"
        frame = pd.read_parquet(CACHE / f"pairs{suffix}.parquet")
        frame["panel"] = panel
        frame["row"] = panel + ":" + frame["row"].astype(str)
        frames.append(frame)
    table = pd.concat(frames, ignore_index=True)
    for feature in BASE:
        table[feature + "_sq"] = table[feature] ** 2
    for first, second in itertools.combinations(BASE, 2):
        table[f"{first}__{second}"] = table[first] * table[second]
    return table


def expand(arm) -> list[str]:
    return (
        list(arm)
        + [f + "_sq" for f in arm]
        + [f"{a}__{b}" for a, b in itertools.combinations(arm, 2)]
    )


def arms() -> list[list[str]]:
    return [expand(combo) for size in (1, 2, 3) for combo in itertools.combinations(BASE, size)]


def scores_for(packed, mask_rows: np.ndarray, table: pd.DataFrame, features: list[str]) -> pd.Series:
    """Fit on packed rows and score every row of `table` that has a candidate."""
    weights = fit_columns(packed, [INDEX[f] for f in features])
    values = table[features].to_numpy(dtype=float) @ weights
    return pd.Series(values, index=table.index)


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


def paired(selected: pd.DataFrame, reference: pd.DataFrame, column: str) -> dict:
    out = {}
    for kind in ("anc", "exact"):
        def hits(frame):
            values = {}
            for rid, group in frame.groupby("row"):
                eligible = group[group.eligible]
                if len(eligible) < 2 or not eligible.y.any():
                    continue
                ranks = eligible[column if kind == "anc" else column].rank(ascending=False, method="average")
                if kind == "anc":
                    values[rid] = bool(ranks[eligible.y == 1].min() == 1.0)
                elif group.kind.iloc[0] == "leaf":
                    truth = ranks[eligible.cell == group.truth.iloc[0]]
                    if len(truth):
                        values[rid] = bool(truth.iloc[0] == 1.0)
            return values

        a, b = hits(selected), hits(reference)
        common = sorted(set(a) & set(b))
        up = sum(1 for rid in common if a[rid] and not b[rid])
        down = sum(1 for rid in common if b[rid] and not a[rid])
        out[kind] = {
            "rows": len(common),
            "selected": float(np.mean([a[rid] for rid in common])),
            "reference": float(np.mean([b[rid] for rid in common])),
            "up": up,
            "down": down,
            "p": float(binomtest(min(up, down), up + down, 0.5).pvalue) if up + down else 1.0,
        }
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", default=str(RESULTS / "nested_quadratic_search.json"))
    args = parser.parse_args()

    table = pooled()
    collections = sorted(table.collection.unique())
    all_arms = arms()
    print(f"{len(all_arms)} arms, {table.row.nunique()} rows, {len(collections)} folds", flush=True)

    linear = ["pc_rel", "me_rel"]
    quadratic = linear + ["pc_rel_sq", "me_rel_sq", "pc_rel__me_rel"]

    chosen, scored = [], []
    start = time.time()
    for position, collection in enumerate(collections, 1):
        others = [name for name in collections if name != collection]
        inner = others[position % len(others)]
        outer_train = table[table.collection != collection]
        inner_train = outer_train[outer_train.collection != inner]
        inner_test = table[table.collection == inner]

        packed_inner = pack_table(inner_train, COLS)
        best = None
        for features in all_arms:
            inner_test["s"] = scores_for(
                packed_inner, None, inner_test, features
            ).reindex(inner_test.index)
            value = exact1(inner_test, "s")
            if best is None or value > best[0]:
                best = (value, features)
        features = best[1]
        chosen.append(tuple(features))

        packed_outer = pack_table(outer_train, COLS)
        test = table[table.collection == collection].copy()
        for name, arm in (("s", features), ("lin", linear), ("quad", quadratic)):
            test[name] = scores_for(packed_outer, None, test, arm).reindex(test.index)
        scored.append(test)
        print(
            f"  fold {position:2d}/{len(collections)} {collection[:8]} "
            f"{len(features)} cols  ({time.time() - start:.0f}s)",
            flush=True,
        )

    frame = pd.concat(scored)
    selected = fold_metrics(frame, "s")
    fixed_lin = fold_metrics(frame, "lin")
    fixed_quad = fold_metrics(frame, "quad")
    baseline = fold_metrics(frame, "pc_wilson")
    result = {
        "provenance": "nested arm selection over the degree-2 grid, leave-one-collection-out",
        "arms": len(all_arms),
        "selected": {k: selected.get(k) for k in ("ancestor_top1", "ancestor_top3", "ancestor_mrr", "exact_top1")},
        "fixed_linear": {k: fixed_lin.get(k) for k in ("ancestor_top1", "ancestor_top3", "ancestor_mrr", "exact_top1")},
        "fixed_quadratic": {k: fixed_quad.get(k) for k in ("ancestor_top1", "ancestor_top3", "ancestor_mrr", "exact_top1")},
        "baseline": {k: baseline.get(k) for k in ("ancestor_top1", "ancestor_top3", "ancestor_mrr", "exact_top1")},
        "paired_selected_vs_fixed_quadratic": paired(
            frame, frame.assign(s=frame["quad"]), "s"
        ),
        "choices": [list(choice) for choice in chosen],
        "choice_counts": dict(Counter(",".join(sorted(set(c) & set(BASE))) for c in chosen)),
        "seconds": round(time.time() - start, 1),
    }
    Path(args.out).write_text(json.dumps(result, indent=2) + "\n")

    print(
        f"\nnested grid      anc@1 {selected['ancestor_top1']:.3f} "
        f"anc@3 {selected['ancestor_top3']:.3f} mrr {selected['ancestor_mrr']:.3f} "
        f"exact@1 {selected['exact_top1']:.3f}"
    )
    print(
        f"fixed quadratic  anc@1 {fixed_quad['ancestor_top1']:.3f} "
        f"anc@3 {fixed_quad['ancestor_top3']:.3f} mrr {fixed_quad['ancestor_mrr']:.3f} "
        f"exact@1 {fixed_quad['exact_top1']:.3f}"
    )
    print(
        f"fixed linear     anc@1 {fixed_lin['ancestor_top1']:.3f} "
        f"anc@3 {fixed_lin['ancestor_top3']:.3f} mrr {fixed_lin['ancestor_mrr']:.3f} "
        f"exact@1 {fixed_lin['exact_top1']:.3f}"
    )
    print(f"baseline         anc@1 {baseline['ancestor_top1']:.3f} exact@1 {baseline['exact_top1']:.3f}")
    print(f"distinct arms chosen: {len(set(chosen))}")
    for label, values in result["paired_selected_vs_fixed_quadratic"].items():
        print(
            f"  selected vs fixed quadratic {label}: {values['selected']:.3f} vs "
            f"{values['reference']:.3f} +{values['up']}/-{values['down']} p={values['p']:.3f}"
        )
    print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
