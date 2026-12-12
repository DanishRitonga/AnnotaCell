"""Stage one: a cluster's genes plus a known tissue -> ranked leaf cell types.

    predictor = CellTypePredictor(CellxGeneClient())
    result = predictor.predict(["KRT14", "KRT5", ...], "skin of body")

The model artifact is a linear ranker over per-gene relative features
(``pc_rel``, ``me_rel`` and their quadratic terms), so a candidate's score is
``w · x`` and genes contribute by their position among the tissue's candidates
rather than by their expression magnitude. The confidence set comes from a
split-conformal
quantile stored in the artifact: leaves within ``q`` of the top score are
included, and their lowest common ancestor is reported when they share one.
"""

import json
import logging
from pathlib import Path

import numpy as np

from dataIngestion.client import CellxGeneClient
from dataIngestion.models import TISSUE_STATS
from prediction.features import (
    DEFAULT_MIN_PRESENT_FRAC,
    build_lineage,
    minimum_present,
    order_candidates,
    per_gene_max_from_summary,
    score_cells,
)
from prediction.schemas import (
    AlternativeLineage,
    Confidence,
    LineagePrediction,
    Prediction,
    PredictionResult,
)

log = logging.getLogger(__name__)

BATCH_SIZE = 6
MAX_ALTERNATIVES = 3


def load_artifact(path) -> dict:
    """Validate and return the served model payload."""
    payload = json.loads(Path(path).read_text())
    if payload.get("kind") != "linear":
        raise ValueError(
            f"{path}: unsupported artifact kind {payload.get('kind')!r}; retrain with `train.m3_ranker --artifact`"
        )
    features = payload.get("features") or []
    weights = payload.get("weights") or []
    if not features or len(features) != len(weights):
        raise ValueError(f"{path}: features and weights do not line up")
    return payload


class CellTypePredictor:
    """Predict which cell types a cluster's marker genes describe, within one tissue."""

    def __init__(self, client: CellxGeneClient, model_path=None, allow_network: bool = False):
        path = Path(model_path) if model_path else Path(__file__).with_name("model.json")
        if not path.exists():
            raise FileNotFoundError(f"model artifact not found: {path}")
        self.client = client
        self.payload = load_artifact(path)
        self.features = list(self.payload["features"])
        self.weights = np.asarray(self.payload["weights"], dtype=float)
        self.min_present_frac = float(
            self.payload.get("min_present_frac", DEFAULT_MIN_PRESENT_FRAC)
        )
        self.allow_network = allow_network
        self._known = None

    @property
    def known_cells(self):
        if self._known is None:
            self._known = {row[0] for row in self.client._ids("cell")}
        return self._known

    def predict(self, genes, tissue, top_n=10) -> PredictionResult:
        input_symbols = [g.strip() for g in genes if g and g.strip()]
        if not input_symbols:
            raise ValueError("no genes supplied")

        tissue_id, tissue_name = self._resolve_tissue(tissue)
        resolved, missing, synonyms = self._resolve_genes(input_symbols)
        if not resolved:
            raise ValueError(f"none of the supplied genes are known: {', '.join(missing)}")

        current = self.client.snapshot_id()
        trained = self.payload.get("snapshot_id")
        if trained and current and trained != current:
            log.warning(
                "model was trained on snapshot %s but the cache holds %s", trained, current
            )

        cached = self.client.cached_genes(resolved)
        uncached = [gene for gene in resolved if gene not in cached]
        fetch = resolved if self.allow_network else [gene for gene in resolved if gene in cached]
        if not fetch:
            raise ValueError(
                "none of the supplied genes have cached expression at this snapshot "
                f"({self.payload.get('snapshot_id')}); pass allow_network=True to fetch"
            )
        if uncached and not self.allow_network:
            log.warning(
                "%d supplied genes are not cached at this snapshot and were skipped: %s",
                len(uncached),
                ", ".join(uncached[:5]),
            )

        expression = {}
        for start in range(0, len(fetch), BATCH_SIZE):
            summary = self.client.get_expression(fetch[start : start + BATCH_SIZE])
            for gene, tissues in summary.expression_summary.items():
                expression.setdefault(gene, {}).update(tissues)

        # The gate is defined over the genes a *candidate* can express: a row on
        # an internal/rollup term never contributes to n_present, so counting it
        # would raise the threshold above what any candidate can attain.
        candidates = self.client.tissue_leaves(tissue_id)
        present = [
            gene
            for gene in resolved
            if any(
                cell != TISSUE_STATS and cell in candidates
                for cell in expression.get(gene, {}).get(tissue_id, {})
            )
        ]
        if not present:
            raise ValueError(
                f"no cell types in {tissue_name!r} express any of the supplied genes"
            )

        nominal_gate = minimum_present(len(present), self.min_present_frac)
        gmax = per_gene_max_from_summary(expression, present)
        features = score_cells(expression, present, tissue_id, gmax, allowed=candidates)
        if not features:
            raise ValueError(
                f"no cell types in {tissue_name!r} express any of the supplied genes"
            )
        # Disjoint gene patterns can leave every candidate below the nominal
        # gate; clamp to the best attainable so the shortlist and calibrated set
        # are never degenerate, and report that the threshold was relaxed.
        min_present = min(nominal_gate, max(f.n_present for f in features.values()))
        gate_relaxed = nominal_gate > min_present

        matrix = np.array(
            [[getattr(feature, name) for name in self.features] for feature in features.values()],
            dtype=float,
        )
        raw = matrix @ self.weights
        score_map = dict(zip(features, raw))
        ordered = order_candidates(features, score_map, min_present)
        eligible_ids = [cell_id for cell_id, eligible in ordered if eligible]
        n_eligible = len(eligible_ids)

        predictions = []
        for rank, (cell_id, eligible) in enumerate(ordered[:top_n], start=1):
            feature = features[cell_id]
            predictions.append(
                Prediction(
                    cell_id=cell_id,
                    cell_name=self.client.name_for("cell", cell_id),
                    score=float(score_map[cell_id]),
                    pc_wilson=feature.pc_wilson,
                    me_norm=feature.me_norm,
                    vote_frac=feature.vote_frac,
                    pc_rel=feature.pc_rel,
                    pc_rank=feature.pc_rank,
                    me_rel=feature.me_rel,
                    me_rank=feature.me_rank,
                    pc_unif=feature.pc_unif,
                    me_unif=feature.me_unif,
                    pc_weak=feature.pc_weak,
                    me_weak=feature.me_weak,
                    n_present=feature.n_present,
                    eligible=eligible,
                    rank=rank,
                )
            )

        set_ids, set_node_id, set_node_name, set_coverage = [], None, None, None
        lineage, alternatives, confidence = [], [], None
        if ordered:
            winner = ordered[0][0]
            winner_feature = features[winner]

            # Competing lineages: top-ranked candidates outside the winner's subtree.
            winner_subtree = set(self.client.ancestors(winner)) | {winner}
            covered = set(winner_subtree)
            for rank_pos, (cell_id, _eligible) in enumerate(ordered[:top_n], start=1):
                if rank_pos == 1 or cell_id in covered:
                    continue
                subtree = set(self.client.ancestors(cell_id)) | {cell_id}
                # Same ancestry rule as the calibrated set: full ancestor
                # closures, not one arbitrary parent path.
                lca_id = self._lowest_common_ancestor([winner, cell_id])
                # Index of the LCA along its own canonical (first-parent) chain;
                # it can be deeper than the winner's chain when the LCA is off it.
                lca_depth = len(self.client.lineage_path(lca_id)) - 1 if lca_id else None
                alternatives.append(
                    AlternativeLineage(
                        cell_id=cell_id,
                        cell_name=self.client.name_for("cell", cell_id),
                        score=float(score_map[cell_id]),
                        rank=rank_pos,
                        lca_id=lca_id,
                        lca_name=self.client.label(lca_id) if lca_id else None,
                        lca_depth=lca_depth,
                    )
                )
                covered |= subtree
                if len(alternatives) >= MAX_ALTERNATIVES:
                    break

            second = score_map[ordered[1][0]] if len(ordered) > 1 else 0.0
            confidence = Confidence(
                margin=float(score_map[winner] - second),
                n_present_ratio=winner_feature.n_present / len(present),
                vote_frac=winner_feature.vote_frac,
            )

            # Calibrated set: leaves within q of the best eligible score.
            set_coverage = self._target_coverage(tissue_id)
            if eligible_ids:
                threshold = max(score_map[c] for c in eligible_ids) - set_coverage["q"]
                set_ids = [c for c in eligible_ids if score_map[c] >= threshold]
                set_node_id = self._lowest_common_ancestor(set_ids)
                set_node_name = self.client.label(set_node_id) if set_node_id else None

            # The lineage needs non-negative shares: softmax over eligible leaves.
            if eligible_ids:
                values = np.array([score_map[c] for c in eligible_ids], dtype=float)
                shifted = np.exp(values - values.max())
                lineage_scores = dict(zip(eligible_ids, shifted / shifted.sum()))
            else:
                lineage_scores = {}
            lineage = [
                LineagePrediction(
                    cell_id=node.cell_id,
                    cell_name=self.client.label(node.cell_id),
                    depth=node.depth,
                    support=node.support,
                    rival=node.rival,
                    margin=node.margin,
                    is_leaf=node.is_leaf,
                )
                for node in build_lineage(
                    lineage_scores,
                    winner,
                    self.client.ancestors,
                    self.client.lineage_path,
                    self.client.children,
                    self.known_cells,
                    self.client.is_leaf,
                )
            ]

        return PredictionResult(
            tissue_id=tissue_id,
            tissue_name=tissue_name,
            input_symbols=input_symbols,
            input_genes=resolved,
            missing_genes=missing,
            uncached_genes=uncached,
            synonym_genes=synonyms,
            snapshot_id=current,
            min_present=min_present,
            n_candidates=len(features),
            n_eligible=n_eligible,
            gate_relaxed=gate_relaxed,
            lineage=lineage,
            alternatives=alternatives,
            confidence=confidence,
            predictions=predictions,
            set_cell_ids=set_ids,
            set_node_id=set_node_id,
            set_node_name=set_node_name,
            set_coverage=set_coverage["coverage"] if set_coverage else None,
        )

    def _target_coverage(self, tissue_id: str) -> dict:
        """Conformal quantile for this tissue, falling back to the pooled one."""
        calibration = self.payload.get("calibration") or {}
        entry = (calibration.get("per_tissue") or {}).get(tissue_id)
        if entry:
            return {"q": float(entry["q"]), "coverage": float(calibration.get("coverage", 0.9))}
        return {
            "q": float(calibration.get("global_q", 0.0)),
            "coverage": float(calibration.get("coverage", 0.9)),
        }

    def _lowest_common_ancestor(self, cells: list[str]) -> str | None:
        if not cells:
            return None
        sets = [set(self.client.ancestors(cell)) | {cell} for cell in cells]
        common = set.intersection(*sets)
        if not common:
            return None
        # Ties are real in a DAG and iteration order of a set depends on
        # PYTHONHASHSEED; break them lexicographically for reproducibility.
        return max(
            common, key=lambda term: (len(self.client.ancestors(term)), term)
        )

    def _resolve_genes(self, symbols):
        resolved, missing, synonyms, seen = [], [], {}, set()
        for symbol in symbols:
            ensembl, matched = self.client.resolve_gene(symbol)
            if ensembl is None:
                missing.append(symbol)
                continue
            if matched and matched.upper() != symbol.strip().upper():
                synonyms[symbol] = matched
            if ensembl not in seen:
                seen.add(ensembl)
                resolved.append(ensembl)
        return resolved, missing, synonyms

    def _resolve_tissue(self, tissue):
        text = (tissue or "").strip()
        if not text:
            raise ValueError("tissue is required")

        if text.upper().startswith("UBERON:"):
            tissue_id = text.upper()
            name = self.client.name_for("tissue", tissue_id)
            if name is None:
                raise ValueError(f"unknown tissue id: {tissue_id}")
            return tissue_id, name

        tissue_id = self.client.id_for("tissue", text)
        if tissue_id:
            return tissue_id, self.client.name_for("tissue", tissue_id)

        matches = self.client.find("tissue", text)
        if not matches:
            raise ValueError(f"unknown tissue: {text!r}")
        if len(matches) > 1:
            options = ", ".join(f"{name} ({term_id})" for term_id, name in matches)
            raise ValueError(f"ambiguous tissue {text!r}; candidates: {options}")
        tissue_id, name = matches[0]
        return tissue_id, name
