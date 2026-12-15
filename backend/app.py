"""AnnotaCell serving app: rank cell types for a cluster's gene list.

Stage one scores every leaf cell type in a tissue from the cached `/query`
expression data with the shipped linear model; stage two optionally annotates
the shortlist with `/markers` evidence. The cache is read-only here: the app
never fetches or writes expression, so the features are the ones the model was
trained on.

Deployment needs one artifact the repo does not carry: the pinned SQLite cache
(~5 GB). Provide it one of three ways:

    CELLXGENE_DB=/data/cellxgene.sqlite        existing file
    CELLXGENE_DB_URL=https://.../cellxgene.sqlite + CELLXGENE_DB=/data/... 
    (local default: ./cellxgene.sqlite next to the repo)

The model artifact defaults to ``prediction/model.json`` beside this app; in a
Space it is synced next to ``app.py`` under ``prediction/``.
"""

from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

# Repo layout: backend/app.py with prediction/ and dataIngestion/ one level up.
# Space layout: backend/ at the root, with prediction/ and dataIngestion/ beside it.
_HERE = Path(__file__).resolve().parent
for _candidate in (_HERE, _HERE.parent):
    if str(_candidate) not in sys.path:
        sys.path.insert(0, str(_candidate))

import pandas as pd
import streamlit as st

from dataIngestion.client import CellxGeneClient
from fetch_cache import fetch
from prediction import CellTypePredictor, MarkerVerifier

HERE = _HERE
_GENE_SPLIT = re.compile(r"[,;\s]+")


def _pick(env: str, relative: str, fallback: Path) -> Path:
    """Env override, then the Space layout, then the repo layout."""
    override = os.getenv(env)
    if override:
        return Path(override)
    for base in (HERE, HERE.parent):
        candidate = base / relative
        if candidate.exists():
            return candidate
    return fallback


DEFAULT_DB = _pick("CELLXGENE_DB", "cellxgene.sqlite", HERE / "cellxgene.sqlite")
DEFAULT_DB_URL = os.getenv("CELLXGENE_DB_URL", "")
MODEL_PATH = _pick("ANNOTACELL_MODEL", "prediction/model.json", HERE / "prediction" / "model.json")
SAMPLE_GENES = "MZB1, JCHAIN, IGHG1, IGHG2, DERL3, TNFRSF17"


# --------------------------------------------------------------------- helpers


def parse_genes(text: str) -> list[str]:
    """Split free text on commas, semicolons and whitespace; drop duplicates."""
    genes = [item.strip() for item in _GENE_SPLIT.split(text) if item.strip()]
    return list(dict.fromkeys(genes))


def ensure_db(path: Path, url: str) -> Path:
    """Download the cache once if a URL is configured and the file is absent."""
    if path.exists() or not url:
        return path
    progress = st.progress(0.0, text=f"downloading cache to {path}")

    def report(written: int, total: int) -> None:
        if total:
            progress.progress(min(written / total, 1.0), text=f"{written / 1e9:.1f} GB")

    fetch(url, path, report)
    progress.empty()
    return path


@st.cache_resource(show_spinner="opening the expression cache")
def get_client(db_path: str, db_url: str) -> CellxGeneClient:
    # Serving must not write: no DDL, no marker inserts, no live fetch.
    return CellxGeneClient(str(ensure_db(Path(db_path), db_url)), read_only=True)


@st.cache_resource(show_spinner="loading the model")
def get_predictor(db_path: str, db_url: str, model_path: str) -> CellTypePredictor:
    return CellTypePredictor(get_client(db_path, db_url), model_path=model_path)


@st.cache_data(show_spinner=False)
def tissue_options(db_path: str, db_url: str) -> list[tuple[str, str]]:
    client = get_client(db_path, db_url)
    rows = client._ids("tissue")
    named = []
    for (term_id,) in rows:
        name = client.name_for("tissue", term_id)
        if name:
            named.append((term_id, name))
    named.sort(key=lambda item: item[1])
    return named


def predictions_frame(result) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "rank": item.rank,
                "cell type": item.cell_name,
                "ontology": item.cell_id,
                "score": round(item.score, 3),
                "pc_rel": round(item.pc_rel, 3),
                "me_rel": round(item.me_rel, 3),
                "genes": item.n_present,
                "eligible": item.eligible,
            }
            for item in result.predictions
        ]
    )


def lineage_frame(result) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "depth": node.depth,
                "ancestor": node.cell_name,
                "ontology": node.cell_id,
                "support": round(node.support, 3),
                "rival": round(node.rival, 3),
                "margin": round(node.margin, 3),
                "leaf": node.is_leaf,
            }
            for node in result.lineage
        ]
    )


def alternatives_frame(result) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "rank": alt.rank,
                "cell type": alt.cell_name,
                "score": round(alt.score, 3),
                "diverges at": alt.lca_name or "-",
                "depth": alt.lca_depth,
            }
            for alt in result.alternatives
        ]
    )


def verification_frame(result) -> pd.DataFrame:
    rows = []
    for item in result.predictions:
        check = item.verification
        rows.append(
            {
                "cell type": item.cell_name,
                "checked": bool(check and check.verified),
                "coverage": None if not check or check.coverage is None else round(check.coverage, 3),
                "enrichment": None if not check or check.enrichment is None else round(check.enrichment, 1),
                "p": None if not check or check.p_value is None else f"{check.p_value:.1e}",
            }
        )
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------ page


def main() -> None:
    st.set_page_config(page_title="AnnotaCell", page_icon=":microscope:", layout="wide")
    st.title("AnnotaCell")
    st.caption(
        "Rank cell types for a cluster from its marker genes and a known tissue. "
        "Evidence comes from the pinned CELLxGENE cache; the calibrated set is the "
        "confidence report."
    )

    with st.sidebar:
        st.header("Inputs")
        top_n = st.slider("Predictions", min_value=3, max_value=20, value=10)
        verify = st.checkbox("Annotate with /markers", value=False)
        st.divider()
        st.caption(f"cache: `{DEFAULT_DB}`")
        st.caption(f"model: `{MODEL_PATH.name}`")
        if DEFAULT_DB_URL:
            st.caption("cache is downloaded from CELLXGENE_DB_URL on first use")

    if not DEFAULT_DB.exists() and not DEFAULT_DB_URL:
        st.error(
            "Expression cache not found. Set `CELLXGENE_DB` to a cellxgene.sqlite "
            "file, or `CELLXGENE_DB_URL` to download it."
        )
        st.stop()
    if not MODEL_PATH.exists():
        st.error(f"Model artifact not found at {MODEL_PATH}.")
        st.stop()

    try:
        options = tissue_options(str(DEFAULT_DB), DEFAULT_DB_URL)
    except Exception as exc:  # noqa: BLE001 - surface the cache problem in the UI
        st.error(f"Could not open the cache: {exc}")
        st.stop()

    if not options:
        st.error("The cache has no tissue vocabulary. Is the database fully built?")
        st.stop()

    lookup = {f"{name} ({term_id})": (term_id, name) for term_id, name in options}
    tissue_label = st.selectbox("Tissue", list(lookup), index=0)
    genes_text = st.text_area(
        "Marker genes (symbols, aliases or Ensembl ids)", value=SAMPLE_GENES, height=110
    )
    genes = parse_genes(genes_text)

    if not genes:
        st.info("Paste at least one gene.")
        return
    if not st.button("Predict", type="primary"):
        return

    term_id, name = lookup[tissue_label]
    try:
        predictor = get_predictor(str(DEFAULT_DB), DEFAULT_DB_URL, str(MODEL_PATH))
        result = predictor.predict(genes, term_id, top_n=top_n)
    except Exception as exc:  # noqa: BLE001 - show the failure, do not crash the page
        st.error(f"Prediction failed: {exc}")
        return

    left, middle, right, far = st.columns(4)
    left.metric("Candidates", result.n_candidates)
    middle.metric("Eligible", result.n_eligible)
    right.metric("Set size", len(result.set_cell_ids))
    far.metric("Target coverage", "-" if result.set_coverage is None else f"{result.set_coverage:.0%}")

    if result.gate_relaxed:
        st.warning(
            "The presence gate was relaxed to the best attainable gene coverage "
            "so the shortlist is not empty."
        )
    if result.uncached_genes:
        st.warning(
            f"{len(result.uncached_genes)} genes are not cached at this snapshot and were skipped: "
            + ", ".join(result.uncached_genes[:8])
        )
    if result.synonym_genes:
        pairs = ", ".join(f"{k} → {v}" for k, v in list(result.synonym_genes.items())[:8])
        st.info(f"Read as synonyms: {pairs}")
    if result.missing_genes:
        st.info(f"Unrecognised genes: {', '.join(result.missing_genes[:8])}")

    st.subheader("Ranked cell types")
    st.dataframe(predictions_frame(result), hide_index=True, use_container_width=True)

    if result.predictions:
        winner = result.predictions[0]
        if result.set_node_name:
            st.success(
                f"Calibrated set ({len(result.set_cell_ids)} types at "
                f"{result.set_coverage:.0%}) collapses to **{result.set_node_name}**. "
                f"Top single type: **{winner.cell_name}**."
            )
        else:
            st.success(f"Top single type: **{winner.cell_name}**.")

    with st.expander("Lineage support", expanded=False):
        st.dataframe(lineage_frame(result), hide_index=True, use_container_width=True)
        st.caption(
            "support = share of eligible leaf score beneath the ancestor; "
            "rival = strongest sibling; margin = support - rival."
        )

    if result.alternatives:
        with st.expander("Competing lineages", expanded=False):
            st.dataframe(alternatives_frame(result), hide_index=True, use_container_width=True)

    if result.confidence is not None:
        with st.expander("Confidence and provenance", expanded=False):
            st.json(
                {
                    "margin": round(result.confidence.margin, 3),
                    "n_present_ratio": round(result.confidence.n_present_ratio, 3),
                    "vote_frac": round(result.confidence.vote_frac, 3),
                    "tissue_id": result.tissue_id,
                    "snapshot_id": result.snapshot_id,
                    "min_present": result.min_present,
                    "input_genes": len(result.input_genes),
                }
            )

    if verify:
        with st.spinner("checking /markers"):
            try:
                MarkerVerifier(get_client(str(DEFAULT_DB), DEFAULT_DB_URL)).verify(result)
                st.subheader("Marker verification")
                st.dataframe(verification_frame(result), hide_index=True, use_container_width=True)
                evidence = result.predictions[0].verification.evidence if result.predictions else []
                if evidence:
                    with st.expander("Per-gene evidence (top ranked type)", expanded=False):
                        st.dataframe(
                            pd.DataFrame(
                                [
                                    {
                                        "gene": item.gene_symbol or item.gene_id,
                                        "in markers": item.in_markers,
                                        "marker rank": item.rank,
                                        "marker score": None
                                        if item.marker_score is None
                                        else round(item.marker_score, 2),
                                    }
                                    for item in evidence
                                ]
                            ),
                            hide_index=True,
                            use_container_width=True,
                        )
                st.caption(
                    "Annotates only: coverage is the share of input genes that are markers; "
                    "enrichment and p compare against a random draw from the tissue's genes."
                )
            except Exception as exc:  # noqa: BLE001
                st.warning(f"Marker verification unavailable: {exc}")


if __name__ == "__main__":
    main()
