import json
import logging
import sqlite3
from contextlib import closing
from functools import lru_cache
from pathlib import Path

import requests
from cellxgene_ontology_guide.ontology_parser import OntologyParser

try:
    from .models import (
        TISSUE_STATS,
        AggregatedCell,
        ExpressionMetric,
        ExpressionSummary,
        Marker,
        MarkerList,
    )
except ImportError:
    from models import (
        TISSUE_STATS,
        AggregatedCell,
        ExpressionMetric,
        ExpressionSummary,
        Marker,
        MarkerList,
    )

logging.basicConfig(
    level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s"
)

FILTERS_URL = "https://api.cellxgene.cziscience.com/wmg/v2/filters"
PRIMARY_FILTER_URL = (
    "https://api.cellxgene.cziscience.com/wmg/v2/primary_filter_dimensions"
)
QUERY_URL = "https://api.cellxgene.cziscience.com/wmg/v2/query"
MARKERS_URL = "https://api.cellxgene.cziscience.com/wmg/v2/markers"

FULL_MARKERS = 50

ORGANISM_HUMAN = "NCBITaxon:9606"

ALIASES_PATH = Path(__file__).with_name("gene_aliases.json")


@lru_cache(maxsize=None)
def _aliases(path: str) -> dict[str, tuple[str, ...]]:
    """HGNC aliases and previous symbols, filtered to the cached vocabulary."""
    try:
        payload = json.loads(Path(path).read_text())
    except (FileNotFoundError, ValueError):
        return {}
    return {alias: tuple(ids) for alias, ids in payload.get("aliases", {}).items()}


_ontology = OntologyParser()


@lru_cache(maxsize=None)
def _ancestors(term_id):
    try:
        return tuple(_ontology.get_term_ancestors(term_id, include_self=False))
    except (ValueError, KeyError):
        return ()


@lru_cache(maxsize=None)
def _ancestors_root_first(term_id):
    return tuple(reversed(_ancestors(term_id)))


@lru_cache(maxsize=None)
def _children(term_id):
    try:
        return tuple(_ontology.get_term_children(term_id))
    except (ValueError, KeyError):
        return ()


@lru_cache(maxsize=None)
def _parents(term_id):
    try:
        return tuple(_ontology.get_term_parents(term_id))
    except (ValueError, KeyError):
        return ()

SCHEMA = """
CREATE TABLE IF NOT EXISTS tissue (
    id   TEXT PRIMARY KEY,
    name TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS cell (
    id   TEXT PRIMARY KEY,
    name TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS gene (
    id   TEXT PRIMARY KEY,
    name TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS meta (
    key   TEXT PRIMARY KEY,
    value TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS marker (
    tissue_id   TEXT NOT NULL REFERENCES tissue(id) ON DELETE CASCADE,
    cell_id     TEXT NOT NULL REFERENCES cell(id)   ON DELETE CASCADE,
    gene_id     TEXT NOT NULL REFERENCES gene(id)   ON DELETE CASCADE,
    marker_score REAL,
    specificity  REAL,
    snapshot_id TEXT NOT NULL,
    PRIMARY KEY (tissue_id, cell_id, gene_id)
);
CREATE TABLE IF NOT EXISTS expression (
    gene_id     TEXT NOT NULL REFERENCES gene(id)   ON DELETE CASCADE,
    tissue_id   TEXT NOT NULL REFERENCES tissue(id) ON DELETE CASCADE,
    cell_id     TEXT NOT NULL REFERENCES cell(id)   ON DELETE CASCADE,
    me  REAL,
    n   INTEGER,
    pc  REAL,
    tpc REAL,
    snapshot_id TEXT NOT NULL,
    PRIMARY KEY (gene_id, tissue_id, cell_id)
);
CREATE INDEX IF NOT EXISTS idx_gene_name   ON gene(name);
CREATE INDEX IF NOT EXISTS idx_cell_name   ON cell(name);
CREATE INDEX IF NOT EXISTS idx_tissue_name ON tissue(name);
CREATE INDEX IF NOT EXISTS idx_marker_snapshot     ON marker(snapshot_id);
CREATE INDEX IF NOT EXISTS idx_expression_snapshot ON expression(snapshot_id);
CREATE INDEX IF NOT EXISTS idx_expression_gene     ON expression(gene_id, snapshot_id);
"""


class CellxGeneClient:
    def __init__(
        self,
        db_path="ontology.sqlite",
        timeout=120,
        session=None,
        organism=ORGANISM_HUMAN,
        read_only: bool = False,
    ):
        self.db_path = db_path
        self.timeout = timeout
        self.session = session or requests.Session()
        self.organism = organism
        self.read_only = read_only
        self._non_leaves = None
        self._tissue_leaves: dict[str, list[str]] = {}
        self._init_db()

    def _init_db(self):
        if self.read_only:
            # Serving opens an existing cache and must not run DDL or migrations.
            with closing(self._connect()) as conn:
                tables = {
                    row[0]
                    for row in conn.execute(
                        "SELECT name FROM sqlite_master WHERE type = 'table'"
                    )
                }
            missing = {"cell", "gene", "tissue", "expression", "marker", "meta"} - tables
            if missing:
                raise RuntimeError(
                    f"{self.db_path} is not a complete cache (missing: {', '.join(sorted(missing))})"
                )
            return
        with closing(self._connect()) as conn:
            self._migrate(conn)
            conn.executescript(SCHEMA)

    @staticmethod
    def _migrate(conn):
        """Drop derived caches created before snapshot tracking so they can be rebuilt."""
        for table in ("marker", "expression"):
            cols = {r[1] for r in conn.execute(f"PRAGMA table_info({table})")}
            if cols and "snapshot_id" not in cols:
                conn.execute(f"DROP TABLE {table}")
        conn.commit()

    def _connect(self):
        if self.read_only:
            conn = sqlite3.connect(f"file:{self.db_path}?mode=ro", uri=True)
        else:
            conn = sqlite3.connect(self.db_path)
        conn.execute("PRAGMA foreign_keys = ON")
        return conn

    def _post(self, url, payload):
        response = self.session.post(url, json=payload, timeout=self.timeout)
        response.raise_for_status()
        return response.json()

    def _get(self, url):
        response = self.session.get(url, timeout=self.timeout)
        response.raise_for_status()
        return response.json()

    def get_ontology(self, refresh=False):
        """Fetch tissue/cell/gene vocabularies from CELLxGENE and persist to SQLite."""
        if self.read_only:
            raise RuntimeError(
                "cannot fetch or refresh the ontology through a read-only client"
            )
        with closing(self._connect()) as conn:
            stored = self._get_meta(conn, "organism")
            if not refresh:
                if stored and stored != self.organism:
                    raise ValueError(
                        f"Database {self.db_path} holds ontology for organism {stored}, "
                        f"but client was configured for {self.organism}. "
                        "Use a different db_path or call get_ontology(refresh=True)."
                    )
                counts = self._counts(conn)
                if all(counts.values()) and stored == self.organism:
                    logging.info(
                        "Ontology already populated %(tissues)d tissues, %(cells)d cell types, %(genes)d genes; skipping fetch.",
                        counts,
                    )
                    return counts

            logging.info("Fetching ontology from CELLxGENE...")
            filters = self._post(
                FILTERS_URL, {"filter": {"organism_ontology_term_id": self.organism}}
            )
            dims = filters.get("filter_dims", {})
            tissues = [
                (k, v) for d in dims.get("tissue_terms", []) for k, v in d.items()
            ]
            cells = [
                (k, v) for d in dims.get("cell_type_terms", []) for k, v in d.items()
            ]

            primary = self._get(PRIMARY_FILTER_URL)
            genes = [
                (k, v)
                for d in primary.get("gene_terms", {}).get(self.organism, [])
                for k, v in d.items()
            ]

            conn.execute("DELETE FROM tissue")
            conn.execute("DELETE FROM cell")
            conn.execute("DELETE FROM gene")
            conn.execute("DELETE FROM marker")
            conn.execute("DELETE FROM expression")
            conn.executemany(
                "INSERT OR REPLACE INTO tissue(id, name) VALUES (?, ?)", tissues
            )

            conn.executemany(
                "INSERT OR REPLACE INTO cell(id, name) VALUES (?, ?)", cells
            )
            conn.executemany(
                "INSERT OR REPLACE INTO gene(id, name) VALUES (?, ?)", genes
            )
            conn.execute(
                "INSERT OR REPLACE INTO meta(key, value) VALUES (?, ?)",
                ("organism", self.organism),
            )
            if primary.get("snapshot_id") is not None:
                conn.execute(
                    "INSERT OR REPLACE INTO meta(key, value) VALUES (?, ?)",
                    ("snapshot_id", str(primary["snapshot_id"])),
                )
            conn.commit()

            counts = self._counts(conn)
            logging.info(
                "Stored %(tissues)d tissues, %(cells)d cell types, %(genes)d genes.",
                counts,
            )
            return counts

    @staticmethod
    def _counts(conn):
        def n(table):
            return conn.execute(f"SELECT COUNT(*) FROM {table}").fetchone()[0]

        return {"tissues": n("tissue"), "cells": n("cell"), "genes": n("gene")}

    @staticmethod
    def _get_meta(conn, key):
        row = conn.execute("SELECT value FROM meta WHERE key = ?", (key,)).fetchone()
        return row[0] if row else None

    def snapshot_id(self, conn=None):
        """Return the CELLxGENE snapshot id the cached ontology was built from."""
        if conn is None:
            with closing(self._connect()) as own:
                return self._get_meta(own, "snapshot_id")
        return self._get_meta(conn, "snapshot_id")

    def cached_genes(self, gene_ids):
        """Subset of ``gene_ids`` with expression rows at the cached snapshot."""
        ids = list(dict.fromkeys(gene_ids))
        if not ids:
            return set()
        with closing(self._connect()) as conn:
            snapshot = self._get_meta(conn, "snapshot_id")
            placeholders = ",".join("?" * len(ids))
            sql = f"SELECT DISTINCT gene_id FROM expression WHERE gene_id IN ({placeholders})"
            params = list(ids)
            if snapshot is not None:
                sql += " AND snapshot_id = ?"
                params.append(snapshot)
            return {row[0] for row in conn.execute(sql, params)}

    def id_for(self, table, name):
        with closing(self._connect()) as conn:
            row = conn.execute(
                f"SELECT id FROM {table} WHERE name = ? COLLATE NOCASE", (name,)
            ).fetchone()
        return row[0] if row else None

    def name_for(self, table, term_id):
        with closing(self._connect()) as conn:
            row = conn.execute(
                f"SELECT name FROM {table} WHERE id = ?", (term_id,)
            ).fetchone()
        return row[0] if row else None

    def gene_to_ensembl(self, symbol):
        return self.id_for("gene", symbol)

    def resolve_gene(self, symbol):
        """Resolve a symbol, alias or previous symbol to ``(ensembl_id, matched_symbol)``.

        Exact symbols win, so alias handling never changes an existing hit.
        Otherwise the HGNC index is consulted and a candidate is accepted only
        when it is in the cached vocabulary and the alias is unambiguous.
        ``matched_symbol`` is the canonical symbol when a synonym was used.
        """
        text = (symbol or "").strip()
        if not text:
            return None, None
        if text.upper().startswith("ENSG"):
            term_id = text.upper()
            return (term_id if self.name_for("gene", term_id) else None), None
        ensembl = self.id_for("gene", text)
        if ensembl:
            return ensembl, None
        candidates = [
            gene_id
            for gene_id in _aliases(str(ALIASES_PATH)).get(text.upper(), ())
            if self.name_for("gene", gene_id)
        ]
        if len(candidates) == 1:
            return candidates[0], self.name_for("gene", candidates[0])
        return None, None

    def ensembl_to_gene(self, ensembl_id):
        return self.name_for("gene", ensembl_id)

    def find(self, table, text):
        """Case-insensitive substring search over a vocabulary table, ordered by name."""
        with closing(self._connect()) as conn:
            return conn.execute(
                f"SELECT id, name FROM {table} WHERE name LIKE ? ORDER BY name",
                (f"%{text}%",),
            ).fetchall()

    def is_leaf(self, cell_id):
        """True when no other cell type in this snapshot is a descendant of ``cell_id``.

        Mirrors the API's rollup semantics: ancestors carry subtree-level aggregates, so only
        leaves represent a single cell type's own proportion. Descendants are checked through
        the full ancestor closure rather than direct children, because an intermediate term is
        often absent from the snapshot while its grandchildren are present.
        """
        return cell_id not in self._non_leaf_ids()

    def ancestors(self, cell_id):
        """Ancestors of a cell type, ordered root first (``cell`` -> direct parent)."""
        return _ancestors_root_first(cell_id)

    def children(self, cell_id):
        """Direct ontology children, including terms absent from this snapshot."""
        return _children(cell_id)

    def label(self, term_id):
        """Display name for an ontology term, falling back to the ontology package."""
        name = self.name_for("cell", term_id)
        if name:
            return name
        try:
            return _ontology.get_term_label(term_id)
        except (ValueError, KeyError):
            return term_id

    def lineage_path(self, cell_id):
        """One canonical root->cell path, following the first parent at each step.

        The ontology is a DAG, so ``ancestors`` returns every reachable term and
        cannot be used as an ordered ladder. This walks a single chain instead.
        """
        path = [cell_id]
        seen = {cell_id}
        node = cell_id
        while True:
            parents = _parents(node)
            if not parents:
                break
            node = parents[0]
            if node in seen:
                break
            seen.add(node)
            path.append(node)
        return tuple(reversed(path))

    def leaves(self, cell_ids=None):
        """Filter a collection of cell types down to the leaf terms of the snapshot."""
        non_leaves = self._non_leaf_ids()
        if cell_ids is None:
            cell_ids = self._known_ids()["cell"]
        return [c for c in cell_ids if c not in non_leaves]

    def tissue_leaves(self, tissue_id):
        """Cell types observed in a tissue that the tissue's data does not further subdivide.

        A vocabulary leaf is not enough: a term can have descendants that no dataset in this
        tissue observes, in which case the term itself carries the tissue's data. Restricting
        candidates to this set keeps a ground-truth parent term reachable.
        """
        cached = self._tissue_leaves.get(tissue_id)
        if cached is not None:
            return cached
        with closing(self._connect()) as conn:
            snapshot = self.snapshot_id(conn)
            sql = "SELECT DISTINCT cell_id FROM expression WHERE tissue_id = ?"
            params: list = [tissue_id]
            if snapshot is not None:
                sql += " AND snapshot_id = ?"
                params.append(snapshot)
            present = {row[0] for row in conn.execute(sql, params)}
        subdivided: set[str] = set()
        for cell in present:
            subdivided.update(_ancestors(cell))
        leaves = sorted(c for c in present if c not in subdivided)
        self._tissue_leaves[tissue_id] = leaves
        return leaves

    def _non_leaf_ids(self) -> set[str]:
        """Every known cell type that has at least one known descendant."""
        if self._non_leaves is None:
            ancestors: set[str] = set()
            for cell in self._known_ids()["cell"]:
                ancestors.update(_ancestors(cell))
            self._non_leaves = ancestors
        return self._non_leaves

    def get_markers(
        self, tissue_id, cell_id, n_markers=FULL_MARKERS, test="ttest"
    ) -> list[Marker]:
        """Fetch marker genes for a (tissue, cell type) pair, validate and cache them in SQLite.

        The cache only ever holds full-length lists, so a request for fewer markers bypasses it
        instead of risking a truncated hit.
        """
        cacheable = n_markers == FULL_MARKERS and test == "ttest"
        if cacheable:
            cached = self._cached_markers(tissue_id, cell_id)
            if cached is not None:
                return cached
        if self.read_only:
            logging.info(
                "read-only cache: no marker list for %s in %s", cell_id, tissue_id
            )
            return []

        payload = {
            "tissue": tissue_id,
            "celltype": cell_id,
            "n_markers": n_markers,
            "organism": self.organism,
            "test": test,
        }
        parsed = MarkerList.model_validate(self._post(MARKERS_URL, payload))
        markers = parsed.marker_genes
        if cacheable:
            with closing(self._connect()) as conn:
                current = self.snapshot_id(conn)
                snapshot = parsed.snapshot_id or current
                if snapshot is None or (current is not None and snapshot != current):
                    logging.warning(
                        "Marker snapshot %s differs from cached ontology snapshot %s; "
                        "returning markers without caching.",
                        snapshot,
                        current,
                    )
                    return markers
                conn.execute(
                    "DELETE FROM marker WHERE tissue_id = ? AND cell_id = ?",
                    (tissue_id, cell_id),
                )
                conn.executemany(
                    "INSERT OR REPLACE INTO marker(tissue_id, cell_id, gene_id, marker_score, specificity, snapshot_id) "
                    "VALUES (?, ?, ?, ?, ?, ?)",
                    [
                        (
                            tissue_id,
                            cell_id,
                            m.gene_ontology_term_id,
                            m.marker_score,
                            m.specificity,
                            snapshot,
                        )
                        for m in markers
                    ],
                )
                conn.commit()
        return markers

    def _cached_markers(self, tissue_id, cell_id) -> list[Marker] | None:
        with closing(self._connect()) as conn:
            current = self.snapshot_id(conn)
            if current is None:
                return None
            rows = conn.execute(
                "SELECT gene_id, marker_score, specificity, snapshot_id FROM marker "
                "WHERE tissue_id = ? AND cell_id = ? ORDER BY marker_score DESC",
                (tissue_id, cell_id),
            ).fetchall()
        if not rows or any(r[3] != current for r in rows):
            return None
        return [
            Marker(gene_ontology_term_id=r[0], marker_score=r[1], specificity=r[2])
            for r in rows
        ]

    def get_expression(self, gene_ids, is_rollup=True) -> ExpressionSummary:
        """Return the expression summary for a batch of Ensembl gene ids.

        Served from the SQLite cache when available; otherwise fetched, sanitized to the
        stored shape, and persisted. Both paths return identical structures.
        """
        gene_ids = list(gene_ids)
        cached = self._cached_expression(gene_ids, is_rollup)
        if cached is not None:
            return cached
        if self.read_only:
            raise RuntimeError(
                "read-only cache miss for "
                + ", ".join(gene_ids)
                + "; the serving cache must be pre-fetched"
            )

        payload = {
            "filter": {
                "dataset_ids": [],
                "development_stage_ontology_term_ids": [],
                "disease_ontology_term_ids": [],
                "gene_ontology_term_ids": gene_ids,
                "organism_ontology_term_id": self.organism,
                "self_reported_ethnicity_ontology_term_ids": [],
                "sex_ontology_term_ids": [],
                "publication_citations": [],
            },
            "is_rollup": is_rollup,
        }
        fetched = ExpressionSummary.model_validate(self._post(QUERY_URL, payload))
        self._observe_cell_types(fetched)

        with closing(self._connect()) as conn:
            current = self.snapshot_id(conn)
            snapshot = fetched.snapshot_id or current
            if snapshot is None:
                logging.warning(
                    "expression response has no snapshot id and the cache has none; "
                    "returning sanitized rows without caching."
                )
                return self._sanitize(fetched)
            if current is not None and snapshot != current:
                logging.warning(
                    "Expression snapshot %s differs from cached ontology snapshot %s; "
                    "returning sanitized rows without caching.",
                    snapshot,
                    current,
                )
                return self._sanitize(fetched)

            rows = self._expression_rows(fetched, snapshot)
            if rows:
                # Rows are keyed without the snapshot, so combinations absent
                # from the new response would otherwise keep the old id and
                # make this gene set permanently un-cacheable.
                placeholders = ",".join("?" * len(gene_ids))
                conn.execute(
                    f"DELETE FROM expression WHERE gene_id IN ({placeholders}) "
                    "AND snapshot_id <> ?",
                    (*gene_ids, snapshot),
                )
                conn.executemany(
                    "INSERT OR REPLACE INTO expression(gene_id, tissue_id, cell_id, me, n, pc, tpc, snapshot_id) "
                    "VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                    rows,
                )
                conn.commit()

        return self._cached_expression(gene_ids, is_rollup) or self._sanitize(fetched)

    def _sanitize(self, summary: ExpressionSummary) -> ExpressionSummary:
        """Reduce an API summary to the rows the cache can represent."""
        return ExpressionSummary(
            expression_summary=self._summary_from_rows(
                self._expression_rows(summary, summary.snapshot_id)
            ),
            term_id_labels=summary.term_id_labels,
            snapshot_id=summary.snapshot_id,
        )

    @staticmethod
    def _summary_from_rows(rows) -> dict[str, dict[str, dict[str, AggregatedCell]]]:
        """Rebuild the nested summary dict from (gene, tissue, cell, me, n, pc, tpc, ...) rows."""
        summary: dict[str, dict[str, dict[str, AggregatedCell]]] = {}
        for row in rows:
            gene, tissue, cell, me, n, pc, tpc = row[:7]
            summary.setdefault(gene, {}).setdefault(tissue, {})[cell] = AggregatedCell(
                aggregated=ExpressionMetric(me=me, n=n, pc=pc, tpc=tpc)
            )
        return summary

    def _cached_expression(self, gene_ids, is_rollup) -> ExpressionSummary | None:
        """Rebuild an ExpressionSummary from the cache when every gene is present at this snapshot."""
        if not is_rollup or not gene_ids:
            return None
        with closing(self._connect()) as conn:
            current = self.snapshot_id(conn)
            if current is None:
                return None
            placeholders = ",".join("?" * len(gene_ids))
            rows = conn.execute(
                "SELECT gene_id, tissue_id, cell_id, me, n, pc, tpc, snapshot_id FROM expression "
                f"WHERE gene_id IN ({placeholders})",
                gene_ids,
            ).fetchall()

        if not rows or any(r[7] != current for r in rows):
            return None
        if {r[0] for r in rows} != set(gene_ids):
            return None

        return ExpressionSummary(
            expression_summary=self._summary_from_rows(rows), snapshot_id=current
        )

    def _observe_cell_types(self, summary: ExpressionSummary) -> None:
        """Persist cell types the /query rollup observed but /filters never listed."""
        observed = summary.cell_labels()
        if not observed:
            return
        with closing(self._connect()) as conn:
            conn.executemany(
                "INSERT OR IGNORE INTO cell(id, name) VALUES (?, ?)",
                list(observed.items()),
            )
            conn.commit()
        self._non_leaves = None
        self._tissue_leaves.clear()

    def _expression_rows(self, summary: ExpressionSummary, snapshot) -> list[tuple]:
        """Flatten the summary into FK-valid expression rows.

        tissue_stats rows are dropped because they are tissue-level rollups, not cell types.
        """
        known = self._known_ids()
        rows = []
        dropped = 0
        for row in summary.to_rows():
            if (
                row.cell == TISSUE_STATS
                or row.gene not in known["gene"]
                or row.tissue not in known["tissue"]
                or row.cell not in known["cell"]
            ):
                dropped += 1
                continue
            rows.append(
                (
                    row.gene,
                    row.tissue,
                    row.cell,
                    row.expression,
                    row.cell_count,
                    row.cell_percentage,
                    row.tissue_composition,
                    snapshot,
                )
            )
        if dropped:
            logging.info(
                "Dropped %d expression rows (tissue_stats rollups or terms absent from the ontology).",
                dropped,
            )
        return rows

    def _ids(self, table):
        with closing(self._connect()) as conn:
            return conn.execute(f"SELECT id FROM {table}").fetchall()

    def _known_ids(self) -> dict[str, set[str]]:
        """Ids present in the vocabulary tables, used to drop FK-invalid rows before insert."""
        return {
            "gene": {r[0] for r in self._ids("gene")},
            "tissue": {r[0] for r in self._ids("tissue")},
            "cell": {r[0] for r in self._ids("cell")},
        }
