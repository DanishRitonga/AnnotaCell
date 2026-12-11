"""Result types for the prediction pipeline."""

from pydantic import BaseModel, ConfigDict, Field


class GeneEvidence(BaseModel):
    model_config = ConfigDict(extra="ignore")

    gene_id: str
    gene_symbol: str | None = None
    in_markers: bool | None = None
    marker_score: float | None = None
    specificity: float | None = None
    rank: int | None = None


class Verification(BaseModel):
    """Stage-two evidence for one predicted cell type.

    ``coverage`` is None when the API returned no marker list at all: absence of
    a marker list is not evidence against the prediction.

    ``enrichment`` normalizes the overlap against the random null: observed
    matches divided by the matches expected if ``k`` genes were drawn at random
    from every gene expressible in the tissue. Unlike ``coverage`` it is
    comparable across input sizes. ``p_value`` is the exact hypergeometric tail
    P(X >= matched) under that same null.
    """

    model_config = ConfigDict(extra="ignore")

    coverage: float | None = None
    matched: int = 0
    total: int = 0
    verified: bool = False
    enrichment: float | None = None
    p_value: float | None = None
    evidence: list[GeneEvidence] = Field(default_factory=list)


class Prediction(BaseModel):
    model_config = ConfigDict(extra="ignore")

    cell_id: str
    cell_name: str | None = None
    score: float
    pc_wilson: float
    me_norm: float
    vote_frac: float
    pc_rel: float = 0.0
    pc_rank: float = 0.0
    me_rel: float = 0.0
    me_rank: float = 0.0
    pc_unif: float = 0.0
    me_unif: float = 0.0
    pc_weak: float = 0.0
    me_weak: float = 0.0
    n_present: int
    eligible: bool
    rank: int
    verification: Verification | None = None


class Confidence(BaseModel):
    """Label-free signals for how trustworthy the top answer is.

    ``margin`` is the raw top1-top2 gap on the linear model score (not a
    probability: the scale is the artifact's weights); the calibrated set is the
    interpretable signal. ``n_present_ratio`` is how much of the input the
    winner actually expressed; ``vote_frac`` the winner's share of
    confidently-expressed genes.
    """

    model_config = ConfigDict(extra="ignore")

    margin: float
    n_present_ratio: float
    vote_frac: float


class AlternativeLineage(BaseModel):
    """A top-ranked prediction outside the winner's subtree.

    Populated in rank order; the presence of a high-scoring alternative is the
    signature of a mixed cluster, and ``lca_depth`` says how deep the two
    lineages diverge (0 = they only share the root).
    """

    model_config = ConfigDict(extra="ignore")

    cell_id: str
    cell_name: str | None = None
    score: float
    rank: int
    lca_id: str | None = None
    lca_name: str | None = None
    lca_depth: int | None = None


class LineagePrediction(BaseModel):
    """One rung of the predicted ontology chain, root first.

    ``support`` is the summed leaf score beneath the term; ``rival`` is the
    strongest sibling at the same level; ``margin`` is the difference.
    """

    model_config = ConfigDict(extra="ignore")

    cell_id: str
    cell_name: str | None = None
    depth: int
    support: float
    rival: float
    margin: float
    is_leaf: bool = False


class PredictionResult(BaseModel):
    model_config = ConfigDict(extra="ignore")

    tissue_id: str
    tissue_name: str | None = None
    input_symbols: list[str] = Field(default_factory=list)
    input_genes: list[str] = Field(default_factory=list)
    missing_genes: list[str] = Field(default_factory=list)
    uncached_genes: list[str] = Field(default_factory=list)
    synonym_genes: dict[str, str] = Field(default_factory=dict)
    snapshot_id: str | None = None
    min_present: int = 0
    n_candidates: int = 0
    n_eligible: int = 0
    gate_relaxed: bool = False
    lineage: list[LineagePrediction] = Field(default_factory=list)
    alternatives: list[AlternativeLineage] = Field(default_factory=list)
    confidence: Confidence | None = None
    predictions: list[Prediction] = Field(default_factory=list)
    set_cell_ids: list[str] = Field(default_factory=list)
    set_node_id: str | None = None
    set_node_name: str | None = None
    set_coverage: float | None = None
