"""Response bodies of the dashboard API (kcal/mol for every enthalpy)."""

from __future__ import annotations

from typing import Literal

from pydantic import BaseModel, Field, FiniteFloat, model_validator

BLANK_LABEL = "unset"
"""Count key for empty cells, so a blank flag is visible, not dropped."""


class Health(BaseModel):
    status: str
    can_dispatch: bool


class TrainingProgress(BaseModel):
    """Molecules of the training queue per stage; ``total`` is the denominator."""

    total: int
    ok: int
    pending: int
    rerun: int
    running: int
    reserved: int
    skipped: int


class StoreProgress(BaseModel):
    path: str
    exists: bool
    molecules: int
    runs: int
    calculations: int
    states: dict[str, int]


class DatasetProgress(BaseModel):
    queue: TrainingProgress
    semi_imperium: StoreProgress


class ExperimentalSummary(BaseModel):
    path: str
    rows: int
    by_source: dict[str, int]
    by_source_family: dict[str, int]
    flags: dict[str, int]
    uncertainty_kind: dict[str, int]


class ErrorStats(BaseModel):
    n: int
    mae: float | None
    bias: float | None
    rmse: float | None


class ComparisonPoint(BaseModel):
    exp_id: str
    mol_id: str
    smiles: str
    nheavy: int
    source: str
    H298_exp: float
    uncertainty: float | None
    H298_cbs: float
    cbs_minus_exp: float
    conflict_flag: bool
    low_priority_only: bool
    validation_only: bool


class ExperimentalComparison(BaseModel):
    path: str
    units: str
    stats: ErrorStats
    points: list[ComparisonPoint]


# ------------------------------------------------------- dataset profiles


class HistogramBin(BaseModel):
    start: float
    end: float
    count: int


class Histogram(BaseModel):
    """Fixed-width bins over the central 99% of a numeric column.

    Values outside ``[bins[0].start, bins[-1].end]`` are counted in
    ``below``/``above`` instead of stretching the axis, so the chart stays
    readable and no row silently disappears.
    """

    column: str
    label: str
    unit: str
    n: int
    below: int
    above: int
    mean: float | None
    median: float | None
    p05: float | None
    p95: float | None
    minimum: float | None
    maximum: float | None
    bins: list[HistogramBin]


class SizeStats(BaseModel):
    """Error column summarised per number of heavy atoms."""

    nheavy: int
    n: int
    mean: float
    mean_abs: float


class ProfilePair(BaseModel):
    id: str
    x: float
    y: float
    nheavy: int | None


class DatasetProfile(BaseModel):
    key: str
    title: str
    path: str
    rows: int
    unique_smiles: int | None
    nheavy: dict[str, int]
    composition: dict[str, int]
    categories: dict[str, dict[str, int]]
    histograms: list[Histogram]
    by_nheavy: list[SizeStats]
    pairs: list[ProfilePair]
    pairs_total: int
    missing_columns: list[str]
    manifest: dict[str, object] | None


class TablePage(BaseModel):
    key: str
    columns: list[str]
    total: int
    matched: int
    offset: int
    limit: int
    rows: list[dict[str, str | float | int | bool | None]]


# ------------------------------------------------------------------ training


class TrainingJob(BaseModel):
    state: str
    pid: int | None
    started_at: str | None
    heartbeat_at: str | None
    finished_at: str | None
    workers: int
    limit: int | None
    done: int
    failed: int
    message: str
    stop_requested: bool


class TrainingFailure(BaseModel):
    mol_id: str
    reason: str
    at: str


class TrainingInFlight(BaseModel):
    mol_id: str
    smiles: str
    nheavy: int
    started_at: str | None
    cell_id: str | None = None


class TrainingCompleted(BaseModel):
    mol_id: str
    smiles: str
    h298_pm7: float
    delta_kcal_mol: float | None
    elapsed_s: float | None
    conformers_evaluated: int | None
    finished_at: str


class TrainingActivity(BaseModel):
    """What the workers compute now and the latest accepted molecules."""

    in_flight: list[TrainingInFlight]
    recent: list[TrainingCompleted]
    mean_elapsed_s: float | None


class TrainingStatus(BaseModel):
    progress: TrainingProgress
    job: TrainingJob
    geometries: int
    failures: list[TrainingFailure]
    activity: TrainingActivity
    cpu_count: int


class TrainingStartRequest(BaseModel):
    workers: int = Field(3, ge=1, le=8)
    crest_threads: int = Field(4, ge=1, le=64)
    limit: int | None = Field(None, ge=1)


# --------------------------------------------------------------------- cells
# Bodies of the cell API (``grimperium.webapi.cells``), called by the cells.


class CellRegisterRequest(BaseModel):
    host: str = Field(min_length=1, max_length=255)
    cores: int = Field(ge=1, le=1024)
    workers: int = Field(ge=1, le=256)
    crest_threads: int = Field(ge=1, le=256)
    #: ``probe_programs`` output on the cell (version, sha256, path per program).
    program_versions: dict[str, str]
    protocol_signature: str
    #: The reserve the cell still has on disk, kept at the central. ``None``:
    #: a cell without a reserve, everything it held goes back to the queue.
    keep_attempt_ids: list[str] | None = Field(default=None, max_length=1024)


class CellRegisterResponse(BaseModel):
    cell_id: str
    name: str
    admission: str
    #: Molecules the cell held before this registration, back in the queue.
    released: list[str]
    lease_s: float
    #: How often the cell should send a heartbeat (well under 90 s).
    heartbeat_s: float
    #: Molecules the cell should keep, those computing included.
    reserve_size: int


class CellClaimRequest(BaseModel):
    count: int = Field(ge=1, le=1024)
    #: Claim for the reserve; without it, only for the free workers.
    reserve: bool = False


class CellMolecule(BaseModel):
    attempt_id: str
    mol_id: str
    smiles: str
    charge: int
    multiplicity: int
    nheavy: int


class CellClaimResponse(BaseModel):
    molecules: list[CellMolecule]
    lease_s: float


class CellHeartbeatRequest(BaseModel):
    #: What the cell computes now.
    attempt_ids: list[str] = Field(default_factory=list, max_length=256)
    #: What waits in its reserve; only checked against what it still holds.
    reserved_ids: list[str] = Field(default_factory=list, max_length=1024)


class CellHeartbeatResponse(BaseModel):
    renewed: int
    #: Attempts the cell reported that it no longer holds (released or settled).
    not_held: list[str]


class CellGeometry(BaseModel):
    """A protocol-2 result, as ``WorkerResult`` holds it on the cell."""

    mol_id: str
    smiles: str
    signature: str
    calculation_id: str
    conformer_index: int | None
    elements: list[str] = Field(min_length=1)
    coordinates: list[tuple[FiniteFloat, FiniteFloat, FiniteFloat]]
    hof_kcal_mol: FiniteFloat
    lowest_frequency_cm1: FiniteFloat | None
    conformers_evaluated: int = Field(ge=0)
    elapsed_s: FiniteFloat = Field(ge=0)

    @model_validator(mode="after")
    def _one_position_per_atom(self) -> CellGeometry:
        if len(self.elements) != len(self.coordinates):
            raise ValueError(
                f"{len(self.elements)} elementos e {len(self.coordinates)} posições"
            )
        return self


class CellResultRequest(BaseModel):
    """Exactly one of ``result`` (success) or ``failure`` (reason)."""

    attempt_id: str
    result: CellGeometry | None = None
    failure: str | None = Field(None, min_length=1, max_length=2000)

    @model_validator(mode="after")
    def _exactly_one(self) -> CellResultRequest:
        if (self.result is None) == (self.failure is None):
            raise ValueError("envie result ou failure, um dos dois")
        return self


class CellResultResponse(BaseModel):
    outcome: str


# Dashboard side of the cells (``grimperium.webapi.app``, local only).


class CellSummary(BaseModel):
    cell_id: str
    name: str
    #: online · late · silent · never_seen · version_mismatch · blocked · revoked
    state: str
    admission: str
    #: Admission test progress while pending, or why it blocked the cell.
    admission_note: str | None
    host: str | None
    cores: int | None
    workers: int | None
    crest_threads: int | None
    program_versions: dict[str, str]
    refusal: str | None
    created_at: str
    registered_at: str | None
    last_seen_at: str | None
    revoked_at: str | None
    #: Molecules reserved to this cell right now.
    held: int
    #: Of ``held``, those waiting in the reserve (not computing).
    reserved: int = 0


class CellNameRequest(BaseModel):
    name: str = Field(min_length=1, max_length=80, pattern=r"\S")


class CellCreated(BaseModel):
    cell: CellSummary
    #: Shown only in this response; the central keeps just its hash.
    token: str


class CellReleased(BaseModel):
    released: list[str]


class CellPackageRequest(BaseModel):
    #: What the cell calls: the cell API on the central's Tailscale address.
    central_url: str = Field(
        min_length=8, max_length=200, pattern=r"^https?://[^\s/]+(:\d+)?/?$"
    )


class CellPackageDefaults(BaseModel):
    #: Suggested ``central_url`` (``""`` when the central's address is unknown).
    central_url: str


class CellAdmissionRequest(BaseModel):
    admission: Literal["pending", "passed", "blocked"]


ModelName = Literal["krr", "xgb", "ensemble"]


class ModelRunRequest(BaseModel):
    models: list[ModelName] = Field(min_length=1)
    #: KRR share of the ensemble; the XGBoost share is the rest.
    w_krr: float = Field(default=0.5, gt=0, lt=1)

    @model_validator(mode="after")
    def _distinct_models(self) -> ModelRunRequest:
        if len(set(self.models)) != len(self.models):
            raise ValueError("models repetidos")
        return self


class ModelMetrics(BaseModel):
    rmse: float
    mae: float
    r2: float
    max_error: float
    mape: float | None = None


class ModelGateCheck(BaseModel):
    metric: str
    limit: float
    ok: bool


class ModelGate(BaseModel):
    passed: bool
    checks: list[ModelGateCheck]


class ModelResult(BaseModel):
    model: ModelName
    w_krr: float
    w_xgb: float
    train: ModelMetrics
    test: ModelMetrics
    gate: ModelGate
    artifact: str


class ModelRunDataset(BaseModel):
    n_total: int
    n_train: int
    n_test: int
    signature: str
    other_signatures: int
    feature_schema_id: str
    n_features: int
    nheavy_min: int
    nheavy_max: int
    descriptors_failed_now: int


class ModelRunRecipe(BaseModel):
    models: list[ModelName]
    w_krr: float


class ModelRun(BaseModel):
    id: str
    state: Literal["queued", "running", "finished", "failed", "cancelled", "stale"]
    phase: str
    message: str
    created_at: str
    finished_at: str | None
    request: ModelRunRecipe
    dataset: ModelRunDataset | None
    baseline_pm7: ModelMetrics | None
    results: list[ModelResult]


class ModelReadiness(BaseModel):
    finished: int
    usable: int
    descriptors_ready: int
    descriptors_failed: int
    other_signatures: int
    signature: str | None
    train: int
    test: int
    nheavy_min: int | None
    nheavy_max: int | None
    min_molecules: int
    #: Largest molecules of the reference: below it the model extrapolates.
    domain_nheavy_max: int
    can_train: bool


class ModelOverview(BaseModel):
    readiness: ModelReadiness
    runs: list[ModelRun]


class ModelTestPoint(BaseModel):
    mol_id: str
    smiles: str
    nheavy: int
    cbs: float
    pm7: float
    predicted: float


class ModelSizeError(BaseModel):
    nheavy: int
    n: int
    mean: float
    mean_abs: float


class ModelDetail(BaseModel):
    points: list[ModelTestPoint]
    by_nheavy: list[ModelSizeError]


class ModelRunDetails(BaseModel):
    run: ModelRun
    details: dict[ModelName, ModelDetail]


# ---------------------------------------------------------------- prediction


class ResolveRequest(BaseModel):
    value: str = Field(min_length=1, max_length=300)
    kind: Literal["name", "smiles"] = "name"


class ResolvedMolecule(BaseModel):
    smiles: str
    name: str | None
    charge: int
    multiplicity: int
    cid: int | None


class ResolveResponse(BaseModel):
    """``resolved`` carries ``molecule``; ``ambiguous`` lists ``candidates``."""

    status: Literal["resolved", "ambiguous", "unresolved", "invalid"]
    message: str | None
    molecule: ResolvedMolecule | None
    candidates: list[ResolvedMolecule]


class PredictionRequest(BaseModel):
    smiles: str = Field(min_length=1, max_length=500)
    name: str | None = Field(default=None, max_length=300)
    charge: int = 0
    multiplicity: int = Field(default=1, ge=1)
    model_run_id: str
    model: ModelName
    recalculate: bool = False
    """Run protocol 2 even when the training queue already has the PM7."""
    batch: str | None = None
    """Set by the API for predictions queued together; groups the report."""


class PredictionBatchItem(BaseModel):
    smiles: str = Field(min_length=1, max_length=500)
    name: str | None = Field(default=None, max_length=300)
    charge: int | None = None
    """``None``: the formal charge of the SMILES."""
    multiplicity: int = Field(default=1, ge=1)
    recalculate: bool = False


class PredictionBatchRequest(BaseModel):
    """Many molecules for one model, queued in this order."""

    items: list[PredictionBatchItem] = Field(min_length=1, max_length=200)
    model_run_id: str
    model: ModelName


class DiagnoseRequest(BaseModel):
    """Lines of a pasted list or uploaded file, as typed."""

    lines: list[str] = Field(min_length=1, max_length=201)


class DiagnosedMolecule(ResolvedMolecule):
    mol_id: str | None
    """The molecule's id in the training queue, if it is there."""
    h298_pm7: float | None
    """PM7 already computed under the current protocol; ``None``: must run."""
    pm7_origin: Literal["fila", "previsao"] | None = None
    """Training queue or an earlier prediction; ``None`` with no PM7."""


class DiagnosedLine(BaseModel):
    line: int
    text: str
    status: Literal["resolved", "ambiguous", "unresolved", "invalid"]
    message: str | None
    molecule: DiagnosedMolecule | None
    candidates: list[DiagnosedMolecule]


class PredictionResult(BaseModel):
    source: Literal["fila", "calculado", "previsao"]
    """Where the PM7 came from: training queue, run now, or an earlier prediction."""
    reused_from: str | None = None
    """Id of the earlier prediction whose protocol 2 result was reused."""
    h298_pm7: FiniteFloat
    delta: FiniteFloat
    h298_predicted: FiniteFloat
    nheavy: int
    mol_id: str | None
    h298_cbs: float | None
    in_training: bool
    out_of_range: bool
    descriptors_missing: bool
    # Filled by the API on read from experimental.csv, not by the worker, so
    # predictions made before the experimental table changed show it too.
    h298_exp: float | None = None
    exp_source: str | None = None
    exp_conflict: bool = False


class Prediction(BaseModel):
    id: str
    state: Literal["queued", "running", "finished", "failed", "cancelled", "stale"]
    phase: str
    message: str
    created_at: str
    finished_at: str | None
    request: PredictionRequest
    result: PredictionResult | None
