"""The training queue: which molecules to compute and how each one stands.

The queue is seeded from ``cbs_referencia.csv`` (read only) and lives in the
``training_queue`` table of the training database, so the CSV never changes.
One molecule per ``MolecularIdentity`` (canonical SMILES, charge,
multiplicity), the same identity the worker computes: among the rows that
share it the reference conformer wins (lowest ``conformer_rank_by_h298``,
which is the lowest H298); ties fall back to the lowest ``H298_cbs`` and then
to ``mol_id``. Two spellings of one species would otherwise share the CREST
directory and the ``calculation_id`` of the worker, and protocol 2 (which
starts from the SMILES) gives both the same PM7 value against different CBS
references.

Every consumer (the local routine as cell ``central``, later the remote
cells through the central API) takes molecules with ``claim`` and reports
them by ``attempt_id``; workers never touch the database.
"""

from __future__ import annotations

import json
import math
import sqlite3
from collections.abc import Collection, Iterator
from contextlib import closing, contextmanager
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from importlib import import_module
from pathlib import Path
from typing import Any

import pandas as pd

from semi_imperium.domain.identity import MolecularIdentity
from semi_imperium.training.db import connect
from semi_imperium.training.geometry_store import GeometryRecord, insert_geometry

#: Columns read from the CBS CSV (``xyz`` and the heat-capacity fits are skipped).
CBS_COLUMNS = (
    "mol_id",
    "smiles",
    "charge",
    "multiplicity",
    "nheavy",
    "H298_cbs",
    "conformer_rank_by_h298",
)

PENDING = "pending"
RUNNING = "running"
RESERVED = "reserved"
OK = "ok"
RERUN = "rerun"
SKIP = "skip"

#: Rows still to compute. ``reserved`` ones wait in a cell's reserve and
#: ``running`` ones are computing; both belong to that cell and only return to
#: the queue through ``TrainingQueue.release``.
QUEUE_STATUSES = (PENDING, RERUN, RESERVED, RUNNING)


#: The cell that runs on the central machine itself (the local routine).
CENTRAL_CELL = "central"

#: How far ahead a claim or renewal pushes ``lease_until``. Informative only:
#: nothing returns a molecule when its lease lapses (decision of 2026-10-20);
#: the dashboard uses it to tell a quiet cell from a working one.
DEFAULT_LEASE_S = 300.0

#: Molecules a remote cell keeps to itself, those computing included, so it
#: goes on working while the central is down (decision of 2026-11-01: one
#: outage left a cell idle for 6 days). Topped up as each one finishes.
CELL_RESERVE = 1000


#: Outcomes of reporting a result for an attempt (besides ``rerun``/``skip``).
ACCEPTED = "accepted"
DUPLICATE = "duplicate"
DISCARDED = "discarded"
_FINAL_OUTCOMES = (ACCEPTED, "failed", DISCARDED)


class CbsReadError(ValueError):
    """The CBS CSV cannot be read as the queue expects."""


@dataclass(frozen=True)
class QueuedMolecule:
    """One molecule waiting for protocol 2."""

    mol_id: str
    smiles: str
    charge: int
    multiplicity: int
    nheavy: int
    h298_cbs: float


@dataclass(frozen=True)
class ClaimedMolecule(QueuedMolecule):
    """A molecule reserved to one cell; ``attempt_id`` names this try."""

    attempt_id: str


@dataclass(frozen=True)
class TrainingProgress:
    """Molecules per stage, with the denominator (``total``) explicit."""

    total: int
    ok: int
    pending: int
    rerun: int
    running: int
    skipped: int
    #: Waiting in a cell's reserve: taken from the queue, not computing yet.
    reserved: int = 0


def select_reference_rows(cbs_csv: Path) -> pd.DataFrame:
    """The queue's rows: one per molecular identity, the reference conformer."""
    return _select(cbs_csv)[0]


def _identity_key(chem: Any, smiles: str, charge: int, multiplicity: int) -> str:
    """``molecule_id`` as the worker derives it; the raw SMILES if unparseable.

    Same canonicalization as ``MolecularIdentity.from_smiles``, without its
    InChI (provenance, not identity), which alone would double the seeding
    time over the ~27k CBS SMILES. A SMILES RDKit cannot read keeps its own
    row, as before the identity dedup: the worker fails it and the rerun
    budget sends it to ``skip``.
    """
    mol = chem.MolFromSmiles(smiles)
    if mol is None:
        return f"smiles:{smiles}"
    return MolecularIdentity(
        canonical_smiles=str(chem.MolToSmiles(mol)),
        charge=charge,
        multiplicity=multiplicity,
    ).molecule_id


def _select(cbs_csv: Path) -> tuple[pd.DataFrame, dict[str, str]]:
    """The queue's rows and the superseded spellings (``mol_id`` -> kept one).

    A superseded spelling is the reference conformer of its own SMILES that
    lost to another SMILES of the same identity: queues seeded one row per
    SMILES hold it, and ``ensure_seeded`` takes it out of the queue there.
    """
    if not cbs_csv.is_file():
        raise FileNotFoundError(f"CBS CSV not found: {cbs_csv}")
    header = pd.read_csv(cbs_csv, nrows=0).columns
    missing = [name for name in CBS_COLUMNS if name not in header]
    if missing:
        raise CbsReadError(f"{cbs_csv}: missing columns {missing}")
    frame = pd.read_csv(cbs_csv, usecols=list(CBS_COLUMNS))
    if frame[list(CBS_COLUMNS)].isna().any().any():
        raise CbsReadError(f"{cbs_csv}: empty cells in {list(CBS_COLUMNS)}")
    order = ["conformer_rank_by_h298", "H298_cbs", "mol_id"]
    per_smiles = frame.sort_values(["smiles", *order], kind="stable")
    per_smiles = per_smiles.drop_duplicates("smiles", keep="first").copy()
    chem: Any = import_module("rdkit.Chem")
    rdbase: Any = import_module("rdkit.rdBase")
    with rdbase.BlockLogs():  # unparseable SMILES are expected, not news
        per_smiles["_identity"] = [
            _identity_key(chem, str(smiles), int(charge), int(multiplicity))
            for smiles, charge, multiplicity in zip(
                per_smiles["smiles"],
                per_smiles["charge"],
                per_smiles["multiplicity"],
                strict=True,
            )
        ]
    ordered = per_smiles.sort_values(["_identity", *order], kind="stable")
    kept = ordered.drop_duplicates("_identity", keep="first")
    winner = dict(zip(kept["_identity"], kept["mol_id"], strict=True))
    lost = ordered[~ordered.index.isin(kept.index)]
    superseded = {
        str(mol_id): str(winner[key])
        for mol_id, key in zip(lost["mol_id"], lost["_identity"], strict=True)
    }
    return kept.drop(columns="_identity").reset_index(drop=True), superseded


# The CBS has ~27k rows and the dashboard polls progress, so the derived
# (not yet seeded) count is cached per file version.
_derived_total: dict[str, tuple[int, int]] = {}


def _cbs_total(cbs_csv: Path) -> int:
    version = cbs_csv.stat().st_mtime_ns if cbs_csv.is_file() else -1
    cached = _derived_total.get(str(cbs_csv))
    if cached and cached[0] == version:
        return cached[1]
    total = len(select_reference_rows(cbs_csv))
    _derived_total[str(cbs_csv)] = (version, total)
    return total


def read_progress(db_path: Path, cbs_csv: Path) -> TrainingProgress:
    """Count molecules by stage; never writes.

    Before the first run the queue table is empty, so every selected CBS
    molecule counts as pending (that is what seeding will insert).
    """
    if db_path.exists():
        with closing(connect(db_path)) as connection:
            counts = {
                str(r["status"]): int(r["n"])
                for r in connection.execute(
                    "SELECT status, COUNT(*) AS n FROM training_queue GROUP BY status"
                )
            }
        if counts:
            return TrainingProgress(
                total=sum(counts.values()),
                ok=counts.get(OK, 0),
                pending=counts.get(PENDING, 0),
                rerun=counts.get(RERUN, 0),
                running=counts.get(RUNNING, 0),
                skipped=counts.get(SKIP, 0),
                reserved=counts.get(RESERVED, 0),
            )
    total = _cbs_total(cbs_csv)
    return TrainingProgress(
        total=total, ok=0, pending=total, rerun=0, running=0, skipped=0
    )


@dataclass(frozen=True)
class InFlightMolecule:
    """A molecule flagged ``running``; ``started_at`` is when it was claimed."""

    mol_id: str
    smiles: str
    nheavy: int
    started_at: str | None
    #: Which cell holds it (``None`` only for rows from before the migration).
    cell_id: str | None


@dataclass(frozen=True)
class CompletedMolecule:
    """A molecule accepted under protocol 2, as the progress feed shows it."""

    mol_id: str
    smiles: str
    h298_pm7: float
    delta_kcal_mol: float | None
    elapsed_s: float | None
    conformers_evaluated: int | None
    finished_at: str


@dataclass(frozen=True)
class TrainingActivity:
    """What is computing now and what finished last; never written by readers."""

    in_flight: tuple[InFlightMolecule, ...]
    recent: tuple[CompletedMolecule, ...]
    #: Mean worker time of the molecules accepted since ``since`` (``None``
    #: when none finished yet), so a fresh run does not inherit old timings.
    mean_elapsed_s: float | None


def read_activity(
    db_path: Path, *, since: str | None = None, recent: int = 8
) -> TrainingActivity:
    """In-flight molecules, latest successes and mean time since ``since``.

    ``updated_at`` is an ISO-8601 UTC string written by :func:`_now`, so the
    ``>=`` comparison is chronological.
    """
    if not db_path.exists():
        return TrainingActivity((), (), None)
    with closing(connect(db_path)) as connection:
        running = connection.execute(
            "SELECT mol_id, smiles, nheavy, updated_at, cell_id FROM training_queue"
            " WHERE status = ? ORDER BY updated_at",
            (RUNNING,),
        ).fetchall()
        done = connection.execute(
            "SELECT mol_id, smiles, h298_pm7, delta_kcal_mol, elapsed_s,"
            " conformers_evaluated, updated_at FROM training_queue"
            " WHERE status = ? ORDER BY updated_at DESC LIMIT ?",
            (OK, recent),
        ).fetchall()
        mean = connection.execute(
            "SELECT AVG(elapsed_s) AS mean FROM training_queue"
            " WHERE status = ? AND elapsed_s IS NOT NULL AND updated_at >= ?",
            (OK, since or ""),
        ).fetchone()
    return TrainingActivity(
        in_flight=tuple(
            InFlightMolecule(
                mol_id=str(r["mol_id"]),
                smiles=str(r["smiles"]),
                nheavy=int(r["nheavy"]),
                started_at=r["updated_at"],
                cell_id=r["cell_id"],
            )
            for r in running
        ),
        recent=tuple(
            CompletedMolecule(
                mol_id=str(r["mol_id"]),
                smiles=str(r["smiles"]),
                h298_pm7=float(r["h298_pm7"]),
                delta_kcal_mol=r["delta_kcal_mol"],
                elapsed_s=r["elapsed_s"],
                conformers_evaluated=r["conformers_evaluated"],
                finished_at=str(r["updated_at"]),
            )
            for r in done
        ),
        mean_elapsed_s=None if mean["mean"] is None else float(mean["mean"]),
    )


class TrainingQueue:
    """Seeding, queue order and state transitions of the training molecules."""

    def __init__(
        self, db_path: Path | str, cbs_csv: Path | str, *, max_reruns: int = 3
    ) -> None:
        self._db_path = Path(db_path)
        self._cbs_csv = Path(cbs_csv)
        self._max_reruns = max_reruns

    def ensure_seeded(self) -> int:
        """Insert the CBS molecules that are not in the queue yet.

        Existing rows keep their status, so a rerun of the routine resumes
        where it stopped. The one exception is a superseded spelling of a
        molecule (see :func:`_select`) still ``pending``/``rerun``: it goes to
        ``skip``, with the kept ``mol_id`` logged in ``training_failure``.
        ``ok`` and ``running`` rows are never touched. Returns how many rows
        were inserted.
        """
        selected, superseded = _select(self._cbs_csv)
        records = [
            (
                str(r.mol_id),
                str(r.smiles),
                int(r.charge),
                int(r.multiplicity),
                int(r.nheavy),
                float(r.H298_cbs),
            )
            for r in selected.itertuples(index=False)
        ]
        with closing(connect(self._db_path)) as connection:
            connection.execute("BEGIN IMMEDIATE")
            try:
                before = connection.total_changes
                connection.executemany(
                    "INSERT OR IGNORE INTO training_queue"
                    " (mol_id, smiles, charge, multiplicity, nheavy, h298_cbs)"
                    " VALUES (?, ?, ?, ?, ?, ?)",
                    records,
                )
                inserted = connection.total_changes - before
                now = _now()
                skipped = connection.execute(
                    "UPDATE training_queue SET status = 'skip', updated_at = ?"
                    " WHERE status IN ('pending', 'rerun')"
                    " AND mol_id IN (SELECT key FROM json_each(?)) RETURNING mol_id",
                    (now, json.dumps(superseded)),
                ).fetchall()
                connection.executemany(
                    "INSERT INTO training_failure (mol_id, reason, at)"
                    " VALUES (?, ?, ?)",
                    [
                        (
                            r["mol_id"],
                            "mesma MolecularIdentity que"
                            f" {superseded[r['mol_id']]}, que fica na fila",
                            now,
                        )
                        for r in skipped
                    ],
                )
                connection.execute("COMMIT")
            except BaseException:
                connection.execute("ROLLBACK")
                raise
        return inserted

    def claim(
        self,
        cell_id: str,
        count: int,
        *,
        lease_s: float = DEFAULT_LEASE_S,
        exclude: Collection[str] = (),
        avoid_own_failures: bool = False,
        reserve: bool = False,
    ) -> list[ClaimedMolecule]:
        """Reserve up to ``count`` queued molecules to ``cell_id``, smallest first.

        One ``UPDATE … RETURNING`` under the write lock, so two claimers (the
        central routine and a cell API request) never get the same molecule.
        Each reserved row gets a fresh ``attempt_id``, also logged in
        ``training_attempt``. ``exclude`` keeps molecules out of this claim:
        the central run passes what it already tried, so a molecule that just
        failed (``rerun``, still smallest first) waits for the next run
        instead of being retried at once. A remote cell has no runs, so it
        passes ``avoid_own_failures`` instead: molecules this cell already
        failed go to another cell (or the central), and a broken cell can
        spend at most one rerun per molecule. ``reserve`` claims for a cell's
        reserve: the rows stay ``reserved`` until a heartbeat names them as
        computing (:meth:`mark_busy`).
        """
        if not cell_id:
            raise ValueError("cell_id must not be empty")
        if count < 0:
            raise ValueError(f"count must be >= 0, got {count}")
        if count == 0:
            return []
        now = datetime.now(timezone.utc)
        lease_until = (now + timedelta(seconds=lease_s)).isoformat()
        with self._write() as connection:
            rows = connection.execute(
                "UPDATE training_queue SET status = ?, cell_id = ?,"
                " attempt_id = lower(hex(randomblob(16))), lease_until = ?,"
                " updated_at = ? WHERE mol_id IN ("
                "  SELECT mol_id FROM training_queue"
                "  WHERE status IN ('pending', 'rerun')"
                "  AND mol_id NOT IN (SELECT value FROM json_each(?))"
                "  AND NOT (? AND mol_id IN (SELECT mol_id FROM training_attempt"
                "   WHERE cell_id = ? AND outcome = 'failed'))"
                "  ORDER BY nheavy, mol_id LIMIT ?)"
                " RETURNING mol_id, smiles, charge, multiplicity, nheavy, h298_cbs,"
                " attempt_id",
                (
                    RESERVED if reserve else RUNNING,
                    cell_id,
                    lease_until,
                    now.isoformat(),
                    json.dumps(sorted(exclude)),
                    int(avoid_own_failures),
                    cell_id,
                    count,
                ),
            ).fetchall()
            connection.executemany(
                "INSERT INTO training_attempt (attempt_id, mol_id, cell_id, claimed_at)"
                " VALUES (?, ?, ?, ?)",
                [
                    (r["attempt_id"], r["mol_id"], cell_id, now.isoformat())
                    for r in rows
                ],
            )
        claimed = [
            ClaimedMolecule(
                mol_id=r["mol_id"],
                smiles=r["smiles"],
                charge=r["charge"],
                multiplicity=r["multiplicity"],
                nheavy=r["nheavy"],
                h298_cbs=r["h298_cbs"],
                attempt_id=r["attempt_id"],
            )
            for r in rows
        ]
        # RETURNING has no defined order; keep the queue's.
        return sorted(claimed, key=lambda m: (m.nheavy, m.mol_id))

    def renew(
        self,
        cell_id: str,
        attempt_ids: list[str],
        *,
        lease_s: float = DEFAULT_LEASE_S,
    ) -> int:
        """Push ``lease_until`` of ``cell_id``'s running attempts; count them.

        Attempts of other cells, finished or released ones are ignored, so a
        late heartbeat cannot take a molecule back. ``updated_at`` is left
        alone: readers show it as the time the molecule was claimed.
        """
        if not attempt_ids:
            return 0
        lease_until = (
            datetime.now(timezone.utc) + timedelta(seconds=lease_s)
        ).isoformat()
        with self._write() as connection:
            return connection.execute(
                "UPDATE training_queue SET lease_until = ?"
                " WHERE status = 'running' AND cell_id = ?"
                " AND attempt_id IN (SELECT value FROM json_each(?))",
                (lease_until, cell_id, json.dumps(attempt_ids)),
            ).rowcount

    def mark_busy(
        self,
        cell_id: str,
        attempt_ids: list[str],
        *,
        lease_s: float = DEFAULT_LEASE_S,
    ) -> int:
        """Take a cell's heartbeat: ``attempt_ids`` are what it computes now.

        Those become ``running`` with a pushed lease, the rest of what it
        holds goes back to ``reserved`` (a restart interrupted them). Returns
        how many of ``attempt_ids`` it holds. ``updated_at`` moves only when a
        molecule starts, since readers show it as its start.
        """
        now = datetime.now(timezone.utc)
        lease_until = (now + timedelta(seconds=lease_s)).isoformat()
        busy = json.dumps(attempt_ids)
        with self._write() as connection:
            connection.execute(
                "UPDATE training_queue SET status = 'reserved'"
                " WHERE status = 'running' AND cell_id = ?"
                " AND attempt_id NOT IN (SELECT value FROM json_each(?))",
                (cell_id, busy),
            )
            return connection.execute(
                "UPDATE training_queue SET lease_until = ?,"
                " updated_at = CASE WHEN status = 'reserved' THEN ?"
                " ELSE updated_at END, status = 'running'"
                " WHERE status IN ('reserved', 'running') AND cell_id = ?"
                " AND attempt_id IN (SELECT value FROM json_each(?))",
                (lease_until, now.isoformat(), cell_id, busy),
            ).rowcount

    def held_attempts(self, cell_id: str) -> set[str]:
        """``attempt_id`` of every molecule ``cell_id`` currently holds."""
        with closing(connect(self._db_path)) as connection:
            rows = connection.execute(
                "SELECT attempt_id FROM training_queue"
                " WHERE status IN ('reserved', 'running') AND cell_id = ?",
                (cell_id,),
            ).fetchall()
        return {str(r["attempt_id"]) for r in rows}

    def reserved_count(self, cell_id: str) -> int:
        """How many of ``cell_id``'s molecules wait in its reserve."""
        with closing(connect(self._db_path)) as connection:
            row = connection.execute(
                "SELECT COUNT(*) AS n FROM training_queue"
                " WHERE status = 'reserved' AND cell_id = ?",
                (cell_id,),
            ).fetchone()
        return int(row["n"])

    def attempt_owner(self, attempt_id: str) -> tuple[str, str]:
        """``(mol_id, cell_id)`` of ``attempt_id``, kept after it is settled."""
        with closing(connect(self._db_path)) as connection:
            found = self._attempt(connection, attempt_id)
        return str(found["mol_id"]), str(found["cell_id"])

    def release(
        self,
        cell_id: str,
        *,
        include_unowned: bool = False,
        keep: Collection[str] = (),
    ) -> list[str]:
        """Give ``cell_id``'s molecules back to the queue; return them.

        This is the only way a reservation ends without a result (no lease
        expiry). No rerun is spent: a row returns to ``rerun`` if it had
        failed before, else to ``pending``. ``include_unowned`` also takes
        ``running`` rows with no cell, left by runs from before the cell
        columns existed. ``keep`` names attempts that stay with the cell: a
        restarting cell keeps the reserve it has on disk. A result that still
        arrives for a released attempt is handled by the acceptance rules, not
        refused here.
        """
        now = _now()
        params = (cell_id, int(include_unowned), json.dumps(sorted(keep)))
        with self._write() as connection:
            # Attempts first: RETURNING would only show the cleared attempt_id.
            connection.execute(
                "UPDATE training_attempt SET outcome = 'released', released_at = ?"
                " WHERE outcome IS NULL AND attempt_id IN ("
                "  SELECT attempt_id FROM training_queue WHERE status IN ('reserved', 'running')"
                "  AND (cell_id = ? OR (? AND cell_id IS NULL))"
                "  AND attempt_id NOT IN (SELECT value FROM json_each(?)))",
                (now, *params),
            )
            rows = connection.execute(
                "UPDATE training_queue SET"
                " status = CASE WHEN reruns > 0 THEN 'rerun' ELSE 'pending' END,"
                " cell_id = NULL, attempt_id = NULL, lease_until = NULL,"
                " updated_at = ? WHERE status IN ('reserved', 'running')"
                " AND (cell_id = ? OR (? AND cell_id IS NULL))"
                " AND (attempt_id IS NULL OR attempt_id NOT IN"
                "  (SELECT value FROM json_each(?))) RETURNING mol_id",
                (now, *params),
            ).fetchall()
        return sorted(str(r["mol_id"]) for r in rows)

    def accept_success(
        self,
        attempt_id: str,
        *,
        geometry: GeometryRecord,
        conformers_evaluated: int,
        elapsed_s: float,
        batch_id: str,
    ) -> str:
        """Record a protocol-2 result of ``attempt_id``; first valid result wins.

        ``accepted``: stored with its geometry in one transaction, also when
        the attempt had been released, as long as the molecule is not ``ok``.
        ``discarded``: another attempt already completed it; logged in
        ``training_attempt``. ``duplicate``: this attempt was already settled,
        nothing changes (a cell resending after a network drop).
        """
        hof = geometry.hof_kcal_mol
        if hof is None or not math.isfinite(hof):
            raise ValueError(f"non-finite PM7 value for {geometry.mol_id}: {hof}")
        with self._write() as connection:
            attempt = self._attempt(connection, attempt_id)
            if attempt["outcome"] in _FINAL_OUTCOMES:
                return DUPLICATE
            mol_id = str(attempt["mol_id"])
            if geometry.mol_id != mol_id:
                raise ValueError(
                    f"attempt {attempt_id} is for mol_id {mol_id},"
                    f" result is for {geometry.mol_id}"
                )
            current = connection.execute(
                "SELECT status, attempt_id FROM training_queue WHERE mol_id = ?",
                (mol_id,),
            ).fetchone()
            if current["status"] == OK:
                self._settle(
                    connection,
                    attempt_id,
                    DISCARDED,
                    f"já concluída pela tentativa {current['attempt_id']}",
                )
                return DISCARDED
            insert_geometry(connection, geometry)
            connection.execute(
                "UPDATE training_queue SET status = 'ok', h298_pm7 = ?,"
                " delta_kcal_mol = h298_cbs - ?, conformers_evaluated = ?,"
                " elapsed_s = ?, batch_id = ?, cell_id = ?, attempt_id = ?,"
                " lease_until = NULL, updated_at = ? WHERE mol_id = ?",
                (
                    hof,
                    hof,
                    conformers_evaluated,
                    elapsed_s,
                    batch_id,
                    attempt["cell_id"],
                    attempt_id,
                    _now(),
                    mol_id,
                ),
            )
            self._settle(connection, attempt_id, ACCEPTED, None)
        return ACCEPTED

    def accept_failure(self, attempt_id: str, reason: str) -> str:
        """Record a failed ``attempt_id``: ``rerun``/``skip``, or no effect.

        Only the attempt that currently holds the molecule spends a rerun. A
        failure of a released or superseded attempt is ``discarded`` (logged,
        the molecule untouched); a settled attempt gives ``duplicate``.
        """
        with self._write() as connection:
            attempt = self._attempt(connection, attempt_id)
            if attempt["outcome"] in _FINAL_OUTCOMES:
                return DUPLICATE
            current = connection.execute(
                "SELECT status, attempt_id, reruns FROM training_queue"
                " WHERE mol_id = ?",
                (attempt["mol_id"],),
            ).fetchone()
            held = current["status"] in (RUNNING, RESERVED)
            if not held or current["attempt_id"] != attempt_id:
                self._settle(
                    connection, attempt_id, DISCARDED, f"falha tardia: {reason}"
                )
                return DISCARDED
            reruns = int(current["reruns"]) + 1
            status = SKIP if reruns >= self._max_reruns else RERUN
            connection.execute(
                "UPDATE training_queue SET status = ?, reruns = ?, cell_id = NULL,"
                " attempt_id = NULL, lease_until = NULL, updated_at = ?"
                " WHERE mol_id = ?",
                (status, reruns, _now(), attempt["mol_id"]),
            )
            self._settle(connection, attempt_id, "failed", reason)
        return status

    @staticmethod
    def _attempt(connection: sqlite3.Connection, attempt_id: str) -> sqlite3.Row:
        found: sqlite3.Row | None = connection.execute(
            "SELECT mol_id, cell_id, outcome FROM training_attempt"
            " WHERE attempt_id = ?",
            (attempt_id,),
        ).fetchone()
        if found is None:
            raise KeyError(attempt_id)
        return found

    @staticmethod
    def _settle(
        connection: sqlite3.Connection,
        attempt_id: str,
        outcome: str,
        note: str | None,
    ) -> None:
        connection.execute(
            "UPDATE training_attempt SET outcome = ?, note = ?, finished_at = ?"
            " WHERE attempt_id = ?",
            (outcome, note, _now(), attempt_id),
        )

    @contextmanager
    def _write(self) -> Iterator[sqlite3.Connection]:
        """One write transaction, taken up front so readers never see half of it."""
        with closing(connect(self._db_path)) as connection:
            connection.execute("BEGIN IMMEDIATE")
            try:
                yield connection
                connection.execute("COMMIT")
            except BaseException:
                connection.execute("ROLLBACK")
                raise


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()
