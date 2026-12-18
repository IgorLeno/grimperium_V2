"""ΔH of one molecule with a trained model: ``python -m grimperium.ml.prediction_run``.

Predictions form a queue: the dashboard records each one as ``queued`` and
makes sure one drainer (``--drain``) is alive. The drainer runs the queued
predictions oldest first, each in a session of its own, so cancelling one stops
its CREST and MOPAC without stopping the queue.

The dashboard records the request and starts this as a detached process. The
PM7 value and geometry come from the training queue when that molecule is
already finished under the model's protocol, else from an earlier prediction
that already ran protocol 2 for it; only then does protocol 2 run here, at the
central, in a folder of its own, so no training record is touched. A model
trained later is thus applied to those molecules without CREST or MOPAC again.
"""

from __future__ import annotations

import argparse
import fcntl
import json
import os
import secrets
import shutil
import socket
import subprocess
import sys
import tempfile
import traceback
from collections.abc import Callable, Sequence
from contextlib import closing
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem

from grimperium.core.descriptors import extract_all_rdkit_descriptors
from grimperium.ml.features import FEATURE_COLUMNS_V2
from grimperium.ml.protocol_dataset import in_test_split
from grimperium.ml.run_store import RunStore
from semi_imperium.conformers.crest_runner import RUN_RECORD_FILENAME
from semi_imperium.training.db import connect, database_path
from semi_imperium.training.descriptors import (
    DESCRIPTOR_COLUMNS,
    single_point_descriptors,
)
from semi_imperium.training.final_outputs import OUTPUT_DIRNAME
from semi_imperium.training.protocol import canonical_settings, canonical_signature

PREDICTIONS_DIRNAME = "predictions"
DRAIN_LOCK = ".drain.lock"
#: CREST loses speed past 8 threads on this machine (user report, 2026-12-15).
MAX_CREST_THREADS = 8
CREST_TIMEOUT_S = 10 * 24 * 3600.0


def canonical_smiles(smiles: str) -> str | None:
    molecule = Chem.MolFromSmiles(smiles)
    return None if molecule is None else str(Chem.MolToSmiles(molecule))


class PredictionStore(RunStore):
    """Same record format as the model runs, under ``<store>/predictions``."""

    def __init__(self, store_root: Path) -> None:
        super().__init__(store_root)
        self.root = store_root / PREDICTIONS_DIRNAME

    def create_prediction(self, request: dict[str, Any]) -> str:
        # Microseconds: a batch is created within one second and the queue
        # order is the id order.
        now = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        pred_id = f"{now}_{secrets.token_hex(3)}"
        self.folder(pred_id).mkdir(parents=True)
        self._write(
            self.folder(pred_id) / "run.json",
            {
                "id": pred_id,
                "state": "queued",
                "phase": "Na fila",
                "message": "",
                "pid": None,
                "created_at": _now(),
                "finished_at": None,
                "request": request,
                "result": None,
            },
        )
        return pred_id

    def next_queued(self) -> str | None:
        """The oldest prediction still waiting its turn."""
        queued = [r["id"] for r in self.list() if r["state"] == "queued"]
        return queued[-1] if queued else None

    def drainer_running(self) -> bool:
        """True while some drainer holds the queue lock."""
        self.root.mkdir(parents=True, exist_ok=True)
        with (self.root / DRAIN_LOCK).open("a") as handle:
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                return True
            return False


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


@dataclass(frozen=True)
class QueueMatch:
    """The molecule as the training queue knows it."""

    mol_id: str
    h298_cbs: float
    status: str
    h298_pm7: float | None
    """Set only when finished under the requested signature with a minimum."""
    elements: list[str] | None
    coordinates: list[list[float]] | None
    descriptors: list[float | None] | None


def find_in_queue(store_root: Path, smiles: str, signature: str) -> QueueMatch | None:
    """Look the molecule up by canonical SMILES; same size first keeps it cheap."""
    target = canonical_smiles(smiles)
    molecule = Chem.MolFromSmiles(smiles)
    if target is None or molecule is None or not database_path(store_root).is_file():
        return None
    columns = ", ".join(f"d.{column}" for column in DESCRIPTOR_COLUMNS)
    with closing(connect(database_path(store_root))) as connection:
        rows = connection.execute(
            # Interpolated names are the DESCRIPTOR_COLUMNS constants.
            "SELECT q.mol_id, q.smiles, q.h298_cbs, q.status, q.h298_pm7,"  # noqa: S608
            " g.signature, g.minimum_confirmed, g.elements, g.coordinates,"
            f" d.error AS descriptor_error, {columns}"
            " FROM training_queue q LEFT JOIN final_geometry g USING (mol_id)"
            " LEFT JOIN final_descriptors d USING (mol_id)"
            " WHERE q.nheavy = ?",
            (molecule.GetNumHeavyAtoms(),),
        ).fetchall()
    row = next((r for r in rows if canonical_smiles(r["smiles"]) == target), None)
    if row is None:
        return None
    reusable = (
        row["status"] == "ok"
        and row["h298_pm7"] is not None
        and row["signature"] == signature
        and row["minimum_confirmed"] == 1
    )
    has_descriptors = reusable and row["dipole_debye"] is not None
    return QueueMatch(
        mol_id=row["mol_id"],
        h298_cbs=float(row["h298_cbs"]),
        status=row["status"],
        h298_pm7=float(row["h298_pm7"]) if reusable else None,
        elements=json.loads(row["elements"]) if reusable else None,
        coordinates=json.loads(row["coordinates"]) if reusable else None,
        descriptors=(
            [row[column] for column in DESCRIPTOR_COLUMNS] if has_descriptors else None
        ),
    )


@dataclass(frozen=True)
class SavedProtocol:
    """Protocol 2 result an earlier prediction kept in its own folder."""

    pred_id: str
    h298_pm7: float
    elements: list[str]
    coordinates: list[list[float]]


def _kept_geometry(folder: Path, signature: str) -> SavedProtocol | None:
    """The final geometry ``_run_protocol`` exported, if it matches ``signature``.

    Unreadable or partial folders are skipped, not raised: the caller then
    falls back to running the protocol.
    """
    stem = f"pred_{folder.name}"
    kept = folder / "calc" / OUTPUT_DIRNAME / stem
    try:
        summary = json.loads((kept / f"{stem}.json").read_text(encoding="utf-8"))
        lines = (kept / f"{stem}.xyz").read_text(encoding="utf-8").splitlines()
        count = int(lines[0])
        atoms = [line.split() for line in lines[2 : 2 + count]]
        elements = [atom[0] for atom in atoms]
        coordinates = [[float(value) for value in atom[1:4]] for atom in atoms]
    except (OSError, ValueError, IndexError, json.JSONDecodeError):
        return None
    if (
        summary.get("signature") != signature
        or summary.get("minimum_confirmed") is not True
        or summary.get("hof_kcal_mol") is None
        or len(elements) != count
        or any(len(xyz) != 3 for xyz in coordinates)
    ):
        return None
    return SavedProtocol(
        pred_id=folder.name,
        h298_pm7=float(summary["hof_kcal_mol"]),
        elements=elements,
        coordinates=coordinates,
    )


def find_in_predictions(
    store_root: Path, smiles: str, charge: int, multiplicity: int, signature: str
) -> SavedProtocol | None:
    """Newest earlier prediction that ran protocol 2 for this same molecule.

    Only predictions that computed it themselves (``source == "calculado"``)
    hold the files; one that reused another points back to that one.
    """
    target = canonical_smiles(smiles)
    if target is None:
        return None
    store = PredictionStore(store_root)
    for record in store.list():  # newest first
        result = record.get("result") or {}
        request = record["request"]
        if (
            record["state"] != "finished"
            or result.get("source") != "calculado"
            or int(request["charge"]) != charge
            or int(request["multiplicity"]) != multiplicity
            or canonical_smiles(request["smiles"]) != target
        ):
            continue
        saved = _kept_geometry(store.folder(record["id"]), signature)
        if saved is not None:
            return saved
    return None


def load_bundle(path: Path) -> dict[str, Any]:
    """The training bundle; only files written by ``training_run`` are trusted."""
    bundle: dict[str, Any] = joblib.load(path)
    if "learner" not in bundle or "pipeline" not in bundle:
        raise ValueError(f"Arquivo de modelo inválido: {path}")
    return bundle


def feature_row(
    smiles: str,
    charge: int,
    multiplicity: int,
    h298_pm7: float,
    descriptors: Sequence[float | None],
) -> pd.DataFrame:
    """One row with every ``FEATURE_COLUMNS_V2`` column, as in training.

    The PM7 enthalpy is itself a feature, besides the baseline the Δ is added to.
    """
    molecule = Chem.MolFromSmiles(smiles)
    row: dict[str, Any] = {
        "nheavy": molecule.GetNumHeavyAtoms() if molecule is not None else np.nan,
        "charge": charge,
        "multiplicity": multiplicity,
        "H298_pm7": h298_pm7,
    }
    row.update(zip(DESCRIPTOR_COLUMNS.values(), descriptors, strict=True))
    row.update(extract_all_rdkit_descriptors(smiles))
    frame: pd.DataFrame = pd.DataFrame([row])
    for column in FEATURE_COLUMNS_V2:
        if column not in frame:
            frame[column] = np.nan
    return frame


def _model_run(
    store_root: Path, run_id: str, model: str
) -> tuple[Path, dict[str, Any]]:
    run = RunStore(store_root).read(run_id)
    result = next(
        (r for r in (run or {}).get("results", []) if r["model"] == model), None
    )
    if run is None or result is None:
        raise ValueError("Modelo treinado não encontrado.")
    return Path(result["artifact"]), run


def execute_prediction(store_root: Path, pred_id: str) -> None:
    """Do the prediction recorded as ``pred_id``; every failure lands in it."""
    store = PredictionStore(store_root)
    record = store.read(pred_id)
    if record is None:
        raise ValueError(f"Previsão desconhecida: {pred_id}")
    if record["state"] == "cancelled":
        return
    store.update(pred_id, state="running", pid=os.getpid(), phase="Lendo o modelo")
    try:
        _predict(store, store_root, pred_id, record["request"])
    except Exception as exc:  # noqa: BLE001 - the dashboard must show any failure
        traceback.print_exc()
        store.update(pred_id, state="failed", message=str(exc), finished_at=_now())
        raise


def _predict(
    store: PredictionStore, store_root: Path, pred_id: str, request: dict[str, Any]
) -> None:
    artifact, run = _model_run(store_root, request["model_run_id"], request["model"])
    bundle = load_bundle(artifact)
    signature = canonical_signature(canonical_settings())
    if bundle.get("protocol_signature") != signature:
        raise ValueError(
            "O modelo foi treinado em outra assinatura de protocolo; "
            "a previsão usaria PM7 de um cálculo diferente."
        )

    smiles: str = request["smiles"]
    charge, multiplicity = int(request["charge"]), int(request["multiplicity"])
    store.update(pred_id, phase="Procurando a molécula na fila")
    match = find_in_queue(store_root, smiles, signature)

    # "recalculate" is the user asking for a fresh protocol run: no reuse at all.
    recalculate = bool(request.get("recalculate", False))
    saved = None
    reused_from: str | None = None
    if not recalculate and (match is None or match.h298_pm7 is None):
        store.update(pred_id, phase="Procurando em previsões anteriores")
        saved = find_in_predictions(store_root, smiles, charge, multiplicity, signature)
    if match is not None and match.h298_pm7 is not None and not recalculate:
        source = "fila"
        h298_pm7 = match.h298_pm7
        elements, coordinates = match.elements, match.coordinates
        descriptors = match.descriptors
    elif saved is not None:
        # Descriptors are a 1SCF on the kept geometry (seconds), redone below.
        source = "previsao"
        reused_from = saved.pred_id
        h298_pm7 = saved.h298_pm7
        elements, coordinates = saved.elements, saved.coordinates
        descriptors = None
    else:
        source = "calculado"
        store.update(pred_id, phase="Rodando o protocolo 2 (CREST + PM7)")
        h298_pm7, elements, coordinates = _run_protocol(
            store, pred_id, smiles, charge, multiplicity
        )
        descriptors = None

    executables = _executables()
    if descriptors is None and elements is not None and coordinates is not None:
        store.update(pred_id, phase="Descritores MOPAC (1SCF)")
        with tempfile.TemporaryDirectory(prefix="grimperium_pred_") as work:
            descriptors, _error = single_point_descriptors(
                elements=elements,
                coordinates=coordinates,
                charge=charge,
                multiplicity=multiplicity,
                label=f"pred_{pred_id}",
                executable=executables["mopac"],
                work_dir=Path(work),
            )
    # A failed 1SCF leaves the blanks to the imputer, as in training.
    descriptors = descriptors or [None] * len(DESCRIPTOR_COLUMNS)

    store.update(pred_id, phase="Aplicando o modelo")
    frame = feature_row(smiles, charge, multiplicity, h298_pm7, descriptors)
    X = bundle["pipeline"].transform(frame)
    predicted = float(bundle["learner"].predict(X, np.array([h298_pm7]))[0])

    dataset = run.get("dataset") or {}
    nheavy = int(frame["nheavy"].iloc[0])
    in_training = (
        match is not None
        and match.h298_pm7 is not None
        and not bool(in_test_split([match.mol_id])[0])
    )
    store.update(
        pred_id,
        state="finished",
        phase="Concluído",
        finished_at=_now(),
        result={
            "source": source,
            "reused_from": reused_from,
            "h298_pm7": h298_pm7,
            "delta": predicted - h298_pm7,
            "h298_predicted": predicted,
            "nheavy": nheavy,
            "mol_id": None if match is None else match.mol_id,
            "h298_cbs": None if match is None else match.h298_cbs,
            "in_training": in_training,
            "out_of_range": bool(
                dataset and not dataset["nheavy_min"] <= nheavy <= dataset["nheavy_max"]
            ),
            "descriptors_missing": all(value is None for value in descriptors),
        },
    )


def _executables() -> dict[str, str]:
    from semi_imperium.training.__main__ import _executables as resolve

    return resolve(None)


def _run_protocol(
    store: PredictionStore,
    pred_id: str,
    smiles: str,
    charge: int,
    multiplicity: int,
) -> tuple[float, list[str], list[list[float]]]:
    from semi_imperium.training.program_info import probe_programs
    from semi_imperium.training.worker import WorkerTask, run_task

    # MOPAC runs in its own directory: a relative store path would not resolve.
    folder = store.folder(pred_id).resolve()
    # Leftovers can only come from an interrupted attempt; CREST refuses to
    # reuse a half-written folder, so a retried prediction starts clean.
    # A CREST folder with its run record is a finished search (up to days
    # for long chains): the runner reuses it, so only that one is kept.
    shutil.rmtree(folder / "calc", ignore_errors=True)
    work = folder / "work"
    finished = {record.parent for record in work.glob(f"crest/*/{RUN_RECORD_FILENAME}")}
    for leftover in work.rglob("*") if work.exists() else ():
        if leftover.is_file() and not finished & set(leftover.parents):
            leftover.unlink()
    executables = _executables()
    result = run_task(
        WorkerTask(
            mol_id=f"pred_{pred_id}",
            smiles=smiles,
            charge=charge,
            multiplicity=multiplicity,
            run_id=f"pred_{pred_id}",
            store_root=str(folder / "calc"),
            work_dir=str(folder / "work"),
            crest_executable=executables["crest"],
            xtb_executable=executables["xtb"],
            mopac_executable=executables["mopac"],
            crest_threads=min(
                int(os.environ.get("GRIMPERIUM_PREDICT_THREADS", "8")),
                MAX_CREST_THREADS,
            ),
            # Long fatty acids hit the training routine's 48 h (decision of
            # 2026-12-15): predictions wait up to 10 days for CREST.
            crest_timeout_s=CREST_TIMEOUT_S,
            mopac_timeout_s=900.0,
            keep_artifacts=False,
            program_versions=tuple(sorted(probe_programs(executables).items())),
            hostname=socket.gethostname(),
        )
    )
    if not result.ok or result.hof_kcal_mol is None:
        raise RuntimeError(f"O protocolo 2 não concluiu: {result.error}")
    return (
        result.hof_kcal_mol,
        list(result.elements),
        [list(xyz) for xyz in result.coordinates],
    )


RunOne = Callable[[Path, str], None]


def run_detached(store_root: Path, pred_id: str) -> None:
    """One prediction in its own session; returns when it is over."""
    folder = PredictionStore(store_root).folder(pred_id)
    with (folder / "job.log").open("ab") as log:
        subprocess.run(  # noqa: S603 - fixed argv, no shell, local paths only
            [
                sys.executable,
                "-m",
                "grimperium.ml.prediction_run",
                "--store",
                str(store_root),
                "--pred-id",
                pred_id,
            ],
            stdin=subprocess.DEVNULL,
            stdout=log,
            stderr=subprocess.STDOUT,
            start_new_session=True,
            check=False,
        )


def drain(store_root: Path, run_one: RunOne = run_detached) -> int:
    """Run every queued prediction, oldest first; returns how many ran.

    Only the lock holder drains; a second drainer leaves at once.
    """
    store = PredictionStore(store_root)
    store.root.mkdir(parents=True, exist_ok=True)
    count = 0
    while True:
        with (store.root / DRAIN_LOCK).open("a") as handle:
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                return count
            while (pred_id := store.next_queued()) is not None:
                run_one(store_root, pred_id)
                count += 1
                record = store.read(pred_id)
                if record is not None and record["state"] == "queued":
                    # Never started: leaving it queued would loop forever.
                    store.update(
                        pred_id,
                        state="failed",
                        message="O processo da previsão não começou.",
                        finished_at=_now(),
                    )
        # The API enqueues and then skips the launch if the lock is held, so
        # look again after releasing it: nothing enqueued meanwhile is lost.
        if store.next_queued() is None:
            return count


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m grimperium.ml.prediction_run")
    parser.add_argument("--store", type=Path, default=Path("data/semi_imperium"))
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--pred-id", help="previsão já registrada")
    target.add_argument(
        "--drain", action="store_true", help="roda a fila de previsões até esvaziar"
    )
    args = parser.parse_args(argv)
    if args.drain:
        drain(args.store)
        return 0
    try:
        execute_prediction(args.store, args.pred_id)
    except Exception as exc:  # noqa: BLE001 - already recorded
        print(f"erro: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
