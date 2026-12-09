"""Prever ΔH endpoints: resolve a name, start, follow and cancel a prediction.

Same contract as ``model_runs.py``: the API never runs the science. ``start``
records the prediction and spawns ``python -m grimperium.ml.prediction_run``,
detached in its own process group, so cancelling also stops CREST and MOPAC.
"""

from __future__ import annotations

import os
import re
import signal
import subprocess
import sys
from collections.abc import Callable
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
from fastapi import HTTPException
from rdkit import Chem

from grimperium.ml.prediction_run import PredictionStore
from grimperium.ml.run_store import LIVE_STATES, RunStore
from grimperium.webapi.config import DashboardPaths
from grimperium.webapi.models import (
    Prediction,
    PredictionRequest,
    ResolvedMolecule,
    ResolveRequest,
    ResolveResponse,
)

_ID = re.compile(r"^[0-9TZ]+_[0-9a-f]+$")


@dataclass(frozen=True)
class PredictionLaunch:
    store_root: Path
    pred_id: str


Launcher = Callable[[PredictionLaunch], None]
Resolver = Callable[[ResolveRequest], ResolveResponse]


def default_launcher(launch: PredictionLaunch) -> None:
    folder = PredictionStore(launch.store_root).folder(launch.pred_id)
    log = (folder / "job.log").open("ab")
    subprocess.Popen(  # noqa: S603 - fixed argv, no shell, local paths only
        [
            sys.executable,
            "-m",
            "grimperium.ml.prediction_run",
            "--store",
            str(launch.store_root),
            "--pred-id",
            launch.pred_id,
        ],
        stdin=subprocess.DEVNULL,
        stdout=log,
        stderr=subprocess.STDOUT,
        start_new_session=True,
    )


def _formal_charge(smiles: str) -> int:
    molecule = Chem.MolFromSmiles(smiles)
    return 0 if molecule is None else int(Chem.GetFormalCharge(molecule))


def default_resolver(body: ResolveRequest) -> ResolveResponse:
    """PubChem for a name, local validation only for a SMILES."""
    from semi_imperium.molecules.service import MoleculeResolutionService

    service = MoleculeResolutionService.with_pubchem()
    try:
        outcome = service.resolve(
            body.value, "chemical_name" if body.kind == "name" else "smiles"
        )
    except Exception as exc:  # noqa: BLE001 - PubChem down must reach the user
        raise HTTPException(
            503, f"Não foi possível consultar o PubChem: {exc}"
        ) from exc
    identity = outcome.identity
    return ResolveResponse(
        status=outcome.status.value,  # type: ignore[arg-type]
        message=outcome.message,
        molecule=(
            None
            if identity is None
            else ResolvedMolecule(
                smiles=identity.canonical_smiles,
                name=identity.resolved_name or identity.display_name,
                charge=identity.charge,
                multiplicity=identity.multiplicity,
                cid=identity.cid,
            )
        ),
        candidates=[
            ResolvedMolecule(
                smiles=c.canonical_smiles,
                name=c.resolved_name,
                charge=_formal_charge(c.canonical_smiles),
                multiplicity=1,
                cid=c.cid,
            )
            for c in outcome.candidates
        ],
    )


def _read(store: PredictionStore, pred_id: str) -> Prediction:
    record = store.read(pred_id) if _ID.match(pred_id) else None
    if record is None:
        raise HTTPException(404, "Previsão não encontrada.")
    return Prediction(**record)


def _experimental(path: Path) -> dict[str, tuple[float, str, bool]]:
    """InChIKey -> (H298_exp kcal/mol, source, conflict); empty if unreadable."""
    try:
        frame = pd.read_csv(
            path, usecols=["inchikey", "H298_exp", "source", "conflict_flag"]
        )
    except (OSError, ValueError):
        # A missing or malformed table must not hide the predictions themselves.
        return {}
    conflict = frame["conflict_flag"].astype(str).str.lower() == "true"
    return {
        key: (float(value), str(source), bool(flag))
        for key, value, source, flag in zip(
            frame["inchikey"], frame["H298_exp"], frame["source"], conflict
        )
    }


def _with_experimental(
    paths: DashboardPaths, predictions: list[Prediction]
) -> list[Prediction]:
    if not any(p.result is not None for p in predictions):
        return predictions
    table = _experimental(paths.exp_csv)
    for prediction in predictions:
        molecule = Chem.MolFromSmiles(prediction.request.smiles)
        if prediction.result is None or molecule is None:
            continue
        # rdkit-stubs leave MolToInchiKey untyped; it returns str.
        key = str(Chem.MolToInchiKey(molecule))  # type: ignore[no-untyped-call]
        found = table.get(key)
        if found is not None:
            result = prediction.result
            result.h298_exp, result.exp_source, result.exp_conflict = found
    return predictions


def list_predictions(paths: DashboardPaths) -> list[Prediction]:
    store = PredictionStore(paths.semi_imperium_store)
    return _with_experimental(paths, [Prediction(**r) for r in store.list()])


def read(paths: DashboardPaths, pred_id: str) -> Prediction:
    prediction = _read(PredictionStore(paths.semi_imperium_store), pred_id)
    return _with_experimental(paths, [prediction])[0]


def start(
    paths: DashboardPaths, body: PredictionRequest, launcher: Launcher
) -> Prediction:
    """One prediction at a time: a new molecule runs CREST at the central."""
    if Chem.MolFromSmiles(body.smiles) is None:
        raise HTTPException(422, "SMILES inválido.")
    run = (
        RunStore(paths.semi_imperium_store).read(body.model_run_id)
        if _ID.match(body.model_run_id)
        else None
    )
    if run is None or not any(r["model"] == body.model for r in run["results"]):
        raise HTTPException(404, "Modelo treinado não encontrado.")
    store = PredictionStore(paths.semi_imperium_store)
    if store.active() is not None:
        raise HTTPException(409, "Já existe uma previsão em execução.")
    pred_id = store.create_prediction(body.model_dump())
    launcher(PredictionLaunch(paths.semi_imperium_store, pred_id))
    return _read(store, pred_id)


def cancel(paths: DashboardPaths, pred_id: str) -> Prediction:
    store = PredictionStore(paths.semi_imperium_store)
    prediction = _read(store, pred_id)
    if prediction.state not in LIVE_STATES:
        raise HTTPException(409, "Esta previsão não está em execução.")
    record = store.read(pred_id)
    pid = record["pid"] if record else None
    if pid:
        try:
            # The job leads its own session: CREST and MOPAC go with it.
            os.killpg(pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    store.update(
        pred_id,
        state="cancelled",
        phase="Cancelado",
        finished_at=datetime.now(timezone.utc).isoformat(timespec="seconds"),
    )
    return _read(store, pred_id)
