"""Prever ΔH endpoints: resolve a name, queue, follow and cancel predictions.

Same contract as ``model_runs.py``: the API never runs the science. ``start``
and ``start_batch`` record predictions as ``queued`` and make sure a drainer
(``python -m grimperium.ml.prediction_run --drain``) is alive; it runs them one
at a time, each in its own process group, so cancelling one also stops its
CREST and MOPAC.
"""

from __future__ import annotations

import csv
import os
import re
import secrets
import signal
import subprocess
import sys
from collections.abc import Callable
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Literal

import pandas as pd
from fastapi import HTTPException
from rdkit import Chem

from grimperium.ml.prediction_run import (
    PredictionStore,
    find_in_predictions,
    find_in_queue,
)
from grimperium.ml.run_store import LIVE_STATES, RunStore
from grimperium.webapi.config import DashboardPaths
from grimperium.webapi.models import (
    DiagnosedLine,
    DiagnosedMolecule,
    DiagnoseRequest,
    Prediction,
    PredictionBatchRequest,
    PredictionRequest,
    ResolvedMolecule,
    ResolveRequest,
    ResolveResponse,
)
from semi_imperium.training.protocol import canonical_settings, canonical_signature

_ID = re.compile(r"^[0-9TZ]+_[0-9a-f]+$")


@dataclass(frozen=True)
class PredictionLaunch:
    store_root: Path
    pred_id: str
    """First prediction this call queued; the drainer runs every queued one."""


Launcher = Callable[[PredictionLaunch], None]
Resolver = Callable[[ResolveRequest], ResolveResponse]


def default_launcher(launch: PredictionLaunch) -> None:
    """Start a drainer unless one already holds the queue."""
    store = PredictionStore(launch.store_root)
    if store.drainer_running():
        return
    log = (store.root / "drain.log").open("ab")
    subprocess.Popen(  # noqa: S603 - fixed argv, no shell, local paths only
        [
            sys.executable,
            "-m",
            "grimperium.ml.prediction_run",
            "--store",
            str(launch.store_root),
            "--drain",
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


def _require_model(paths: DashboardPaths, run_id: str, model: str) -> None:
    run = (
        RunStore(paths.semi_imperium_store).read(run_id) if _ID.match(run_id) else None
    )
    if run is None or not any(r["model"] == model for r in run["results"]):
        raise HTTPException(404, "Modelo treinado não encontrado.")


def resume(paths: DashboardPaths, launcher: Launcher) -> None:
    """On API start: requeue interrupted predictions and restart the drainer.

    The drainer only starts when something is queued, so a queue left behind
    by a killed drainer would otherwise wait forever.
    """
    store = PredictionStore(paths.semi_imperium_store)
    for record in store.list():
        if record["state"] == "stale":
            store.update(
                record["id"],
                state="queued",
                phase="Na fila",
                pid=None,
                message="Retomada: o processo anterior foi interrompido.",
            )
    pred_id = store.next_queued()
    if pred_id is not None:
        launcher(PredictionLaunch(paths.semi_imperium_store, pred_id))


def start(
    paths: DashboardPaths, body: PredictionRequest, launcher: Launcher
) -> Prediction:
    """Queue one prediction; a new molecule runs CREST at the central."""
    if Chem.MolFromSmiles(body.smiles) is None:
        raise HTTPException(422, "SMILES inválido.")
    _require_model(paths, body.model_run_id, body.model)
    store = PredictionStore(paths.semi_imperium_store)
    pred_id = store.create_prediction(body.model_dump())
    launcher(PredictionLaunch(paths.semi_imperium_store, pred_id))
    return _read(store, pred_id)


def start_batch(
    paths: DashboardPaths, body: PredictionBatchRequest, launcher: Launcher
) -> list[Prediction]:
    """Queue every item in order, or none if any SMILES is invalid."""
    _require_model(paths, body.model_run_id, body.model)
    bad = [
        f"linha {n}: {item.smiles}"
        for n, item in enumerate(body.items, 1)
        if Chem.MolFromSmiles(item.smiles) is None
    ]
    if bad:
        raise HTTPException(422, "SMILES inválido — " + "; ".join(bad))
    store = PredictionStore(paths.semi_imperium_store)
    batch = f"{datetime.now(timezone.utc):%Y%m%dT%H%M%SZ}_{secrets.token_hex(3)}"
    pred_ids = [
        store.create_prediction(
            PredictionRequest(
                smiles=item.smiles,
                name=item.name,
                charge=(
                    _formal_charge(item.smiles) if item.charge is None else item.charge
                ),
                multiplicity=item.multiplicity,
                model_run_id=body.model_run_id,
                model=body.model,
                recalculate=item.recalculate,
                batch=batch,
            ).model_dump()
        )
        for item in body.items
    ]
    launcher(PredictionLaunch(paths.semi_imperium_store, pred_ids[0]))
    return [_read(store, pred_id) for pred_id in pred_ids]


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


_HEADER = {"nome", "name", "molecula", "molécula", "molecule", "smiles", "id"}


def _valid_smiles(text: str) -> bool:
    return bool(text) and Chem.MolFromSmiles(text) is not None


def parse_line(text: str) -> tuple[str | None, str | None]:
    """One typed line as ``(name, smiles)``; either may be missing.

    ``;`` or a tab separate columns; a comma does only when the last field is
    a SMILES, since names like "9,12-octadecadienoic acid" carry commas.
    Quotes follow CSV. A lone field that RDKit parses is a SMILES.
    """
    delimiter = ";" if ";" in text else "\t" if "\t" in text else ","
    fields = [f.strip() for f in next(csv.reader([text], delimiter=delimiter))]
    fields = [f for f in fields if f]
    if not fields:
        return None, None
    if len(fields) >= 2 and _valid_smiles(fields[-1]):
        name = (delimiter if delimiter != "\t" else " ").join(fields[:-1])
        return name, fields[-1]
    if delimiter == "," and len(fields) >= 2:
        return ",".join(fields), None
    if len(fields) == 1 and _valid_smiles(fields[0]):
        return None, fields[0]
    return fields[0], None


def _diagnosed(
    store_root: Path, signature: str, molecule: ResolvedMolecule
) -> DiagnosedMolecule:
    match = find_in_queue(store_root, molecule.smiles, signature)
    h298_pm7: float | None
    origin: Literal["fila", "previsao"] | None
    if match is not None and match.h298_pm7 is not None:
        h298_pm7, origin = match.h298_pm7, "fila"
    else:
        saved = find_in_predictions(
            store_root,
            molecule.smiles,
            molecule.charge,
            molecule.multiplicity,
            signature,
        )
        h298_pm7 = None if saved is None else saved.h298_pm7
        origin = None if saved is None else "previsao"
    return DiagnosedMolecule(
        **molecule.model_dump(),
        mol_id=None if match is None else match.mol_id,
        h298_pm7=h298_pm7,
        pm7_origin=origin,
    )


def diagnose(
    paths: DashboardPaths, body: DiagnoseRequest, resolver: Resolver
) -> list[DiagnosedLine]:
    """Resolve each typed line and say whether its PM7 is already computed."""
    store_root = paths.semi_imperium_store
    signature = canonical_signature(canonical_settings())
    rows = [(n, t.strip()) for n, t in enumerate(body.lines, 1) if t.strip()]
    rows = [(n, t) for n, t in rows if not t.startswith("#")]
    if rows and re.split(r"[;,\t]", rows[0][1])[0].strip().lower() in _HEADER:
        rows = rows[1:]  # a header row, as a spreadsheet exports it
    out: list[DiagnosedLine] = []
    for number, text in rows:
        name, smiles = parse_line(text)
        if smiles is not None:
            molecule = ResolvedMolecule(
                smiles=smiles,
                name=name,
                charge=_formal_charge(smiles),
                multiplicity=1,
                cid=None,
            )
            out.append(
                DiagnosedLine(
                    line=number,
                    text=text,
                    status="resolved",
                    message=None,
                    molecule=_diagnosed(store_root, signature, molecule),
                    candidates=[],
                )
            )
            continue
        try:
            answer = resolver(ResolveRequest(value=(name or "")[:300], kind="name"))
        except HTTPException as exc:
            # PubChem down on one line must not lose the others.
            out.append(
                DiagnosedLine(
                    line=number,
                    text=text,
                    status="unresolved",
                    message=str(exc.detail),
                    molecule=None,
                    candidates=[],
                )
            )
            continue
        # The typed name labels the report, not PubChem's preferred one.
        named = [
            m.model_copy(update={"name": name or m.name})
            for m in ([answer.molecule] if answer.molecule else [])
        ]
        out.append(
            DiagnosedLine(
                line=number,
                text=text,
                status=answer.status,
                message=answer.message,
                molecule=(
                    _diagnosed(store_root, signature, named[0]) if named else None
                ),
                candidates=[
                    _diagnosed(
                        store_root,
                        signature,
                        c.model_copy(update={"name": name or c.name}),
                    )
                    for c in answer.candidates
                ],
            )
        )
    return out
