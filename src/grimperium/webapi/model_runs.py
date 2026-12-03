"""Delta Learning endpoints: dataset census, model trainings and their results.

Same contract as ``training.py``: the API never runs the science. ``start``
records the run and spawns ``python -m grimperium.ml.training_run``, detached;
the dashboard then polls the record that process keeps up to date.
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

from fastapi import HTTPException

from grimperium.ml.protocol_dataset import MIN_MOLECULES, read_census
from grimperium.ml.run_store import LIVE_STATES, RunStore
from grimperium.webapi.config import DashboardPaths
from grimperium.webapi.models import (
    ModelDetail,
    ModelOverview,
    ModelReadiness,
    ModelRun,
    ModelRunDetails,
    ModelRunRequest,
)

DOMAIN_NHEAVY_MAX = 20

_RUN_ID = re.compile(r"^[0-9TZ]+_[0-9a-f]+$")


@dataclass(frozen=True)
class ModelLaunch:
    store_root: Path
    run_id: str


Launcher = Callable[[ModelLaunch], None]


def default_launcher(launch: ModelLaunch) -> None:
    """Start the training detached; its output goes to the run's folder."""
    folder = RunStore(launch.store_root).folder(launch.run_id)
    log = (folder / "job.log").open("ab")
    subprocess.Popen(  # noqa: S603 - fixed argv, no shell, local paths only
        [
            sys.executable,
            "-m",
            "grimperium.ml.training_run",
            "--store",
            str(launch.store_root),
            "--run-id",
            launch.run_id,
        ],
        stdin=subprocess.DEVNULL,
        stdout=log,
        stderr=subprocess.STDOUT,
        start_new_session=True,
    )


def overview(paths: DashboardPaths) -> ModelOverview:
    """What a training would use, and every run so far (newest first)."""
    store = paths.semi_imperium_store
    census = read_census(store)
    return ModelOverview(
        readiness=ModelReadiness(
            **vars(census),
            min_molecules=MIN_MOLECULES,
            domain_nheavy_max=DOMAIN_NHEAVY_MAX,
            can_train=census.usable >= MIN_MOLECULES and census.test > 0,
        ),
        runs=[ModelRun(**run) for run in RunStore(store).list()],
    )


def start(paths: DashboardPaths, body: ModelRunRequest, launcher: Launcher) -> ModelRun:
    """Record a run and launch it, unless one is alive or data is short."""
    store = RunStore(paths.semi_imperium_store)
    if store.active() is not None:
        raise HTTPException(409, "Já existe um treino de modelo em execução.")
    census = read_census(paths.semi_imperium_store)
    if census.usable < MIN_MOLECULES or census.test == 0:
        raise HTTPException(
            409,
            f"São necessárias {MIN_MOLECULES} moléculas; há {census.usable}.",
        )
    run_id = store.create(list(body.models), body.w_krr)
    launcher(ModelLaunch(paths.semi_imperium_store, run_id))
    return _read(store, run_id)


def _read(store: RunStore, run_id: str) -> ModelRun:
    record = store.read(run_id) if _RUN_ID.match(run_id) else None
    if record is None:
        raise HTTPException(404, "Rodada não encontrada.")
    return ModelRun(**record)


def details(paths: DashboardPaths, run_id: str) -> ModelRunDetails:
    """The run plus its test molecules, per model."""
    store = RunStore(paths.semi_imperium_store)
    run = _read(store, run_id)
    points = store.read_details(run_id)
    return ModelRunDetails.model_validate(
        {"run": run, "details": {k: ModelDetail(**v) for k, v in points.items()}}
    )


def cancel(paths: DashboardPaths, run_id: str) -> ModelRun:
    """Kill a live training: a KRR fit cannot be asked to stop midway."""
    store = RunStore(paths.semi_imperium_store)
    run = _read(store, run_id)
    if run.state not in LIVE_STATES:
        raise HTTPException(409, "Esta rodada não está em execução.")
    record = store.read(run_id)
    pid = record["pid"] if record else None
    if pid:
        try:
            os.kill(pid, signal.SIGTERM)
        except ProcessLookupError:
            pass
    store.update(
        run_id,
        state="cancelled",
        phase="Cancelado",
        finished_at=datetime.now(timezone.utc).isoformat(timespec="seconds"),
    )
    return _read(store, run_id)
