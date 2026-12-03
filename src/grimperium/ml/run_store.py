"""Records of model trainings: one folder per run, readable by the dashboard.

``run.json`` is small (state, metrics); ``details.json`` holds the test points.
Nothing here imports the models, so listing runs stays cheap.
"""

from __future__ import annotations

import json
import os
import secrets
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

RUNS_DIRNAME = "model_runs"
LIVE_STATES = ("queued", "running")


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _process_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except OSError:
        return False
    # A finished child of the API stays a zombie until reaped: it still "exists".
    try:
        stat = Path(f"/proc/{pid}/stat").read_text(encoding="utf-8")
    except OSError:
        return True
    return stat.rsplit(")", 1)[-1].split()[0] != "Z"


class RunStore:
    """Read and write the runs under ``<store>/model_runs``."""

    def __init__(self, store_root: Path) -> None:
        self.root = store_root / RUNS_DIRNAME

    def folder(self, run_id: str) -> Path:
        return self.root / run_id

    def _write(self, path: Path, data: dict[str, Any]) -> None:
        # Atomic: the dashboard polls while the job writes.
        temporary = path.with_suffix(".tmp")
        temporary.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
        os.replace(temporary, path)

    def create(self, models: list[str], w_krr: float) -> str:
        """Record a new run before its process exists."""
        now = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
        run_id = f"{now}_{secrets.token_hex(3)}"
        self.folder(run_id).mkdir(parents=True)
        self._write(
            self.folder(run_id) / "run.json",
            {
                "id": run_id,
                "state": "queued",
                "phase": "Na fila",
                "message": "",
                "pid": None,
                "created_at": _now(),
                "finished_at": None,
                "request": {"models": models, "w_krr": w_krr},
                "dataset": None,
                "baseline_pm7": None,
                "results": [],
            },
        )
        return run_id

    def update(self, run_id: str, **fields: Any) -> dict[str, Any]:
        """Merge ``fields`` into ``run.json``."""
        path = self.folder(run_id) / "run.json"
        record: dict[str, Any] = json.loads(path.read_text(encoding="utf-8"))
        record.update(fields)
        self._write(path, record)
        return record

    def read(self, run_id: str) -> dict[str, Any] | None:
        """The record, with a dead process reported as ``stale``."""
        try:
            text = (self.folder(run_id) / "run.json").read_text(encoding="utf-8")
        except (FileNotFoundError, NotADirectoryError):
            return None
        record: dict[str, Any] = json.loads(text)
        pid = record["pid"]
        if record["state"] == "running" and pid and not _process_alive(pid):
            record["state"] = "stale"
            record["message"] = "O processo do treino terminou sem registrar o fim."
        return record

    def list(self) -> list[dict[str, Any]]:
        """Newest first; the ids sort by time."""
        if not self.root.is_dir():
            return []
        ids = sorted((p.name for p in self.root.iterdir() if p.is_dir()), reverse=True)
        return [record for record in map(self.read, ids) if record is not None]

    def active(self) -> dict[str, Any] | None:
        return next(
            (run for run in self.list() if run["state"] in LIVE_STATES),
            None,
        )

    def write_details(self, run_id: str, details: dict[str, Any]) -> None:
        self._write(self.folder(run_id) / "details.json", details)

    def read_details(self, run_id: str) -> dict[str, Any]:
        try:
            text = (self.folder(run_id) / "details.json").read_text(encoding="utf-8")
        except FileNotFoundError:
            return {}
        details: dict[str, Any] = json.loads(text)
        return details
