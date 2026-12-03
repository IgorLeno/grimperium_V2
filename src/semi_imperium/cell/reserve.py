"""The molecules this cell holds, on disk, so it can work without the central.

A molecule enters when a claim hands it over and leaves only once its result
is in the outbox, so what a power cut interrupted is still here and starts
over under the same ``attempt_id``. One file, rewritten atomically: it changes
once per molecule, which for a reserve of hundreds is cheap, and a claim of
hundreds stays one write.
"""

from __future__ import annotations

import json
import logging
from collections.abc import Collection, Iterable, Mapping
from pathlib import Path
from typing import Any

from semi_imperium.cell.outbox import atomic_write_json
from semi_imperium.training.cells import ADMISSION_PREFIX

log = logging.getLogger(__name__)

RESERVE_FILENAME = "reserve.json"


class Reserve:
    """``<root>/reserve.json``: molecules in queue order, by ``attempt_id``."""

    def __init__(self, root: Path) -> None:
        self._path = Path(root) / RESERVE_FILENAME
        self._molecules = {
            str(m["attempt_id"]): m
            for m in self._read()
            # The registration ends an admission test in progress.
            if not str(m["attempt_id"]).startswith(ADMISSION_PREFIX)
        }

    def __len__(self) -> int:
        return len(self._molecules)

    def _read(self) -> list[dict[str, Any]]:
        try:
            data = json.loads(self._path.read_text(encoding="utf-8"))
        except FileNotFoundError:
            return []
        except ValueError as exc:
            # Written atomically, so this is not a torn write. The central
            # still holds these molecules: the registration gives them back.
            log.error("%s ilegível, reserva ignorada: %s", self._path, exc)
            return []
        molecules = data.get("molecules") if isinstance(data, dict) else None
        return list(molecules or [])

    def _write(self) -> None:
        atomic_write_json(self._path, {"molecules": list(self._molecules.values())})

    def ids(self) -> list[str]:
        return list(self._molecules)

    def add(self, molecules: Iterable[Mapping[str, Any]]) -> None:
        for molecule in molecules:
            self._molecules[str(molecule["attempt_id"])] = dict(molecule)
        self._write()

    def remove(self, attempt_ids: Iterable[str]) -> None:
        before = len(self._molecules)
        for attempt_id in attempt_ids:
            self._molecules.pop(attempt_id, None)
        if len(self._molecules) != before:
            self._write()

    def waiting(self, busy: Collection[str]) -> list[dict[str, Any]]:
        """Molecules not in ``busy``, next to compute first."""
        return [m for key, m in self._molecules.items() if key not in busy]
