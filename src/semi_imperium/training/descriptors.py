"""Electronic descriptors of the final geometries, computed at the central.

Cells send geometry and energy only. A PM7 1SCF on the stored geometry gives
the same dipole, ionization potential, HOMO, LUMO and COSMO surface as the end
of the optimization (0.001 at most, checked on 40 molecules) in about 0.1 s, so
no cell needs a new package and every molecule gets its numbers the same way.
"""

from __future__ import annotations

import json
import math
import tempfile
from collections.abc import Callable, Sequence
from contextlib import closing
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from grimperium.crest_pm7.mopac_descriptors import extract_mopac_descriptors
from semi_imperium.conformers import ConformerGeometry
from semi_imperium.mopac.executable_backend import (
    CommandRunner,
    MopacExecutableBackend,
    MopacExecutableSettings,
)
from semi_imperium.training.db import connect, database_path
from semi_imperium.training.program_info import fixed_env_bin

_TIMEOUT_S = 300.0

#: ``final_descriptors`` column -> key of ``extract_mopac_descriptors``.
DESCRIPTOR_COLUMNS = {
    "dipole_debye": "mopac_dipole_debye",
    "ionization_potential_ev": "mopac_ionization_potential_ev",
    "homo_ev": "mopac_homo_ev",
    "lumo_ev": "mopac_lumo_ev",
    "gap_ev": "mopac_gap_ev",
    "cosmo_area_a2": "mopac_cosmo_area_a2",
    "cosmo_volume_a3": "mopac_cosmo_volume_a3",
}

_INSERT = (
    "INSERT OR REPLACE INTO final_descriptors (mol_id, "  # noqa: S608 - constants
    + ", ".join(DESCRIPTOR_COLUMNS)
    + ", error, computed_at) VALUES (?, "
    + ", ".join("?" for _ in DESCRIPTOR_COLUMNS)
    + ", ?, ?)"
)

Progress = Callable[[int, int], None]


@dataclass(frozen=True)
class DescriptorFill:
    """What one pass over the finished molecules did."""

    computed: int
    failed: int


def default_mopac() -> str:
    """MOPAC of the fixed environment, else the one on PATH."""
    fixed = fixed_env_bin() / "mopac"
    return str(fixed) if fixed.is_file() else "mopac"


def _finite(value: Any) -> float | None:
    number = None if value is None else float(value)
    return number if number is not None and math.isfinite(number) else None


def fill_descriptors(
    store_root: Path,
    *,
    mopac_executable: str | None = None,
    progress: Progress | None = None,
    runner: CommandRunner | None = None,
) -> DescriptorFill:
    """Compute what is missing; a failure is recorded and never blocks the rest.

    A failed molecule keeps its row, so it is not retried on every training:
    its columns stay empty and the feature pipeline imputes them.
    """
    db = database_path(store_root)
    with closing(connect(db)) as connection:
        rows = connection.execute(
            "SELECT g.mol_id, g.elements, g.coordinates, q.charge, q.multiplicity"
            " FROM training_queue q JOIN final_geometry g USING (mol_id)"
            " LEFT JOIN final_descriptors d USING (mol_id)"
            " WHERE q.status = 'ok' AND d.mol_id IS NULL ORDER BY g.mol_id"
        ).fetchall()

    executable = mopac_executable or default_mopac()
    computed = failed = 0
    with tempfile.TemporaryDirectory(prefix="semi_imperium_descr_") as work:
        for index, row in enumerate(rows):
            values, error = _compute(row, executable, Path(work), runner)
            failed += error is not None
            computed += error is None
            with closing(connect(db)) as connection:
                connection.execute(
                    _INSERT,
                    (
                        row["mol_id"],
                        *values,
                        error,
                        datetime.now(timezone.utc).isoformat(timespec="seconds"),
                    ),
                )
            if progress is not None:
                progress(index + 1, len(rows))
    return DescriptorFill(computed=computed, failed=failed)


def _compute(
    row: Any, executable: str, work_dir: Path, runner: CommandRunner | None
) -> tuple[list[float | None], str | None]:
    return single_point_descriptors(
        elements=json.loads(row["elements"]),
        coordinates=json.loads(row["coordinates"]),
        charge=int(row["charge"]),
        multiplicity=int(row["multiplicity"]),
        label=str(row["mol_id"]),
        executable=executable,
        work_dir=work_dir,
        runner=runner,
    )


def single_point_descriptors(
    *,
    elements: Sequence[str],
    coordinates: Sequence[Sequence[float]],
    charge: int,
    multiplicity: int,
    label: str,
    executable: str,
    work_dir: Path,
    runner: CommandRunner | None = None,
) -> tuple[list[float | None], str | None]:
    """PM7 1SCF on one geometry: values in ``DESCRIPTOR_COLUMNS`` order, error."""
    empty: list[float | None] = [None] * len(DESCRIPTOR_COLUMNS)
    backend = MopacExecutableBackend(
        MopacExecutableSettings(
            executable=executable,
            work_dir=work_dir,
            timeout_seconds=_TIMEOUT_S,
            calculation_id=label,
            charge=charge,
            multiplicity=multiplicity,
        ),
        runner=runner,
    )
    geometry = ConformerGeometry(
        elements=tuple(elements),
        coordinates=tuple(
            (float(xyz[0]), float(xyz[1]), float(xyz[2])) for xyz in coordinates
        ),
    )
    output, error = backend.single_point(
        hamiltonian="PM7", geometry=geometry, attempt_id="descriptors"
    )
    if output is None:
        return empty, error
    parsed = extract_mopac_descriptors(output)
    values = [_finite(parsed[key]) for key in DESCRIPTOR_COLUMNS.values()]
    if all(value is None for value in values):
        return empty, "MOPAC single point output has no descriptors"
    return values, None
