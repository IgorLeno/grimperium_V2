"""Training table of the protocol-2 queue (``training.sqlite3``), read only.

The queue already holds the target and the PM7 baseline, and the join with
``final_geometry`` proves each molecule's protocol and verified minimum.
"""

from __future__ import annotations

import hashlib
from collections import Counter
from collections.abc import Iterable
from contextlib import closing
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.typing import NDArray

from grimperium.core.descriptors import extract_all_rdkit_descriptors
from grimperium.ml.features import FEATURE_COLUMNS_V2
from semi_imperium.training.db import connect, database_path
from semi_imperium.training.descriptors import DESCRIPTOR_COLUMNS

TEST_FRACTION = 0.2
MIN_MOLECULES = 30
"""Below this a 20% test split has too few molecules to mean anything."""

_FINISHED = (
    " FROM training_queue q JOIN final_geometry g USING (mol_id)"
    " LEFT JOIN final_descriptors d USING (mol_id)"
    " WHERE q.status = 'ok' AND q.h298_pm7 IS NOT NULL"
    " AND g.minimum_confirmed = 1"
)


@dataclass(frozen=True)
class ProtocolDataset:
    """One row per molecule of a single protocol signature."""

    frame: pd.DataFrame
    signature: str
    other_signatures: int
    """Finished molecules left out for belonging to another signature."""


@dataclass(frozen=True)
class DatasetCensus:
    """What a training would use right now, without touching RDKit or MOPAC."""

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


def in_test_split(
    mol_ids: Iterable[str], fraction: float = TEST_FRACTION
) -> NDArray[np.bool_]:
    """Fixed split: a molecule's side depends only on its ``mol_id``.

    New molecules never move an old one across, so metrics of models trained
    on different queue sizes keep testing on molecules none of them has seen.
    """
    return np.array(
        [
            int(hashlib.sha256(mol.encode()).hexdigest()[:8], 16) / 2**32 < fraction
            for mol in mol_ids
        ],
        dtype=bool,
    )


def _main_signature(signatures: Iterable[str]) -> tuple[str | None, int]:
    counts = Counter(signatures)
    if not counts:
        return None, 0
    signature, used = counts.most_common(1)[0]
    return signature, sum(counts.values()) - used


def read_census(store_root: Path) -> DatasetCensus:
    """Counts for the dashboard; the split is the real one."""
    with closing(connect(database_path(store_root))) as connection:
        rows = connection.execute(
            "SELECT q.mol_id, q.nheavy, g.signature, d.mol_id AS done, d.error"
            + _FINISHED
        ).fetchall()
        finished = connection.execute(
            "SELECT COUNT(*) FROM training_queue WHERE status = 'ok'"
        ).fetchone()[0]
    signature, others = _main_signature(row["signature"] for row in rows)
    usable = [row for row in rows if row["signature"] == signature]
    test = int(in_test_split(row["mol_id"] for row in usable).sum())
    nheavy = [int(row["nheavy"]) for row in usable]
    return DatasetCensus(
        finished=int(finished),
        usable=len(usable),
        descriptors_ready=sum(
            row["done"] is not None and row["error"] is None for row in usable
        ),
        descriptors_failed=sum(row["error"] is not None for row in usable),
        other_signatures=others,
        signature=signature,
        train=len(usable) - test,
        test=test,
        nheavy_min=min(nheavy, default=None),
        nheavy_max=max(nheavy, default=None),
    )


def load_protocol_dataset(store_root: Path) -> ProtocolDataset:
    """Target, baseline and every ``FEATURE_COLUMNS_V2`` column, one signature.

    Raises:
        ValueError: if no molecule is finished yet.
    """
    descriptors = ", ".join(
        f"d.{column} AS {feature}" for column, feature in DESCRIPTOR_COLUMNS.items()
    )
    with closing(connect(database_path(store_root))) as connection:
        rows = connection.execute(
            "SELECT q.mol_id, q.smiles, q.nheavy, q.charge, q.multiplicity,"
            " q.h298_cbs AS H298_cbs, q.h298_pm7 AS H298_pm7, g.signature, "
            + descriptors
            + _FINISHED
            + " ORDER BY q.mol_id"
        ).fetchall()
    frame = pd.DataFrame([dict(row) for row in rows])
    if frame.empty:
        raise ValueError("Nenhuma molécula concluída no protocolo 2.")

    signature, others = _main_signature(frame["signature"])
    frame = frame[frame["signature"] == signature].reset_index(drop=True)
    rdkit = pd.DataFrame(
        [extract_all_rdkit_descriptors(smiles) for smiles in frame["smiles"]]
    )
    frame = pd.concat([frame, rdkit], axis=1)
    # An invalid SMILES yields no descriptors; the imputer fills the blanks.
    for column in FEATURE_COLUMNS_V2:
        if column not in frame:
            frame[column] = np.nan
    return ProtocolDataset(
        frame=frame, signature=str(signature), other_signatures=others
    )
