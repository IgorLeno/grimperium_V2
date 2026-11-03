from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from grimperium.calculation.methods.feature_schema import (
    FEATURE_SCHEMA_V2_HASH,
    FEATURE_SCHEMA_V2_ID,
    validate_feature_schema,
)
from grimperium.crest_pm7.mopac_descriptors import _parse_out_file
from grimperium.ml.delta_ensemble import DeltaLearningEnsemble
from grimperium.ml.features import FEATURE_COLUMNS_V2
from grimperium.ml.persistence import load_model_metadata
from grimperium.ml.protocol_dataset import (
    in_test_split,
    load_protocol_dataset,
    read_census,
)
from grimperium.ml.run_store import RunStore
from grimperium.ml.training_run import execute_run
from semi_imperium.training.db import connect, database_path
from semi_imperium.training.descriptors import fill_descriptors

MOPAC_OUTPUT = """
 HOMO LUMO ENERGIES (EV) = -10.100 0.500
 IONIZATION POTENTIAL    =  10.100000 EV
 COSMO AREA              =  50.00 SQUARE ANGSTROMS
 COSMO VOLUME            =  40.00 CUBIC ANGSTROMS
 SUM   0.100   0.100   0.100   1.250
 == MOPAC DONE ==
"""


class FakeMopac:
    """Writes the ``.out`` beside the input, as the real binary does."""

    def __init__(self, output: str = MOPAC_OUTPUT) -> None:
        self.output = output
        self.commands: list[str] = []

    def run(self, command: Sequence[str], **_: object) -> SimpleNamespace:
        path = Path(command[1])
        self.commands.append(path.read_text(encoding="utf-8"))
        path.with_suffix(".out").write_text(self.output, encoding="utf-8")
        return SimpleNamespace(returncode=0, stdout="", stderr="")


def _seed(store: Path, count: int, *, signature: str = "sig") -> None:
    alkanes = ["C" * (1 + i % 6) for i in range(count)]
    connection = connect(database_path(store))
    for i, smiles in enumerate(alkanes):
        mol = f"m{i:03d}"
        connection.execute(
            "INSERT INTO training_queue (mol_id, smiles, charge, multiplicity,"
            " nheavy, h298_cbs, status, h298_pm7) VALUES (?, ?, 0, 1, ?, ?, 'ok', ?)",
            (mol, smiles, len(smiles), -20.0 * len(smiles), -18.0 * len(smiles)),
        )
        connection.execute(
            "INSERT INTO final_geometry (mol_id, smiles, hamiltonian, protocol,"
            " signature, calculation_id, n_atoms, elements, coordinates,"
            " minimum_confirmed, created_at) VALUES"
            " (?, ?, 'PM7', '2', ?, 'c', 2, ?, ?, 1, 'now')",
            (
                mol,
                smiles,
                signature,
                json.dumps(["C", "H"]),
                json.dumps([[0.0, 0.0, 0.0], [0.0, 0.0, 1.1]]),
            ),
        )
    connection.close()


def test_split_is_stable_when_new_molecules_arrive() -> None:
    old = [f"cbs_{i:05d}" for i in range(500)]
    grown = old + [f"cbs_{i:05d}" for i in range(500, 900)]
    assert (in_test_split(old) == in_test_split(grown)[: len(old)]).all()
    assert 0.1 < in_test_split(grown).mean() < 0.3


def test_v2_schema_is_in_the_catalog_and_has_no_path_dependent_feature() -> None:
    validate_feature_schema(
        FEATURE_SCHEMA_V2_ID, FEATURE_COLUMNS_V2, FEATURE_SCHEMA_V2_HASH
    )
    assert "crest_time_s" not in FEATURE_COLUMNS_V2
    assert "mopac_gradient_norm" not in FEATURE_COLUMNS_V2
    assert "mopac_homo_ev" in FEATURE_COLUMNS_V2


def test_open_shell_frontier_orbitals_come_from_both_spins() -> None:
    parsed = _parse_out_file(
        "ALPHA SOMO LUMO (EV)    =   -9.044  4.248\n"
        "BETA  SOMO LUMO (EV)    =  -12.071  0.892\n"
    )
    assert parsed["mopac_homo_ev"] == -9.044
    assert parsed["mopac_lumo_ev"] == 0.892


def test_descriptors_are_computed_once_with_a_frozen_geometry(tmp_path: Path) -> None:
    _seed(tmp_path, 2)
    mopac = FakeMopac()
    fill = fill_descriptors(tmp_path, mopac_executable="mopac", runner=mopac)
    assert (fill.computed, fill.failed) == (2, 0)
    assert "1SCF" in mopac.commands[0]
    assert " 0 " in mopac.commands[0].splitlines()[3]

    again = fill_descriptors(tmp_path, mopac_executable="mopac", runner=mopac)
    assert again.computed == 0
    frame = load_protocol_dataset(tmp_path).frame
    assert frame["mopac_homo_ev"].tolist() == [-10.1, -10.1]
    assert frame["mopac_dipole_debye"].tolist() == [1.25, 1.25]


def test_failed_descriptor_is_recorded_and_not_retried(tmp_path: Path) -> None:
    _seed(tmp_path, 1)
    mopac = FakeMopac(output="nothing useful")
    assert fill_descriptors(tmp_path, runner=mopac).failed == 1
    assert fill_descriptors(tmp_path, runner=mopac).failed == 0
    assert read_census(tmp_path).descriptors_failed == 1


def test_census_counts_only_the_main_signature(tmp_path: Path) -> None:
    _seed(tmp_path, 4)
    connection = connect(database_path(tmp_path))
    connection.execute("UPDATE final_geometry SET signature='old' WHERE mol_id='m000'")
    connection.close()
    census = read_census(tmp_path)
    assert (census.usable, census.other_signatures, census.signature) == (3, 1, "sig")
    assert len(load_protocol_dataset(tmp_path).frame) == 3


def test_ensemble_skips_a_zero_weight_model() -> None:
    X = np.random.default_rng(0).normal(size=(20, 3))
    ensemble = DeltaLearningEnsemble(w_krr=0.0, w_xgb=1.0)
    ensemble.fit(X, X[:, 0])
    assert not ensemble.krr.is_fitted
    assert ensemble.predict(X).shape == (20,)


@pytest.fixture
def trained(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> tuple[Path, str, RunStore]:
    _seed(tmp_path, 60)
    monkeypatch.setattr(
        "grimperium.ml.training_run.fill_descriptors",
        lambda store, progress=None: fill_descriptors(store, runner=FakeMopac()),
    )
    store = RunStore(tmp_path)
    run_id = store.create(["krr", "xgb", "ensemble"], 0.3)
    execute_run(tmp_path, run_id)
    return tmp_path, run_id, store


def test_run_records_comparable_models_and_a_signed_bundle(
    trained: tuple[Path, str, RunStore],
) -> None:
    _, run_id, store = trained
    record = store.read(run_id)
    assert record is not None
    assert record["state"] == "finished"
    assert [r["model"] for r in record["results"]] == ["krr", "xgb", "ensemble"]
    assert record["results"][2]["w_krr"] == 0.3
    assert record["baseline_pm7"]["mae"] > 0
    meta = load_model_metadata(record["results"][2]["artifact"])
    assert meta["protocol_signature"] == "sig"
    assert meta["feature_schema_id"] == FEATURE_SCHEMA_V2_ID
    assert meta["feature_columns"] == FEATURE_COLUMNS_V2
    details = store.read_details(run_id)
    assert len(details["krr"]["points"]) == record["dataset"]["n_test"]


def test_ensemble_blends_the_individual_predictions(
    trained: tuple[Path, str, RunStore],
) -> None:
    _, run_id, store = trained
    details = store.read_details(run_id)
    krr, xgb, blend = (
        np.array([p["predicted"] for p in details[m]["points"]])
        for m in ("krr", "xgb", "ensemble")
    )
    assert np.allclose(blend, 0.3 * krr + 0.7 * xgb)


def test_too_few_molecules_marks_the_run_failed(tmp_path: Path) -> None:
    _seed(tmp_path, 3)
    store = RunStore(tmp_path)
    run_id = store.create(["xgb"], 0.5)
    with pytest.raises(ValueError, match="necessárias"):
        execute_run(tmp_path, run_id)
    record = store.read(run_id)
    assert record is not None and record["state"] == "failed"
