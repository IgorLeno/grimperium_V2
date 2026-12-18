"""Prever ΔH: one molecule through a trained protocol-2 model."""

from __future__ import annotations

import contextlib
import json
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from grimperium.ml import prediction_run
from grimperium.ml.prediction_run import (
    PredictionStore,
    execute_prediction,
    load_bundle,
)
from grimperium.ml.protocol_dataset import load_protocol_dataset
from grimperium.ml.run_store import RunStore
from semi_imperium.training.descriptors import single_point_descriptors
from tests.ml.test_protocol_training import FakeMopac, trained  # noqa: F401


@pytest.fixture
def protocol(monkeypatch: pytest.MonkeyPatch) -> None:
    """The seeded queue was computed under the signature ``sig``."""
    monkeypatch.setattr(prediction_run, "canonical_signature", lambda _s: "sig")
    monkeypatch.setattr(
        prediction_run, "_executables", lambda: {"mopac": "mopac", "crest": "crest"}
    )
    monkeypatch.setattr(
        prediction_run,
        "single_point_descriptors",
        lambda **kwargs: single_point_descriptors(**kwargs, runner=FakeMopac()),
    )


def _predict(
    store_root: Path,
    run_id: str,
    smiles: str,
    model: str = "ensemble",
    recalculate: bool = False,
) -> Any:
    store = PredictionStore(store_root)
    pred_id = store.create_prediction(
        {
            "smiles": smiles,
            "name": None,
            "charge": 0,
            "multiplicity": 1,
            "model_run_id": run_id,
            "model": model,
            "recalculate": recalculate,
        }
    )
    # A failure is re-raised after it is recorded; the record is what is checked.
    with contextlib.suppress(Exception):
        execute_prediction(store_root, pred_id)
    return store.read(pred_id)


def test_queue_molecule_reuses_pm7_and_matches_the_training_features(
    trained: tuple[Path, str, RunStore],  # noqa: F811
    protocol: None,
) -> None:
    root, run_id, runs = trained
    record = _predict(root, run_id, "CCCC")
    assert record["state"] == "finished", record["message"]
    result = record["result"]
    assert result["source"] == "fila"

    # Same number the training frame gives for that molecule.
    frame = load_protocol_dataset(root).frame
    row = frame[frame["mol_id"] == result["mol_id"]]
    artifact = next(r for r in runs.read(run_id)["results"] if r["model"] == "ensemble")
    bundle = load_bundle(Path(artifact["artifact"]))
    expected = bundle["learner"].predict(
        bundle["pipeline"].transform(row), row["H298_pm7"].to_numpy()
    )[0]
    assert result["h298_predicted"] == pytest.approx(expected)
    assert result["delta"] == pytest.approx(expected - result["h298_pm7"])
    assert result["h298_cbs"] == pytest.approx(row["H298_cbs"].iloc[0])


def test_model_of_another_protocol_is_refused(
    trained: tuple[Path, str, RunStore],  # noqa: F811
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    root, run_id, _ = trained
    monkeypatch.setattr(prediction_run, "canonical_signature", lambda _s: "other")
    record = _predict(root, run_id, "CCCC")
    assert record["state"] == "failed"
    assert "assinatura" in record["message"]


def test_new_molecule_runs_the_protocol_and_gets_descriptors(
    trained: tuple[Path, str, RunStore],  # noqa: F811
    protocol: None,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    root, run_id, _ = trained
    calls: list[str] = []

    def fake_protocol(
        _store: object, _pred: str, smiles: str, _c: int, _m: int
    ) -> tuple[float, list[str], list[list[float]]]:
        calls.append(smiles)
        return -40.0, ["O", "H"], [[0.0, 0.0, 0.0], [0.0, 0.0, 0.96]]

    monkeypatch.setattr(prediction_run, "_run_protocol", fake_protocol)
    record = _predict(root, run_id, "CCO", model="xgb")
    assert record["state"] == "finished", record["message"]
    result = record["result"]
    assert calls == ["CCO"]
    assert result["source"] == "calculado"
    assert result["h298_pm7"] == -40.0
    assert result["mol_id"] is None and result["h298_cbs"] is None
    assert result["descriptors_missing"] is False
    assert np.isfinite(result["h298_predicted"])


def test_recalculate_runs_the_protocol_for_a_queue_molecule(
    trained: tuple[Path, str, RunStore],  # noqa: F811
    protocol: None,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    root, run_id, _ = trained
    calls: list[str] = []

    def fake_protocol(
        _store: object, _pred: str, smiles: str, _c: int, _m: int
    ) -> tuple[float, list[str], list[list[float]]]:
        calls.append(smiles)
        return -30.0, ["C", "C"], [[0.0, 0.0, 0.0], [0.0, 0.0, 1.54]]

    monkeypatch.setattr(prediction_run, "_run_protocol", fake_protocol)
    record = _predict(root, run_id, "CCCC", recalculate=True)
    assert record["state"] == "finished", record["message"]
    result = record["result"]
    assert calls == ["CCCC"]
    assert result["source"] == "calculado"
    assert result["h298_pm7"] == -30.0
    # Still the queue molecule: its CBS stays for the comparison.
    assert result["mol_id"] is not None and result["h298_cbs"] is not None


def test_unknown_model_fails_cleanly(
    trained: tuple[Path, str, RunStore],  # noqa: F811
    protocol: None,
) -> None:
    root, _, _ = trained
    record = _predict(root, "20990101T000000Z_abcdef", "CCCC")
    assert record["state"] == "failed"
    assert "não encontrado" in record["message"]


def test_drain_runs_the_queue_oldest_first(tmp_path: Path) -> None:
    store = prediction_run.PredictionStore(tmp_path)
    ids = [store.create_prediction({"n": n}) for n in range(3)]
    store.update(ids[1], state="cancelled")
    ran: list[str] = []

    def run_one(root: Path, pred_id: str) -> None:
        assert store.drainer_running()
        ran.append(pred_id)
        if pred_id == ids[0]:
            # Queued while the drainer works: it must still run.
            ids.append(store.create_prediction({"n": 3}))
        store.update(pred_id, state="finished")

    assert prediction_run.drain(tmp_path, run_one) == 3
    assert ran == [ids[0], ids[2], ids[3]]
    assert not store.drainer_running()


def test_drain_fails_a_prediction_that_never_started(tmp_path: Path) -> None:
    store = prediction_run.PredictionStore(tmp_path)
    pred_id = store.create_prediction({})
    assert prediction_run.drain(tmp_path, lambda root, pid: None) == 1
    record = store.read(pred_id)
    assert record is not None and record["state"] == "failed"


def test_second_drainer_leaves_while_the_first_holds_the_lock(tmp_path: Path) -> None:
    store = prediction_run.PredictionStore(tmp_path)
    store.create_prediction({})
    inner: list[int] = []

    def run_one(root: Path, pred_id: str) -> None:
        inner.append(prediction_run.drain(tmp_path, run_one))
        store.update(pred_id, state="finished")

    assert prediction_run.drain(tmp_path, run_one) == 1
    assert inner == [0]


def test_protocol_retry_starts_from_clean_folders(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from semi_imperium.training import worker

    store = prediction_run.PredictionStore(tmp_path)
    pred_id = store.create_prediction({})
    stale = store.folder(pred_id) / "work" / "crest" / "crest_conformers.xyz"
    stale.parent.mkdir(parents=True)
    stale.write_text("half")
    seen: list[bool] = []

    def fake_run_task(task: Any) -> Any:
        seen.append(stale.exists())
        raise RuntimeError("stop")

    monkeypatch.setattr(worker, "run_task", fake_run_task)
    monkeypatch.setattr(
        prediction_run,
        "_executables",
        lambda: {"crest": "c", "xtb": "x", "mopac": "m"},
    )
    monkeypatch.setattr(
        "semi_imperium.training.program_info.probe_programs", lambda _e: {}
    )
    with pytest.raises(RuntimeError):
        prediction_run._run_protocol(store, pred_id, "CCO", 0, 1)
    assert seen == [False]


def test_protocol_retry_keeps_a_finished_crest_search(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from semi_imperium.training import worker

    store = prediction_run.PredictionStore(tmp_path)
    pred_id = store.create_prediction({})
    crest = store.folder(pred_id) / "work" / "crest"
    done = crest / "mol-a" / "crest_conformers.xyz"
    half = crest / "mol-b" / "crest_conformers.xyz"
    for path in (done, half):
        path.parent.mkdir(parents=True)
        path.write_text("xyz")
    (done.parent / "crest_run.json").write_text("{}")
    seen: list[tuple[bool, bool]] = []

    def fake_run_task(task: Any) -> Any:
        seen.append((done.exists(), half.exists()))
        raise RuntimeError("stop")

    monkeypatch.setattr(worker, "run_task", fake_run_task)
    monkeypatch.setattr(
        prediction_run,
        "_executables",
        lambda: {"crest": "c", "xtb": "x", "mopac": "m"},
    )
    monkeypatch.setattr(
        "semi_imperium.training.program_info.probe_programs", lambda _e: {}
    )
    with pytest.raises(RuntimeError):
        prediction_run._run_protocol(store, pred_id, "CCO", 0, 1)
    assert seen == [(True, False)]


def _protocol_that_keeps_files(
    store_root: Path, calls: list[str], signature: str = "sig"
) -> Any:
    """Fake ``_run_protocol`` that leaves the files the real export leaves."""
    from semi_imperium.training.geometry_store import GeometryRecord

    def fake(
        _store: object, pred_id: str, smiles: str, _c: int, _m: int
    ) -> tuple[float, list[str], list[list[float]]]:
        calls.append(smiles)
        elements, coordinates = ["O", "H"], [[0.0, 0.0, 0.0], [0.0, 0.0, 0.96]]
        stem = f"pred_{pred_id}"
        kept = (
            PredictionStore(store_root).folder(pred_id) / "calc" / "geometrias" / stem
        )
        kept.mkdir(parents=True)
        record = GeometryRecord(
            mol_id=stem,
            smiles=smiles,
            hamiltonian="PM7",
            protocol="2",
            signature=signature,
            calculation_id="calc-x",
            conformer_index=1,
            elements=tuple(elements),
            coordinates=tuple((x, y, z) for x, y, z in coordinates),
            hof_kcal_mol=-40.0,
            lowest_frequency_cm1=10.0,
            minimum_confirmed=True,
        )
        (kept / f"{stem}.xyz").write_text(record.to_xyz())
        (kept / f"{stem}.json").write_text(
            json.dumps(
                {
                    "mol_id": stem,
                    "smiles": smiles,
                    "signature": signature,
                    "hof_kcal_mol": -40.0,
                    "minimum_confirmed": True,
                }
            )
        )
        return -40.0, elements, coordinates

    return fake


def test_molecule_of_an_earlier_prediction_reuses_its_protocol(
    trained: tuple[Path, str, RunStore],  # noqa: F811
    protocol: None,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    root, run_id, _ = trained
    calls: list[str] = []
    monkeypatch.setattr(
        prediction_run, "_run_protocol", _protocol_that_keeps_files(root, calls)
    )
    first = _predict(root, run_id, "CCO", model="xgb")
    assert first["result"]["source"] == "calculado"

    # Same molecule written another way, with another model: no CREST/MOPAC.
    second = _predict(root, run_id, "OCC", model="ensemble")
    assert second["state"] == "finished", second["message"]
    result = second["result"]
    assert calls == ["CCO"]
    assert result["source"] == "previsao"
    assert result["reused_from"] == first["id"]
    assert result["h298_pm7"] == -40.0
    assert result["descriptors_missing"] is False

    # A reuse of a reuse still points at the prediction that holds the files.
    third = _predict(root, run_id, "CCO", model="xgb")
    assert third["result"]["reused_from"] == first["id"]
    assert calls == ["CCO"]


def test_recalculate_or_other_protocol_does_not_reuse(
    trained: tuple[Path, str, RunStore],  # noqa: F811
    protocol: None,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    root, run_id, _ = trained
    calls: list[str] = []
    monkeypatch.setattr(
        prediction_run,
        "_run_protocol",
        _protocol_that_keeps_files(root, calls, signature="old"),
    )
    _predict(root, run_id, "CCO", model="xgb")  # kept under signature "old"
    assert _predict(root, run_id, "CCO", model="xgb")["result"]["source"] == "calculado"
    assert calls == ["CCO", "CCO"]

    monkeypatch.setattr(
        prediction_run, "_run_protocol", _protocol_that_keeps_files(root, calls)
    )
    _predict(root, run_id, "CCO", model="xgb")
    forced = _predict(root, run_id, "CCO", model="xgb", recalculate=True)
    assert forced["result"]["source"] == "calculado"
    assert calls == ["CCO", "CCO", "CCO", "CCO"]


def test_earlier_prediction_of_another_charge_is_not_reused(tmp_path: Path) -> None:
    store = PredictionStore(tmp_path)
    pred_id = store.create_prediction({"smiles": "CCO", "charge": 0, "multiplicity": 1})
    store.update(pred_id, state="finished", result={"source": "calculado"})
    calls: list[str] = []
    _protocol_that_keeps_files(tmp_path, calls)(None, pred_id, "CCO", 0, 1)

    find = prediction_run.find_in_predictions
    assert find(tmp_path, "OCC", 0, 1, "sig") is not None
    assert find(tmp_path, "OCC", 1, 1, "sig") is None
    assert find(tmp_path, "OCC", 0, 2, "sig") is None
    assert find(tmp_path, "OCC", 0, 1, "other") is None
    assert find(tmp_path, "CCC", 0, 1, "sig") is None
