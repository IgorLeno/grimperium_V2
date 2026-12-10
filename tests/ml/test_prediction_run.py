"""Prever ΔH: one molecule through a trained protocol-2 model."""

from __future__ import annotations

import contextlib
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
