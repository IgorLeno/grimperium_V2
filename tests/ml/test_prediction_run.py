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
    store_root: Path, run_id: str, smiles: str, model: str = "ensemble"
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


def test_unknown_model_fails_cleanly(
    trained: tuple[Path, str, RunStore],  # noqa: F811
    protocol: None,
) -> None:
    root, _, _ = trained
    record = _predict(root, "20990101T000000Z_abcdef", "CCCC")
    assert record["state"] == "failed"
    assert "não encontrado" in record["message"]
