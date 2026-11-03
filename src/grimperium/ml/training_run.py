"""One model training end to end: ``python -m grimperium.ml.training_run``.

The dashboard starts this as a detached process and follows ``run.json``. It
fills the missing MOPAC descriptors, reads the protocol-2 queue, fits the
chosen models on the fixed split and records metrics, test points and bundles.
"""

from __future__ import annotations

import argparse
import copy
import math
import os
import sys
import traceback
from collections.abc import Sequence
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from grimperium import MatrixFloat
from grimperium.calculation.methods.feature_schema import (
    FEATURE_SCHEMA_V2_HASH,
    FEATURE_SCHEMA_V2_ID,
)
from grimperium.core.delta_learning import DeltaLearner
from grimperium.core.metrics import compute_all_metrics
from grimperium.ml.features import FEATURE_COLUMNS_V2, FeaturePipeline
from grimperium.ml.gate import (
    GATE_MAE_MAX,
    GATE_R2_MIN,
    GATE_RMSE_MAX,
    evaluate_gate,
)
from grimperium.ml.persistence import save_model
from grimperium.ml.protocol_dataset import (
    MIN_MOLECULES,
    in_test_split,
    load_protocol_dataset,
)
from grimperium.ml.run_store import RunStore
from semi_imperium.training.descriptors import fill_descriptors

MODELS = ("krr", "xgb", "ensemble")
_MAX_PARITY_POINTS = 2000


def _weights(model: str, w_krr: float) -> tuple[float, float]:
    share = {"krr": 1.0, "xgb": 0.0}.get(model, w_krr)
    return share, 1.0 - share


def _with_weights(learner: DeltaLearner, w_krr: float, w_xgb: float) -> DeltaLearner:
    """A view of ``learner`` that blends its fitted models another way."""
    view = copy.copy(learner)
    view.w_krr, view.w_xgb = w_krr, w_xgb
    view.ensemble = copy.copy(learner.ensemble)
    view.ensemble.weights = (w_krr, w_xgb)
    view.ensemble.w_krr, view.ensemble.w_xgb = w_krr, w_xgb
    return view


def _gate(metrics: dict[str, float]) -> dict[str, Any]:
    return {
        "passed": evaluate_gate(metrics),
        "checks": [
            {
                "metric": "mae",
                "limit": GATE_MAE_MAX,
                "ok": metrics["mae"] <= GATE_MAE_MAX,
            },
            {"metric": "r2", "limit": GATE_R2_MIN, "ok": metrics["r2"] >= GATE_R2_MIN},
            {
                "metric": "rmse",
                "limit": GATE_RMSE_MAX,
                "ok": metrics["rmse"] <= GATE_RMSE_MAX,
            },
        ],
    }


def _metrics(y_true: MatrixFloat, y_pred: MatrixFloat) -> dict[str, float]:
    # MAPE diverges when a heat of formation is exactly zero.
    metrics = compute_all_metrics(y_true, y_pred).items()
    return {k: float(v) for k, v in metrics if math.isfinite(v)}


def _test_points(test: pd.DataFrame, predicted: MatrixFloat) -> list[dict[str, Any]]:
    """Test molecules, thinned evenly: a browser scatter chokes on thousands."""
    step = max(1, len(test) // _MAX_PARITY_POINTS)
    return [
        {
            "mol_id": mol,
            "smiles": smiles,
            "nheavy": int(nheavy),
            "cbs": float(cbs),
            "pm7": float(pm7),
            "predicted": float(pred),
        }
        for mol, smiles, nheavy, cbs, pm7, pred in zip(
            test["mol_id"][::step],
            test["smiles"][::step],
            test["nheavy"][::step],
            test["H298_cbs"][::step],
            test["H298_pm7"][::step],
            predicted[::step],
            strict=True,
        )
    ]


def _error_by_size(test: pd.DataFrame, predicted: MatrixFloat) -> list[dict[str, Any]]:
    signed = predicted - test["H298_cbs"].to_numpy()
    errors = pd.DataFrame(
        {
            "nheavy": test["nheavy"].to_numpy(),
            "signed": signed,
            "absolute": np.abs(signed),
        }
    )
    return [
        {
            "nheavy": int(nheavy),
            "n": len(group),
            "mean": float(group["signed"].mean()),
            "mean_abs": float(group["absolute"].mean()),
        }
        for nheavy, group in errors.groupby("nheavy")
    ]


def execute_run(store_root: Path, run_id: str) -> None:
    """Do the training recorded as ``run_id``; every failure lands in the record."""
    store = RunStore(store_root)
    record = store.read(run_id)
    if record is None:
        raise ValueError(f"Rodada desconhecida: {run_id}")
    if record["state"] == "cancelled":  # cancelled before this process started
        return
    store.update(
        run_id, state="running", pid=os.getpid(), phase="Preparando descritores"
    )
    try:
        _train(store, store_root, run_id, record["request"])
    except Exception as exc:  # noqa: BLE001 - the dashboard must show any failure
        traceback.print_exc()
        store.update(
            run_id, state="failed", message=str(exc), finished_at=_finished_at()
        )
        raise


def _finished_at() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _train(
    store: RunStore, store_root: Path, run_id: str, request: dict[str, Any]
) -> None:
    def descriptors_progress(done: int, total: int) -> None:
        if done == total or done % 25 == 0:
            store.update(run_id, phase=f"Descritores MOPAC: {done} de {total}")

    fill = fill_descriptors(store_root, progress=descriptors_progress)

    store.update(run_id, phase="Montando o conjunto de dados")
    dataset = load_protocol_dataset(store_root)
    frame = dataset.frame
    if len(frame) < MIN_MOLECULES:
        raise ValueError(
            f"São necessárias {MIN_MOLECULES} moléculas; há {len(frame)} no protocolo."
        )
    is_test = in_test_split(frame["mol_id"])
    train, test = frame[~is_test], frame[is_test]
    if test.empty:
        raise ValueError("O conjunto de teste ficou vazio.")

    pipeline = FeaturePipeline(FEATURE_COLUMNS_V2)
    X_train: MatrixFloat = pipeline.train(train)
    X_test: MatrixFloat = pipeline.transform(test)
    y_cbs_train, y_pm7_train = (
        train["H298_cbs"].to_numpy(dtype=float),
        train["H298_pm7"].to_numpy(dtype=float),
    )
    y_cbs_test, y_pm7_test = (
        test["H298_cbs"].to_numpy(dtype=float),
        test["H298_pm7"].to_numpy(dtype=float),
    )
    dataset_info = {
        "n_total": len(frame),
        "n_train": len(train),
        "n_test": len(test),
        "signature": dataset.signature,
        "other_signatures": dataset.other_signatures,
        "feature_schema_id": FEATURE_SCHEMA_V2_ID,
        "n_features": len(FEATURE_COLUMNS_V2),
        "nheavy_min": int(frame["nheavy"].min()),
        "nheavy_max": int(frame["nheavy"].max()),
        "descriptors_failed_now": fill.failed,
    }
    baseline = _metrics(y_cbs_test, y_pm7_test)
    store.update(run_id, dataset=dataset_info, baseline_pm7=baseline)

    models: list[str] = request["models"]
    w_krr = float(request["w_krr"])
    needed = {
        name
        for model in models
        for name, weight in zip(("krr", "xgb"), _weights(model, w_krr), strict=True)
        if weight > 0
    }
    # Both fitted once: the ensemble only blends the same two models.
    fit_weights = (
        (0.5, 0.5) if len(needed) == 2 else ((1.0, 0.0) if "krr" in needed else (0, 1))
    )
    names = {"krr": "KRR", "xgb": "XGBoost"}
    store.update(
        run_id, phase=f"Ajustando {' e '.join(names[n] for n in sorted(needed))}"
    )
    base = DeltaLearner(w_krr=fit_weights[0], w_xgb=fit_weights[1])
    base.fit(X_train, y_cbs_train, y_pm7_train)

    store.update(run_id, phase="Avaliando no conjunto de teste")
    results: list[dict[str, Any]] = []
    details: dict[str, Any] = {}
    for model in models:
        share_krr, share_xgb = _weights(model, w_krr)
        learner = _with_weights(base, share_krr, share_xgb)
        predicted = learner.predict(X_test, y_pm7_test)
        train_metrics = _metrics(y_cbs_train, learner.predict(X_train, y_pm7_train))
        test_metrics = _metrics(y_cbs_test, predicted)
        artifact = store.folder(run_id) / f"{model}.joblib"
        save_model(
            {
                "learner": learner,
                "pipeline": pipeline,
                "metrics": {"train": train_metrics, "test": test_metrics},
                "feature_schema_id": FEATURE_SCHEMA_V2_ID,
                "feature_schema_hash": FEATURE_SCHEMA_V2_HASH,
                "feature_columns": list(FEATURE_COLUMNS_V2),
                "protocol_signature": dataset.signature,
            },
            artifact,
        )
        results.append(
            {
                "model": model,
                "w_krr": share_krr,
                "w_xgb": share_xgb,
                "train": train_metrics,
                "test": test_metrics,
                "gate": _gate(test_metrics),
                "artifact": str(artifact),
            }
        )
        details[model] = {
            "points": _test_points(test, predicted),
            "by_nheavy": _error_by_size(test, predicted),
        }
    store.write_details(run_id, details)
    store.update(
        run_id,
        state="finished",
        phase="Concluído",
        results=results,
        finished_at=_finished_at(),
    )


def main(argv: Sequence[str] | None = None) -> int:
    """Run a recorded training, or record and run a new one."""
    parser = argparse.ArgumentParser(prog="python -m grimperium.ml.training_run")
    parser.add_argument("--store", type=Path, default=Path("data/semi_imperium"))
    parser.add_argument("--run-id", default=None, help="rodada já registrada")
    parser.add_argument("--models", nargs="+", choices=MODELS, default=list(MODELS))
    parser.add_argument("--w-krr", type=float, default=0.5)
    args = parser.parse_args(argv)
    run_id = args.run_id or RunStore(args.store).create(args.models, args.w_krr)
    try:
        execute_run(args.store, run_id)
    except Exception as exc:  # noqa: BLE001 - already recorded by execute_run
        print(f"erro: {exc}", file=sys.stderr)
        return 1
    print(f"Concluído: {RunStore(args.store).folder(run_id)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
