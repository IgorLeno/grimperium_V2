from __future__ import annotations

from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from grimperium.ml.run_store import RunStore
from grimperium.webapi.app import create_app
from grimperium.webapi.config import DashboardPaths
from grimperium.webapi.model_runs import ModelLaunch
from tests.ml.test_protocol_training import _seed


@pytest.fixture
def setup(tmp_path: Path) -> tuple[TestClient, list[ModelLaunch], Path]:
    store = tmp_path / "store"
    paths = DashboardPaths(
        semi_imperium_store=store,
        exp_csv=tmp_path / "e.csv",
        exp_vs_cbs_csv=tmp_path / "v.csv",
        cbs_csv=tmp_path / "c.csv",
    )
    launches: list[ModelLaunch] = []
    app = create_app(paths=paths, model_launcher=launches.append)
    return TestClient(app), launches, store


def test_overview_blocks_training_below_the_minimum(
    setup: tuple[TestClient, list[ModelLaunch], Path],
) -> None:
    client, launches, store = setup
    _seed(store, 5)
    body = client.get("/api/model/overview").json()
    assert body["readiness"]["usable"] == 5
    assert body["readiness"]["can_train"] is False
    assert client.post("/api/model/runs", json={"models": ["xgb"]}).status_code == 409
    assert launches == []


def test_start_launches_and_second_start_conflicts(
    setup: tuple[TestClient, list[ModelLaunch], Path],
) -> None:
    client, launches, store = setup
    _seed(store, 60)
    started = client.post("/api/model/runs", json={"models": ["krr", "ensemble"]})
    assert started.status_code == 200
    assert started.json()["state"] == "queued"
    assert launches[0].run_id == started.json()["id"]
    assert client.post("/api/model/runs", json={"models": ["xgb"]}).status_code == 409


def test_details_serve_the_recorded_test_molecules(
    setup: tuple[TestClient, list[ModelLaunch], Path],
) -> None:
    client, _, store = setup
    runs = RunStore(store)
    run_id = runs.create(["xgb"], 0.5)
    runs.write_details(
        run_id,
        {
            "xgb": {
                "points": [
                    {
                        "mol_id": "m",
                        "smiles": "C",
                        "nheavy": 1,
                        "cbs": -17.0,
                        "pm7": -15.0,
                        "predicted": -16.5,
                    }
                ],
                "by_nheavy": [{"nheavy": 1, "n": 1, "mean": 0.5, "mean_abs": 0.5}],
            }
        },
    )
    body = client.get(f"/api/model/runs/{run_id}").json()
    assert body["details"]["xgb"]["points"][0]["predicted"] == -16.5
    assert body["details"]["xgb"]["by_nheavy"][0]["mean_abs"] == 0.5


def test_cancel_frees_the_slot(
    setup: tuple[TestClient, list[ModelLaunch], Path],
) -> None:
    client, _, store = setup
    _seed(store, 60)
    run = client.post("/api/model/runs", json={"models": ["xgb"]}).json()
    cancelled = client.post(f"/api/model/runs/{run['id']}/cancel")
    assert cancelled.json()["state"] == "cancelled"
    assert client.post(f"/api/model/runs/{run['id']}/cancel").status_code == 409
    assert RunStore(store).active() is None


def test_dead_process_is_reported_as_stale(
    setup: tuple[TestClient, list[ModelLaunch], Path],
) -> None:
    client, _, store = setup
    run_id = RunStore(store).create(["xgb"], 0.5)
    RunStore(store).update(run_id, state="running", pid=2**22 + 1)
    assert client.get(f"/api/model/runs/{run_id}").json()["run"]["state"] == "stale"


@pytest.mark.parametrize(
    "body", [{"models": []}, {"models": ["xgb", "xgb"]}, {"models": ["rf"]}]
)
def test_bad_requests_are_refused(
    setup: tuple[TestClient, list[ModelLaunch], Path], body: dict[str, object]
) -> None:
    assert setup[0].post("/api/model/runs", json=body).status_code == 422


def test_unknown_or_unsafe_run_id_is_404(
    setup: tuple[TestClient, list[ModelLaunch], Path],
) -> None:
    assert setup[0].get("/api/model/runs/20260101T000000Z_abc").status_code == 404
    assert setup[0].get("/api/model/runs/..%2F..").status_code == 404
