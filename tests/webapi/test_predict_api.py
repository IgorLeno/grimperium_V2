from __future__ import annotations

import json
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from grimperium.ml.prediction_run import PredictionStore
from grimperium.ml.run_store import RunStore
from grimperium.webapi.app import create_app
from grimperium.webapi.config import DashboardPaths
from grimperium.webapi.models import ResolvedMolecule, ResolveRequest, ResolveResponse
from grimperium.webapi.predictions import PredictionLaunch

RUN = "20261208T060332Z_fd3a2a"


def _resolver(body: ResolveRequest) -> ResolveResponse:
    molecule = ResolvedMolecule(
        smiles="c1ccoc1", name=body.value, charge=0, multiplicity=1, cid=8029
    )
    return ResolveResponse(
        status="resolved", message=None, molecule=molecule, candidates=[]
    )


@pytest.fixture
def setup(tmp_path: Path) -> tuple[TestClient, list[PredictionLaunch], Path]:
    store = tmp_path / "store"
    run = RunStore(store).folder(RUN)
    run.mkdir(parents=True)
    record = {
        "id": RUN,
        "state": "finished",
        "pid": None,
        "results": [{"model": "xgb", "artifact": "x"}],
    }
    (run / "run.json").write_text(json.dumps(record), encoding="utf-8")
    paths = DashboardPaths(
        semi_imperium_store=store,
        exp_csv=tmp_path / "e.csv",
        exp_vs_cbs_csv=tmp_path / "v.csv",
        cbs_csv=tmp_path / "c.csv",
    )
    launches: list[PredictionLaunch] = []
    app = create_app(
        paths=paths,
        prediction_launcher=launches.append,
        molecule_resolver=_resolver,
    )
    return TestClient(app), launches, store


def _body(**overrides: object) -> dict[str, object]:
    return {"smiles": "c1ccoc1", "model_run_id": RUN, "model": "xgb", **overrides}


def test_resolve_returns_the_molecule(
    setup: tuple[TestClient, list[PredictionLaunch], Path],
) -> None:
    client, _, _ = setup
    body = client.post("/api/predict/resolve", json={"value": "furan"}).json()
    assert body["status"] == "resolved"
    assert body["molecule"]["smiles"] == "c1ccoc1"


def test_start_records_and_launches_one_at_a_time(
    setup: tuple[TestClient, list[PredictionLaunch], Path],
) -> None:
    client, launches, store = setup
    response = client.post("/api/predict/runs", json=_body())
    assert response.status_code == 200
    assert response.json()["state"] == "queued"
    assert [launch.pred_id for launch in launches] == [response.json()["id"]]
    assert client.post("/api/predict/runs", json=_body()).status_code == 409
    listed = client.get("/api/predict/runs").json()
    assert [p["id"] for p in listed] == [response.json()["id"]]


def test_start_refuses_bad_smiles_and_unknown_models(
    setup: tuple[TestClient, list[PredictionLaunch], Path],
) -> None:
    client, launches, _ = setup
    bad = client.post("/api/predict/runs", json=_body(smiles="C1CC"))
    assert bad.status_code == 422
    missing = client.post("/api/predict/runs", json=_body(model="krr"))
    assert missing.status_code == 404
    assert launches == []


def test_cancel_marks_a_queued_prediction(
    setup: tuple[TestClient, list[PredictionLaunch], Path],
) -> None:
    client, _, store = setup
    pred_id = client.post("/api/predict/runs", json=_body()).json()["id"]
    response = client.post(f"/api/predict/runs/{pred_id}/cancel")
    assert response.json()["state"] == "cancelled"
    assert PredictionStore(store).active() is None
    again = client.post(f"/api/predict/runs/{pred_id}/cancel")
    assert again.status_code == 409


def test_unknown_prediction_is_404(
    setup: tuple[TestClient, list[PredictionLaunch], Path],
) -> None:
    client, _, _ = setup
    assert client.get("/api/predict/runs/nope").status_code == 404


def test_finished_prediction_shows_the_experimental_value(
    setup: tuple[TestClient, list[PredictionLaunch], Path], tmp_path: Path
) -> None:
    client, _, store = setup
    pred_id = client.post("/api/predict/runs", json=_body()).json()["id"]
    result = {
        "source": "fila",
        "h298_pm7": -5.0,
        "delta": 1.0,
        "h298_predicted": -4.0,
        "nheavy": 5,
        "mol_id": "cbs_1",
        "h298_cbs": -4.2,
        "in_training": False,
        "out_of_range": False,
        "descriptors_missing": False,
    }
    PredictionStore(store).update(pred_id, state="finished", result=result)
    # Furan's InChIKey; the experimental table is keyed by it, not by SMILES.
    (tmp_path / "e.csv").write_text(
        "inchikey,H298_exp,source,conflict_flag\n"
        "YLQBMQCUIZJEEH-UHFFFAOYSA-N,-8.29,atct,True\n",
        encoding="utf-8",
    )
    listed = client.get("/api/predict/runs").json()[0]["result"]
    assert listed["h298_exp"] == pytest.approx(-8.29)
    assert listed["exp_source"] == "atct"
    assert listed["exp_conflict"] is True
    (tmp_path / "e.csv").unlink()
    alone = client.get(f"/api/predict/runs/{pred_id}").json()["result"]
    assert alone["h298_exp"] is None
