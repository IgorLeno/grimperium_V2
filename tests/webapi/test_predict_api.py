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
from grimperium.webapi.predictions import PredictionLaunch, parse_line

RUN = "20261208T060332Z_fd3a2a"


def _resolver(body: ResolveRequest) -> ResolveResponse:
    if body.value == "ninguém":
        return ResolveResponse(
            status="unresolved", message="não achei", molecule=None, candidates=[]
        )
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


def test_start_queues_behind_a_live_prediction(
    setup: tuple[TestClient, list[PredictionLaunch], Path],
) -> None:
    client, launches, _ = setup
    first = client.post("/api/predict/runs", json=_body())
    assert first.status_code == 200
    assert first.json()["state"] == "queued"
    second = client.post("/api/predict/runs", json=_body())
    assert second.status_code == 200
    ids = [first.json()["id"], second.json()["id"]]
    assert [launch.pred_id for launch in launches] == ids
    listed = client.get("/api/predict/runs").json()
    assert sorted(p["id"] for p in listed) == sorted(ids)


def test_batch_queues_every_item_in_order(
    setup: tuple[TestClient, list[PredictionLaunch], Path],
) -> None:
    client, launches, store = setup
    items = [{"smiles": "CCO", "name": "Ethanol"}, {"smiles": "CC(=O)[O-]"}]
    response = client.post(
        "/api/predict/batch", json={"items": items, "model_run_id": RUN, "model": "xgb"}
    )
    assert response.status_code == 200
    queued = response.json()
    assert [p["request"]["smiles"] for p in queued] == ["CCO", "CC(=O)[O-]"]
    assert [p["request"]["charge"] for p in queued] == [0, -1]
    assert {p["state"] for p in queued} == {"queued"}
    assert [launch.pred_id for launch in launches] == [queued[0]["id"]]
    assert PredictionStore(store).next_queued() == queued[0]["id"]


def test_batch_with_a_bad_smiles_queues_nothing(
    setup: tuple[TestClient, list[PredictionLaunch], Path],
) -> None:
    client, launches, store = setup
    items = [{"smiles": "CCO"}, {"smiles": "C1CC"}]
    response = client.post(
        "/api/predict/batch", json={"items": items, "model_run_id": RUN, "model": "xgb"}
    )
    assert response.status_code == 422
    assert "linha 2" in response.json()["detail"]
    assert launches == []
    assert PredictionStore(store).list() == []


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


@pytest.mark.parametrize(
    ("text", "expected"),
    [
        ("Ethanol", ("Ethanol", None)),
        ("CCO", (None, "CCO")),
        ("Ethanol,CCO", ("Ethanol", "CCO")),
        ("Ethanol;CCO", ("Ethanol", "CCO")),
        ("Ethanol\tCCO", ("Ethanol", "CCO")),
        ("9,12-Octadecadienoic acid", ("9,12-Octadecadienoic acid", None)),
        (
            "9,12-Octadecadienoic acid,CCCCCC=CCC=CCCCCCCCC(=O)O",
            ("9,12-Octadecadienoic acid", "CCCCCC=CCC=CCCCCCCCC(=O)O"),
        ),
        ('"Acid, odd",CC(=O)O', ("Acid, odd", "CC(=O)O")),
    ],
)
def test_parse_line(text: str, expected: tuple[str | None, str | None]) -> None:
    assert parse_line(text) == expected


def test_diagnose_resolves_names_and_skips_header_and_blanks(
    setup: tuple[TestClient, list[PredictionLaunch], Path],
) -> None:
    client, launches, store = setup
    lines = ["nome,smiles", "", "# comentário", "Furano", "Etanol;CCO", "ninguém"]
    response = client.post("/api/predict/diagnose", json={"lines": lines})
    assert response.status_code == 200
    rows = response.json()
    assert [r["line"] for r in rows] == [4, 5, 6]
    furan, ethanol, nobody = rows
    assert furan["status"] == "resolved"
    assert furan["molecule"]["smiles"] == "c1ccoc1"
    assert furan["molecule"]["name"] == "Furano"  # the typed name, not PubChem's
    assert furan["molecule"]["h298_pm7"] is None  # no training queue here
    assert ethanol["molecule"]["smiles"] == "CCO"
    assert nobody["status"] == "unresolved" and nobody["molecule"] is None
    assert launches == [] and PredictionStore(store).list() == []


def test_batch_marks_recalculate_and_groups_the_batch(
    setup: tuple[TestClient, list[PredictionLaunch], Path],
) -> None:
    client, _, _ = setup
    items = [{"smiles": "CCO", "recalculate": True}, {"smiles": "CO"}]
    queued = client.post(
        "/api/predict/batch", json={"items": items, "model_run_id": RUN, "model": "xgb"}
    ).json()
    assert [p["request"]["recalculate"] for p in queued] == [True, False]
    batches = {p["request"]["batch"] for p in queued}
    assert len(batches) == 1 and None not in batches


def test_api_start_requeues_interrupted_predictions_and_restarts_the_queue(
    tmp_path: Path,
) -> None:
    store = PredictionStore(tmp_path / "store")
    dead = store.create_prediction({"smiles": "CCO"})
    waiting = store.create_prediction({"smiles": "CO"})
    # A pid that cannot be alive: the process was killed mid-calculation.
    store.update(dead, state="running", pid=2**22 + 1)
    paths = DashboardPaths(
        semi_imperium_store=tmp_path / "store",
        exp_csv=tmp_path / "e.csv",
        exp_vs_cbs_csv=tmp_path / "v.csv",
        cbs_csv=tmp_path / "c.csv",
    )
    launches: list[PredictionLaunch] = []
    with TestClient(create_app(paths=paths, prediction_launcher=launches.append)):
        pass
    record = store.read(dead)
    assert record is not None and record["state"] == "queued"
    assert [launch.pred_id for launch in launches] == [dead]
    assert store.next_queued() == dead and waiting != dead
