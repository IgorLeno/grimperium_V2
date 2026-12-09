"""Read-only dashboard API on small fixture files written per test."""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import pytest
from fastapi.testclient import TestClient

from grimperium.webapi.app import create_app
from grimperium.webapi.config import DashboardPaths
from semi_imperium.domain import (
    CalculationRecord,
    ConformerSearchSettings,
    ConformerSelectionSettings,
    EffectiveConfiguration,
    MolecularIdentity,
    RunRecord,
    ScientificProvenance,
    SemiempiricalSettings,
    Timestamps,
    VerificationSettings,
)
from semi_imperium.persistence import SemiImperiumStore
from semi_imperium.training.db import database_path
from semi_imperium.training.molecule_queue import TrainingQueue
from tests.training.conftest import set_ok

EXP_ROWS = {
    "source": ["atct", "nist:gas", "bains:Pedley", "bains:Yaws"],
    "uncertainty_kind": ["reported", "reported", "none", "none"],
    "conflict_flag": ["False", "True", "False", "True"],
    "validation_only": ["False", "True", "False", "False"],
    "low_priority_only": ["False", "False", "False", "True"],
    "stewart_reference": ["False", "False", "True", "False"],
}

COMPARISON_ROWS = {
    "exp_id": ["exp_00000", "exp_00001"],
    "mol_id": ["cbs_1", "cbs_2"],
    "inchikey": ["VNWKTOKETHGBQD-UHFFFAOYSA-N", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"],
    "smiles": ["C", "CCO"],
    "nheavy": [1, 3],
    "source": ["atct", "nist:gas"],
    "H298_exp": [-17.8, -56.2],
    "uncertainty": [0.01, None],
    "H298_cbs": [-16.8, -53.2],
    "cbs_minus_exp": [1.0, 3.0],
    "conflict_flag": [False, True],
    "low_priority_only": [False, False],
    "validation_only": [False, True],
}


@pytest.fixture
def paths(tmp_path: Path) -> DashboardPaths:
    pd.DataFrame(
        {
            "mol_id": ["cbs_1", "cbs_2", "cbs_3", "cbs_4"],
            "smiles": ["C", "CCO", "CN", "CCO"],
            "nheavy": [1, 3, 2, 3],
            "charge": [0, 0, 0, 0],
            "multiplicity": [1, 1, 2, 1],
            "H298_cbs": [-17.8, -56.2, -5.5, -55.0],
            "H298_b3": [-10.0, -40.0, -1.0, -39.0],
            "cbs_b3": [-7.8, -16.2, -4.5, -16.0],
            "conformer_rank_by_h298": [1, 1, 1, 2],
            "smiles_count": [1, 2, 1, 2],
        }
    ).to_csv(tmp_path / "cbs.csv", index=False)
    pd.DataFrame(EXP_ROWS).to_csv(tmp_path / "exp.csv", index=False)
    pd.DataFrame(COMPARISON_ROWS).to_csv(tmp_path / "vs_cbs.csv", index=False)
    return DashboardPaths(
        semi_imperium_store=tmp_path / "store",
        exp_csv=tmp_path / "exp.csv",
        exp_vs_cbs_csv=tmp_path / "vs_cbs.csv",
        cbs_csv=tmp_path / "cbs.csv",
    )


def _client(paths: DashboardPaths) -> TestClient:
    return TestClient(create_app(paths))


def _seed_store(root: Path) -> None:
    """One run with one pending PM7 calculation (the summary needs the run)."""
    configuration = EffectiveConfiguration(
        method_id="crest_pm7",
        method_version="1.0",
        property_id="standard_enthalpy_of_formation",
        conformer_search=ConformerSearchSettings(),
        conformer_selection=ConformerSelectionSettings(),
        semiempirical=SemiempiricalSettings(),
        verification=VerificationSettings(),
    )
    provenance = ScientificProvenance(
        method_id="crest_pm7",
        method_version="1.0",
        property_id="standard_enthalpy_of_formation",
        semi_imperium_version="0.2.0",
        grimperium_version="0.2.0",
    )
    created = Timestamps(created_at=datetime(2026, 10, 7, tzinfo=timezone.utc))
    store = SemiImperiumStore(root)
    store.save_run(
        RunRecord(
            run_id="run-0001",
            configuration=configuration,
            provenance=provenance,
            timestamps=created,
        )
    )
    store.save_calculation(
        CalculationRecord(
            run_id="run-0001",
            molecule=MolecularIdentity(
                canonical_smiles="CCO", charge=0, multiplicity=1
            ),
            signature=configuration.signature(),
            provenance=provenance,
            timestamps=created,
        )
    )


def test_health_reports_dispatch_capability(paths: DashboardPaths) -> None:
    response = _client(paths).get("/api/health")
    assert response.status_code == 200
    assert response.json() == {"status": "ok", "can_dispatch": True}


def test_progress_counts_the_queue_one_molecule_per_smiles(
    paths: DashboardPaths,
) -> None:
    body = _client(paths).get("/api/dataset/progress").json()

    assert "legacy" not in body
    # 4 CBS rows, but "CCO" appears twice: the queue has 3 molecules.
    assert body["queue"] == {
        "total": 3,
        "ok": 0,
        "pending": 3,
        "rerun": 0,
        "running": 0,
        "reserved": 0,
        "skipped": 0,
    }
    assert not database_path(paths.semi_imperium_store).exists()


def test_progress_reads_results_from_the_training_database(
    paths: DashboardPaths,
) -> None:
    queue = TrainingQueue(database_path(paths.semi_imperium_store), paths.cbs_csv)
    queue.ensure_seeded()
    set_ok(database_path(paths.semi_imperium_store), "cbs_1", hof=-15.0)
    body = _client(paths).get("/api/dataset/progress").json()
    assert (body["queue"]["total"], body["queue"]["ok"]) == (3, 1)
    assert body["queue"]["pending"] == 2


def test_progress_treats_missing_store_as_empty(paths: DashboardPaths) -> None:
    store = _client(paths).get("/api/dataset/progress").json()["semi_imperium"]

    assert store["exists"] is False
    assert (store["molecules"], store["runs"], store["calculations"]) == (0, 0, 0)
    assert set(store["states"].values()) == {0}
    assert not paths.semi_imperium_store.exists()


def test_progress_summarises_store_records(paths: DashboardPaths) -> None:
    _seed_store(paths.semi_imperium_store)
    before = sorted(p.stat().st_mtime_ns for p in paths.semi_imperium_store.rglob("*"))

    store = _client(paths).get("/api/dataset/progress").json()["semi_imperium"]

    assert store["exists"] is True
    assert (store["molecules"], store["runs"], store["calculations"]) == (1, 1, 1)
    assert store["states"]["pending"] == 1
    after = sorted(p.stat().st_mtime_ns for p in paths.semi_imperium_store.rglob("*"))
    assert after == before


def test_experimental_summary_counts_sources_and_flags(paths: DashboardPaths) -> None:
    body = _client(paths).get("/api/experimental/summary").json()

    assert body["rows"] == 4
    assert body["by_source"]["nist:gas"] == 1
    assert body["by_source_family"] == {"bains": 2, "atct": 1, "nist": 1}
    assert body["flags"] == {
        "conflict_flag": 2,
        "validation_only": 1,
        "low_priority_only": 1,
        "stewart_reference": 1,
    }
    assert body["uncertainty_kind"] == {"reported": 2, "none": 2}


def test_experimental_comparison_returns_points_and_stats(
    paths: DashboardPaths,
) -> None:
    body = _client(paths).get("/api/experimental/comparison").json()

    assert [p["exp_id"] for p in body["points"]] == ["exp_00000", "exp_00001"]
    methane, ethanol = body["points"]
    assert methane["uncertainty"] == pytest.approx(0.01)
    assert ethanol["uncertainty"] is None
    assert ethanol["validation_only"] is True and ethanol["conflict_flag"] is True
    assert ethanol["nheavy"] == 3
    stats = body["stats"]
    assert stats["n"] == 2
    assert stats["bias"] == pytest.approx(2.0)
    assert stats["mae"] == pytest.approx(2.0)
    assert stats["rmse"] == pytest.approx((5.0) ** 0.5)


@pytest.mark.parametrize(
    ("endpoint", "attribute"),
    [
        ("/api/dataset/progress", "cbs_csv"),
        ("/api/experimental/summary", "exp_csv"),
        ("/api/experimental/comparison", "exp_vs_cbs_csv"),
    ],
)
def test_missing_file_is_an_explicit_503(
    paths: DashboardPaths, endpoint: str, attribute: str
) -> None:
    missing = getattr(paths, attribute)
    missing.unlink()

    response = _client(paths).get(endpoint)

    assert response.status_code == 503
    assert response.json() == {"detail": "file not found", "path": str(missing)}


def test_missing_column_is_reported(paths: DashboardPaths) -> None:
    pd.DataFrame({"mol_id": ["a"], "smiles": ["C"]}).to_csv(paths.cbs_csv, index=False)

    response = _client(paths).get("/api/dataset/progress")

    assert response.status_code == 503
    assert "conformer_rank_by_h298" in response.json()["detail"]


def test_non_boolean_flag_is_reported(paths: DashboardPaths) -> None:
    rows = dict(EXP_ROWS, conflict_flag=["False", "maybe", "False", "True"])
    pd.DataFrame(rows).to_csv(paths.exp_csv, index=False)

    response = _client(paths).get("/api/experimental/summary")

    assert response.status_code == 503
    assert "conflict_flag" in response.json()["detail"]


def test_non_numeric_value_is_reported(paths: DashboardPaths) -> None:
    rows = dict(COMPARISON_ROWS, H298_cbs=["-16.8", "n/a"])
    pd.DataFrame(rows).to_csv(paths.exp_vs_cbs_csv, index=False)

    response = _client(paths).get("/api/experimental/comparison")

    assert response.status_code == 503
    assert "H298_cbs" in response.json()["detail"]


def test_only_the_training_model_prediction_and_cell_routes_accept_writes(
    paths: DashboardPaths,
) -> None:
    app = create_app(paths)
    writers = {
        getattr(route, "path", "")
        for route in app.routes
        if getattr(route, "path", "").startswith("/api/")
        and getattr(route, "methods", set()) - {"GET", "HEAD"}
    }
    assert writers == {
        "/api/training/start",
        "/api/training/stop",
        "/api/model/runs",
        "/api/model/runs/{run_id}/cancel",
        "/api/predict/resolve",
        "/api/predict/diagnose",
        "/api/predict/batch",
        "/api/predict/runs",
        "/api/predict/runs/{pred_id}/cancel",
        "/api/cells",
        "/api/cells/{cell_id}/rename",
        "/api/cells/{cell_id}/release",
        "/api/cells/{cell_id}/revoke",
        "/api/cells/{cell_id}/admission",
        "/api/cells/{cell_id}/package",
    }


# --------------------------------------------------- table profiles & rows


def test_cbs_profile_describes_size_composition_and_enthalpy(
    paths: DashboardPaths,
) -> None:
    body = _client(paths).get("/api/tables/cbs/profile").json()

    assert body["rows"] == 4
    assert body["nheavy"] == {"1": 1, "2": 1, "3": 2}
    assert body["composition"] == {"CH": 1, "CHO": 2, "CHN": 1, "CHNO": 0}
    assert body["categories"]["multiplicity"] == {"1": 3, "2": 1}
    h298 = next(h for h in body["histograms"] if h["column"] == "H298_cbs")
    assert h298["n"] == 4
    assert sum(b["count"] for b in h298["bins"]) + h298["below"] + h298["above"] == 4
    assert body["missing_columns"] == []


def test_rows_search_sort_and_paginate(paths: DashboardPaths) -> None:
    client = _client(paths)
    page = client.get(
        "/api/tables/cbs/rows", params={"sort": "H298_cbs", "limit": 2}
    ).json()
    assert [row["mol_id"] for row in page["rows"]] == ["cbs_2", "cbs_4"]
    assert (page["total"], page["matched"]) == (4, 4)

    found = client.get("/api/tables/cbs/rows", params={"q": "cn"}).json()
    assert [row["mol_id"] for row in found["rows"]] == ["cbs_3"]


def test_unknown_table_is_422_and_the_pm7_table_is_gone(
    paths: DashboardPaths,
) -> None:
    client = _client(paths)
    assert client.get("/api/tables/xyz/profile").status_code == 422
    assert client.get("/api/tables/pm7/profile").status_code == 422
    assert client.get("/api/tables/pm7/rows").status_code == 422


def test_missing_cbs_table_is_an_explicit_503(paths: DashboardPaths) -> None:
    paths.cbs_csv.unlink()
    response = _client(paths).get("/api/tables/cbs/profile")
    assert response.status_code == 503
    assert response.json()["detail"] == "file not found"
