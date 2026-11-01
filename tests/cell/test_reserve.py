"""The reserve on disk: survives restarts, and only keeps queue work."""

from __future__ import annotations

from pathlib import Path

from semi_imperium.cell.reserve import RESERVE_FILENAME, Reserve


def _molecule(attempt_id: str) -> dict[str, object]:
    return {"attempt_id": attempt_id, "mol_id": f"mol-{attempt_id}", "smiles": "C"}


def test_a_new_process_finds_the_molecules_in_order(tmp_path: Path) -> None:
    Reserve(tmp_path).add([_molecule("b"), _molecule("a")])

    reloaded = Reserve(tmp_path)

    assert reloaded.ids() == ["b", "a"]
    assert [m["attempt_id"] for m in reloaded.waiting({"b"})] == ["a"]


def test_a_removed_molecule_stays_removed(tmp_path: Path) -> None:
    reserve = Reserve(tmp_path)
    reserve.add([_molecule("a"), _molecule("b")])
    reserve.remove(["a", "unknown"])

    assert Reserve(tmp_path).ids() == ["b"]


def test_admission_references_do_not_survive_a_restart(tmp_path: Path) -> None:
    Reserve(tmp_path).add([_molecule("adm-1"), _molecule("a")])

    assert Reserve(tmp_path).ids() == ["a"]


def test_an_unreadable_file_means_no_reserve(tmp_path: Path) -> None:
    (tmp_path / RESERVE_FILENAME).write_text("{", encoding="utf-8")

    assert len(Reserve(tmp_path)) == 0
