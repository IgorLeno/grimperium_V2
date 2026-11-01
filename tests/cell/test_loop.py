"""The cell's loop against the real cell API: register, claim, compute, send."""

from __future__ import annotations

import json
import logging
import threading
from concurrent.futures import Executor, ThreadPoolExecutor
from pathlib import Path
from typing import Any

import pytest

from semi_imperium.cell.loop import (
    EXIT_OK,
    EXIT_REFUSED,
    EXIT_TOKEN,
    CellLoop,
    Timings,
    read_state,
)
from semi_imperium.cell.outbox import Backoff, Outbox
from semi_imperium.cell.reserve import Reserve
from semi_imperium.training.worker import WorkerTask
from tests.cell.conftest import (
    CELL_PROGRAMS,
    EXECUTABLES,
    SIGNATURE,
    Central,
    SpyClient,
    Tasks,
    cell_config,
    computed,
)

FAST = Timings(
    idle_s=0.01, admission_s=0.01, heartbeat_s=0.0, backoff=Backoff(0.01, 0.05)
)


def _threads(workers: int) -> Executor:
    return ThreadPoolExecutor(max_workers=workers)


def _loop(
    tmp_path: Path,
    central: Central,
    token: str,
    tasks: Tasks,
    *,
    programs: dict[str, str] | None = None,
    **config: Any,
) -> tuple[CellLoop, SpyClient]:
    client = SpyClient(central, token)
    loop = CellLoop(
        cell_config(tmp_path, token, **config),
        client,
        cores=4,
        executables=EXECUTABLES,
        probe=lambda _exe: dict(programs or CELL_PROGRAMS),
        pool_factory=_threads,
        task_fn=tasks,
        timings=FAST,
        stop=tasks.stop,
        install_signals=False,
    )
    return loop, client


def test_a_cell_computes_the_queue_and_reports_each_result(
    tmp_path: Path, central: Central
) -> None:
    cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=3)
    loop, client = _loop(tmp_path, central, token, tasks)

    assert loop.run() == EXIT_OK

    assert central.progress().ok == 3
    register = client.calls[client.names().index("register")][1]
    assert register["workers"] == 2 and register["crest_threads"] == 2
    assert register["program_versions"] == CELL_PROGRAMS
    # The first claim asks for the whole reserve, not the free workers.
    assert next(count for name, count in client.calls if name == "claim") == 1000
    assert "heartbeat" in client.names()
    assert Outbox(tmp_path / "celula").counts() == (0, 0)
    state = read_state(tmp_path / "celula")
    assert state["cell_id"] == cell_id and state["phase"] == "parado"
    assert state["busy"] == []
    # Each task runs under the cell's own folders and threads.
    task = tasks.seen[0]
    assert task.store_root == str(tmp_path / "celula" / "store")
    assert task.work_dir == str(tmp_path / "celula" / "work")
    assert task.crest_threads == 2
    assert dict(task.program_versions) == CELL_PROGRAMS


def test_a_failure_is_reported_and_not_claimed_again_by_the_cell(
    tmp_path: Path, central: Central
) -> None:
    _cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=3)
    tasks.fail = {"m0"}
    loop, client = _loop(tmp_path, central, token, tasks)

    assert loop.run() == EXIT_OK

    assert central.status("m0") == "rerun"
    assert [t.mol_id for t in tasks.seen].count("m0") == 1
    failures = [b for n, b in client.calls if n == "result" and "failure" in b]
    assert [f["failure"] for f in failures] == ["failed: crest timeout"]


def test_results_wait_on_disk_while_the_central_is_unreachable(
    tmp_path: Path, central: Central
) -> None:
    _cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=3)
    loop, client = _loop(tmp_path, central, token, tasks)
    client.fail_results = 99

    assert loop.run() == EXIT_OK

    assert central.progress().ok == 0
    assert Outbox(tmp_path / "celula").counts() == (3, 0)

    again, _client, tasks = _restart(tmp_path, central, token, 1)
    tasks.stop.set()
    assert again.run() == EXIT_OK

    assert central.progress().ok == 3
    assert Outbox(tmp_path / "celula").counts() == (0, 0)


def test_a_restart_sends_finished_results_before_registering(
    tmp_path: Path, central: Central
) -> None:
    cell_id, token = central.new_cell()
    before = SpyClient(central, token)
    assert before.register(REGISTRATION).status == 200
    (held,) = central.queue.claim(cell_id, 1)
    tasks = Tasks(threading.Event(), stop_after=2)
    loop, client = _loop(tmp_path, central, token, tasks)
    # Power cut after the result reached the disk but before it was sent.
    loop.queue_result(held.attempt_id, held.mol_id, computed(_task_for(held)))

    assert loop.run() == EXIT_OK

    assert client.names()[:2] == ["result", "register"]
    assert central.status(held.mol_id) == "ok"
    assert held.mol_id not in [t.mol_id for t in tasks.seen]


REGISTRATION = {
    "host": "lab",
    "cores": 4,
    "workers": 2,
    "crest_threads": 2,
    "program_versions": CELL_PROGRAMS,
    "protocol_signature": SIGNATURE,
}


def _task_for(held: Any) -> WorkerTask:
    return WorkerTask(
        mol_id=held.mol_id,
        smiles=held.smiles,
        charge=held.charge,
        multiplicity=held.multiplicity,
        run_id="r",
        store_root="s",
        work_dir="w",
        crest_executable="crest",
        xtb_executable="xtb",
        mopac_executable="mopac",
        crest_threads=2,
        crest_timeout_s=1.0,
        mopac_timeout_s=1.0,
        keep_artifacts=False,
    )


def test_programs_other_than_the_central_s_stop_the_cell(
    tmp_path: Path, central: Central
) -> None:
    _cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=99)
    other = {**CELL_PROGRAMS, "xtb": "6.6.1"}
    loop, client = _loop(tmp_path, central, token, tasks, programs=other)

    assert loop.run() == EXIT_REFUSED

    assert "claim" not in client.names() and tasks.seen == []
    state = read_state(tmp_path / "celula")
    assert "xtb: 6.6.1" in state["last_error"] and state["phase"] == "recusada"


def test_a_revoked_token_stops_the_cell(tmp_path: Path, central: Central) -> None:
    cell_id, token = central.new_cell()
    central.cells.revoke(cell_id)
    tasks = Tasks(threading.Event(), stop_after=99)
    loop, _client = _loop(tmp_path, central, token, tasks)

    assert loop.run() == EXIT_TOKEN
    assert read_state(tmp_path / "celula")["phase"] == "token recusado"


def test_a_new_cell_passes_the_admission_test_then_gets_work(
    tmp_path: Path,
) -> None:
    from semi_imperium.training.cells import ADMISSION_PASSED, ADMISSION_REFERENCES

    central = Central(tmp_path, references=True)
    cell_id, token = central.new_cell(admitted=False)
    tasks = Tasks(threading.Event(), stop_after=8)
    loop, client = _loop(tmp_path, central, token, tasks)

    assert loop.run() == EXIT_OK
    computed = [t.mol_id for t in tasks.seen]
    assert sorted(computed[:5]) == sorted(ADMISSION_REFERENCES)
    assert sorted(computed[5:]) == ["m0", "m1", "m2"]
    assert central.cells.get(cell_id).admission == ADMISSION_PASSED
    assert central.progress().ok == 3 + len(ADMISSION_REFERENCES)


def test_a_blocked_cell_waits_and_starts_once_admitted(
    tmp_path: Path, central: Central
) -> None:
    from semi_imperium.training.cells import ADMISSION_BLOCKED, ADMISSION_PASSED

    cell_id, token = central.new_cell(admitted=False)
    central.cells.set_admission(cell_id, ADMISSION_BLOCKED)
    tasks = Tasks(threading.Event(), stop_after=3)
    loop, client = _loop(tmp_path, central, token, tasks)
    phases: list[str] = []

    def admit_after_refusal(name: str, reply: Any) -> None:
        if name == "claim" and reply.status == 403:
            phases.append(read_state(tmp_path / "celula")["phase"])
            central.cells.set_admission(cell_id, ADMISSION_PASSED)

    client.on_call = admit_after_refusal

    assert loop.run() == EXIT_OK
    assert central.progress().ok == 3
    assert phases == ["registrada"]  # state written before the refused claim


def test_the_heartbeat_names_every_molecule_in_flight(
    tmp_path: Path, central: Central
) -> None:
    _cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=2)
    tasks.gate = threading.Event()
    loop, client = _loop(tmp_path, central, token, tasks)
    beats: list[list[str]] = []
    states: list[dict[str, Any]] = []

    def open_gate_after_a_full_beat(name: str, reply: Any) -> None:
        if name == "heartbeat" and len(client.calls[-1][1]) == 2:
            beats.append(client.calls[-1][1])
            states.append(read_state(tmp_path / "celula"))
            tasks.gate.set()  # type: ignore[union-attr]

    client.on_call = open_gate_after_a_full_beat

    assert loop.run() == EXIT_OK
    held = {
        b["attempt_id"]
        for n, b in client.calls
        if n == "result" and b.get("result") is not None
    }
    assert len(beats[0]) == 2 and set(beats[0]) <= held
    assert {w["mol_id"] for w in states[0]["busy"]} == {"m0", "m1"}
    assert states[0]["phase"] == "calculando"


def test_stopping_finishes_what_is_running_and_keeps_the_reserve(
    tmp_path: Path, central: Central
) -> None:
    _cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=1)  # stop after the first result
    loop, client = _loop(tmp_path, central, token, tasks)

    assert loop.run() == EXIT_OK

    assert len(tasks.seen) == 2  # the two running ones; none started after stop
    assert central.progress().ok == 2 and central.progress().reserved == 1
    assert len(central.queue.held_attempts(_cell_id)) == 1
    assert len(Reserve(tmp_path / "celula")) == 1


def test_leftovers_of_an_interrupted_run_are_wiped(
    tmp_path: Path, central: Central
) -> None:
    _cell_id, token = central.new_cell()
    leftover = tmp_path / "celula" / "work" / "crest" / "m9" / "crest_rotamers.xyz"
    leftover.parent.mkdir(parents=True)
    leftover.write_text("partial")
    tasks = Tasks(threading.Event(), stop_after=3)
    loop, _client = _loop(tmp_path, central, token, tasks)

    assert loop.run() == EXIT_OK
    assert not leftover.exists()


def test_the_token_is_never_written_anywhere(
    tmp_path: Path, central: Central, caplog: pytest.LogCaptureFixture
) -> None:
    _cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=3)
    tasks.fail = {"m1"}
    loop, client = _loop(tmp_path, central, token, tasks)
    client.fail_results = 1
    caplog.set_level(logging.DEBUG)

    assert loop.run() == EXIT_OK

    assert token not in caplog.text
    assert token not in repr(loop) and token not in repr(client)
    for path in (tmp_path / "celula").rglob("*"):
        if path.is_file():
            assert token not in path.read_text(errors="replace"), path
    state = json.loads((tmp_path / "celula" / "state.json").read_text())
    assert "token" not in state


def test_each_heartbeat_refreshes_the_last_contact_on_disk(
    tmp_path: Path, central: Central, monkeypatch: pytest.MonkeyPatch
) -> None:
    import itertools

    from semi_imperium.cell import loop as loop_module

    ticks = itertools.count()
    monkeypatch.setattr(loop_module, "_now", lambda: f"t{next(ticks):06d}")
    _cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=2)
    tasks.gate = threading.Event()  # both workers stay busy: no claims
    loop, client = _loop(tmp_path, central, token, tasks)
    contacts: list[str] = []

    def watch(name: str, _reply: Any) -> None:
        # Freeing the gate does not stop the loop at once: another heartbeat
        # may still go out with both workers busy, so record only the first 3.
        if name == "heartbeat" and len(client.calls[-1][1]) == 2 and len(contacts) < 3:
            contacts.append(read_state(tmp_path / "celula")["last_contact_at"])
            if len(contacts) == 3:
                tasks.gate.set()  # type: ignore[union-attr]

    client.on_call = watch

    assert loop.run() == EXIT_OK
    assert len(set(contacts)) == 3  # written after every heartbeat, not only claims
    assert contacts == sorted(contacts)


def test_finished_molecules_are_counted_and_listed_newest_first(
    tmp_path: Path, central: Central
) -> None:
    _cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=3)
    tasks.fail = {"m1"}
    loop, _client = _loop(tmp_path, central, token, tasks)

    assert loop.run() == EXIT_OK

    state = read_state(tmp_path / "celula")
    totals = state["totals"]
    assert (totals["session_ok"], totals["session_failed"]) == (2, 1)
    assert (totals["day_ok"], totals["day_failed"]) == (2, 1)
    recent = state["recent"]
    assert sorted(r["mol_id"] for r in recent) == ["m0", "m1", "m2"]
    assert recent == sorted(recent, key=lambda r: r["at"], reverse=True)
    failed = next(r for r in recent if r["mol_id"] == "m1")
    assert failed["ok"] is False and failed["error"] == "failed: crest timeout"
    assert failed["hof_kcal_mol"] is None
    done = next(r for r in recent if r["mol_id"] == "m0")
    assert done["ok"] is True and done["hof_kcal_mol"] == -12.5
    assert done["elapsed_s"] == 1.5 and done["smiles"] and done["attempt_id"]


def test_a_dead_worker_counts_as_a_failure(tmp_path: Path, central: Central) -> None:
    _cell_id, token = central.new_cell()
    stop = threading.Event()

    def crash(task: WorkerTask) -> Any:
        stop.set()
        raise RuntimeError("worker morto")

    tasks = Tasks(stop, stop_after=99)
    loop, _client = _loop(tmp_path, central, token, tasks)
    loop._task_fn = crash

    assert loop.run() == EXIT_OK

    state = read_state(tmp_path / "celula")
    assert state["totals"]["session_ok"] == 0
    assert state["totals"]["session_failed"] >= 1
    assert "RuntimeError: worker morto" in state["recent"][0]["error"]


def test_only_the_last_results_are_kept(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from semi_imperium.cell import loop as loop_module

    monkeypatch.setattr(loop_module, "RECENT_MAX", 2)
    central = Central(tmp_path, molecules=4)
    _cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=4)
    loop, _client = _loop(tmp_path, central, token, tasks)

    assert loop.run() == EXIT_OK

    state = read_state(tmp_path / "celula")
    assert len(state["recent"]) == 2
    assert state["totals"]["session_ok"] == 4


def test_a_restart_keeps_today_s_count_and_a_new_day_starts_over(
    tmp_path: Path, central: Central, monkeypatch: pytest.MonkeyPatch
) -> None:
    from semi_imperium.cell import loop as loop_module

    monkeypatch.setattr(loop_module, "_today", lambda: "2026-10-23")
    root = tmp_path / "celula"
    root.mkdir()
    old = {"date": "2026-10-23", "session_ok": 9, "day_ok": 9, "day_failed": 2}
    earlier = [{"mol_id": "antiga", "ok": True, "at": "t0"}]
    (root / "state.json").write_text(json.dumps({"totals": old, "recent": earlier}))
    _cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=3)
    loop, _client = _loop(tmp_path, central, token, tasks)

    assert loop.run() == EXIT_OK

    state = read_state(root)
    assert state["totals"]["session_ok"] == 3  # this session only
    assert (state["totals"]["day_ok"], state["totals"]["day_failed"]) == (12, 2)
    assert state["recent"][-1]["mol_id"] == "antiga"

    monkeypatch.setattr(loop_module, "_today", lambda: "2026-10-24")
    central.queue.ensure_seeded()
    loop, _client = _loop(tmp_path, central, token, Tasks(threading.Event(), 1))
    loop.stop.set()  # register, claim nothing, stop

    assert loop.run() == EXIT_OK

    totals = read_state(root)["totals"]
    assert totals["date"] == "2026-10-24"
    assert (totals["day_ok"], totals["day_failed"]) == (0, 0)


def test_the_state_follows_the_admission_without_a_restart(
    tmp_path: Path,
) -> None:
    from semi_imperium.training.cells import ADMISSION_REFERENCES

    central = Central(tmp_path, references=True)
    _cell_id, token = central.new_cell(admitted=False)
    tasks = Tasks(threading.Event(), stop_after=len(ADMISSION_REFERENCES) + 1)
    loop, client = _loop(tmp_path, central, token, tasks)
    admissions: list[str] = []

    def watch(name: str, _reply: Any) -> None:
        if name == "claim":
            admissions.append(read_state(tmp_path / "celula")["admission"])

    client.on_call = watch

    assert loop.run() == EXIT_OK

    assert admissions[0] == "pending"  # what the registration said
    assert read_state(tmp_path / "celula")["admission"] == "passed"


def test_a_refused_claim_shows_the_cell_blocked(
    tmp_path: Path, central: Central
) -> None:
    from semi_imperium.training.cells import ADMISSION_BLOCKED

    cell_id, token = central.new_cell(admitted=False)
    tasks = Tasks(threading.Event(), stop_after=99)
    loop, client = _loop(tmp_path, central, token, tasks)

    def stop_after_refusal(name: str, reply: Any) -> None:
        if name == "register":  # registered pending, blocked right after
            central.cells.set_admission(cell_id, ADMISSION_BLOCKED)
        if name == "claim" and reply.status == 403:
            tasks.stop.set()

    client.on_call = stop_after_refusal

    assert loop.run() == EXIT_OK
    assert read_state(tmp_path / "celula")["admission"] == "blocked"


def _restart(
    tmp_path: Path, central: Central, token: str, stop_after: int
) -> tuple[CellLoop, SpyClient, Tasks]:
    tasks = Tasks(threading.Event(), stop_after=stop_after)
    loop, client = _loop(tmp_path, central, token, tasks)
    return loop, client, tasks


def test_a_lost_central_does_not_stop_the_reserve_nor_a_failure_the_cell(
    tmp_path: Path,
) -> None:
    central = Central(tmp_path, molecules=6)
    _cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=6)
    tasks.fail = {"m2"}
    loop, client = _loop(tmp_path, central, token, tasks)

    def drop_after_the_first_claim(name: str, _reply: Any) -> None:
        if name == "claim":
            client.offline = True

    client.on_call = drop_after_the_first_claim

    assert loop.run() == EXIT_OK

    # All six computed with no central; nothing reached it.
    assert sorted(t.mol_id for t in tasks.seen) == [f"m{n}" for n in range(6)]
    assert central.progress().ok == 0
    assert Outbox(tmp_path / "celula").counts() == (6, 0)
    assert len(Reserve(tmp_path / "celula")) == 0

    # Back online, a restart delivers results and the failure's reason.
    again, _client, _tasks = _restart(tmp_path, central, token, 1)
    _tasks.stop.set()
    assert again.run() == EXIT_OK
    assert central.progress().ok == 5 and central.status("m2") == "rerun"


def test_a_restart_with_no_central_computes_the_reserve_on_disk(
    tmp_path: Path, central: Central
) -> None:
    _cell_id, token = central.new_cell()
    assert SpyClient(central, token).register(REGISTRATION).status == 200
    held = central.http.post(
        "/api/cell/claim",
        json={"count": 3, "reserve": True},
        headers={"Authorization": f"Bearer {token}"},
    ).json()["molecules"]
    assert len(held) == 3
    Outbox(tmp_path / "celula")  # creates the cell's folder
    Reserve(tmp_path / "celula").add(held)

    loop, client, tasks = _restart(tmp_path, central, token, 3)
    client.offline = True

    assert loop.run() == EXIT_OK

    assert sorted(t.mol_id for t in tasks.seen) == ["m0", "m1", "m2"]
    assert "claim" not in client.names()


def test_a_restart_keeps_the_reserve_at_the_central(
    tmp_path: Path, central: Central
) -> None:
    cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=1)
    loop, _client = _loop(tmp_path, central, token, tasks)
    assert loop.run() == EXIT_OK
    kept = central.queue.held_attempts(cell_id)
    assert kept

    again, client, _tasks = _restart(tmp_path, central, token, 1)
    assert again.run() == EXIT_OK

    assert set(client.calls[0][1]["keep_attempt_ids"]) == kept
    done = {b["attempt_id"] for n, b in client.calls if n == "result"}
    assert done <= kept  # the same attempts, not new ones


def test_each_finished_molecule_is_replaced_in_the_reserve(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr("semi_imperium.training.molecule_queue.CELL_RESERVE", 3)
    central = Central(tmp_path, molecules=6)
    cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=6)
    loop, client = _loop(tmp_path, central, token, tasks)
    held: list[int] = []

    def watch_the_cap(name: str, _reply: Any) -> None:
        if name == "claim":
            held.append(len(central.queue.held_attempts(cell_id)))

    client.on_call = watch_the_cap

    assert loop.run() == EXIT_OK

    assert central.progress().ok == 6
    assert max(held) == 3  # never past the reserve, and filled again and again
    assert client.names().count("claim") > 2


def test_what_the_dashboard_gave_back_leaves_the_reserve(
    tmp_path: Path, central: Central
) -> None:
    cell_id, token = central.new_cell()
    tasks = Tasks(threading.Event(), stop_after=99)
    tasks.gate = threading.Event()
    loop, client = _loop(tmp_path, central, token, tasks, workers=1)
    beats = 0
    given_back: set[str] = set()
    left: set[str] = set()

    def give_back_then_finish(name: str, _reply: Any) -> None:
        nonlocal beats, left
        if name != "heartbeat":
            return
        beats += 1
        if beats == 1:
            given_back.update(client.reserved_beats[-1])
            central.queue.release(cell_id)
        if beats == 3:
            left = given_back & set(loop.reserve.ids())
            tasks.stop.set()
            tasks.gate.set()  # type: ignore[union-attr]

    client.on_call = give_back_then_finish

    assert loop.run() == EXIT_OK
    assert given_back and not left
    assert len(tasks.seen) == 1  # only the one already running
