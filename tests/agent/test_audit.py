from datetime import UTC, date, datetime
from pathlib import Path

from onca.agent.audit import AuditLog


def fixed(day: int) -> datetime:
    return datetime(2026, 10, day, 12, 0, tzinfo=UTC)


def test_record_appends_one_line_per_entry_and_never_rewrites(tmp_path: Path) -> None:
    log = AuditLog(tmp_path, clock=lambda: fixed(1))
    first = log.record("report", "m", "ok", request={"a": 1}, response={"b": 2})
    path = tmp_path / "2026-10-01.jsonl"
    before = path.read_bytes()
    log.record("chat", "m", "blocked", reason="pasted identifier")
    after = path.read_bytes()
    assert after.startswith(before)  # append-only
    assert after.count(b"\n") == 2
    assert next(e.id for e in log.entries()) == first.id


def test_entries_by_day_and_get(tmp_path: Path) -> None:
    days = iter([fixed(1), fixed(2)])
    log = AuditLog(tmp_path, clock=lambda: next(days))
    a = log.record("report", "m", "ok")
    b = log.record("chat", "m", "error", reason="network")
    assert [e.id for e in log.entries(date(2026, 10, 2))] == [b.id]
    assert log.get(a.id) == a
    assert log.get("nope") is None


def test_empty_directory_has_no_entries(tmp_path: Path) -> None:
    assert AuditLog(tmp_path / "missing").entries() == []
