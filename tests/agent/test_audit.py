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


def test_malformed_lines_skipped_entries_and_get_dont_raise(tmp_path: Path) -> None:
    """A valid entry, a truncated JSON, and garbage → read() returns valid + unreadable=2."""
    log = AuditLog(tmp_path, clock=lambda: fixed(1))
    valid = log.record("report", "m", "ok")
    path = tmp_path / "2026-10-01.jsonl"

    # Append a truncated JSON line and garbage
    with path.open("a", encoding="utf-8") as f:
        f.write('{"id": "broken"\n')
        f.write("not json at all\n")

    # read() should skip malformed lines and count them
    read_result = log.read()
    assert len(read_result.entries) == 1
    assert read_result.entries[0].id == valid.id
    assert read_result.unreadable == 2

    # entries() should return only valid entries
    entries = log.entries()
    assert len(entries) == 1
    assert entries[0].id == valid.id

    # get() should work without raising
    assert log.get(valid.id) == valid


def test_non_utf8_file_skipped(tmp_path: Path) -> None:
    """A non-UTF-8 file is skipped; other files still read."""
    log = AuditLog(tmp_path, clock=lambda: fixed(1))
    valid = log.record("report", "m", "ok")

    # Write a non-UTF-8 file
    bad_path = tmp_path / "2026-10-02.jsonl"
    bad_path.write_bytes(b"\xff\xfe invalid utf-8\n")

    # read(day) for the bad day should count 1 unreadable
    read_result = log.read(date(2026, 10, 2))
    assert len(read_result.entries) == 0
    assert read_result.unreadable == 1

    # read all should skip the bad file and still get the valid entry
    read_all = log.read()
    assert len(read_all.entries) == 1
    assert read_all.entries[0].id == valid.id


def test_torn_tail_repair(tmp_path: Path) -> None:
    """Write entry, append partial line without newline, then record() new entry → readable."""
    log = AuditLog(tmp_path, clock=lambda: fixed(1))
    first = log.record("report", "m", "ok")
    path = tmp_path / "2026-10-01.jsonl"

    # Manually append a partial line (torn write)
    with path.open("a", encoding="utf-8") as f:
        f.write('{"id": "torn"')  # no newline

    # Record a new entry - should prefix with \n to separate from torn line
    second = log.record("chat", "m", "ok")

    # Both entries should be readable; torn line still unreadable
    entries = log.entries()
    assert len(entries) == 2
    assert [e.id for e in entries] == [first.id, second.id]

    read_result = log.read()
    assert len(read_result.entries) == 2
    assert read_result.unreadable == 1  # the torn line


def test_round_trip_request_response(tmp_path: Path) -> None:
    """Record with request/response dicts → get(id) returns them equal."""
    log = AuditLog(tmp_path, clock=lambda: fixed(1))
    req = {"model": "claude-opus-5-5", "messages": [{"role": "user", "content": "hi"}]}
    resp = {"content": [{"type": "text", "text": "hello"}], "stop_reason": "end_turn"}
    entry = log.record("chat", "m", "ok", request=req, response=resp)

    # Get by ID
    retrieved = log.get(entry.id)
    assert retrieved is not None
    assert retrieved.request == req
    assert retrieved.response == resp

    # Each line in the file is valid JSON
    import json

    path = tmp_path / "2026-10-01.jsonl"
    for line in path.read_text().splitlines():
        if line.strip():
            json.loads(line)  # should not raise


def test_clock_must_be_timezone_aware(tmp_path: Path) -> None:
    """If clock returns naive datetime, record() raises ValueError."""
    log = AuditLog(tmp_path, clock=lambda: datetime(2026, 10, 1, 12, 0))
    try:
        log.record("report", "m", "ok")
        raise AssertionError("Expected ValueError for naive datetime")
    except ValueError as e:
        assert "timezone-aware" in str(e)
