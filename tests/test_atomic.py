from pathlib import Path

import pytest

from onca.atomic import write_directory


def test_replaces_old_contents_atomically(tmp_path: Path) -> None:
    final = tmp_path / "figures"
    write_directory(final, lambda d: (d / "a.txt").write_text("1"))
    write_directory(final, lambda d: (d / "b.txt").write_text("2"))
    assert sorted(p.name for p in final.iterdir()) == ["b.txt"]
    assert not [p for p in tmp_path.iterdir() if p.name.startswith(".")]


def test_failure_keeps_previous_and_cleans_up(tmp_path: Path) -> None:
    final = tmp_path / "figures"
    write_directory(final, lambda d: (d / "a.txt").write_text("1"))

    def boom(d: Path) -> None:
        (d / "x").write_text("x")
        raise RuntimeError("boom")

    with pytest.raises(RuntimeError):
        write_directory(final, boom)
    assert (final / "a.txt").read_text() == "1"
    assert not [p for p in tmp_path.iterdir() if p.name.startswith(".")]
