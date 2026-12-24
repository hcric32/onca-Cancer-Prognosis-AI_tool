import os
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from multiprocessing import get_context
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


def _write_set(final: Path, who: str, pause: float = 0.0) -> None:
    def fill(d: Path) -> None:
        for i in range(5):
            (d / f"{who}{i}.txt").write_text(who)
            time.sleep(pause)

    write_directory(final, fill)


def _names(final: Path) -> list[str]:
    return sorted(p.name for p in final.iterdir())


WHOLE_SETS = [[f"{who}{i}.txt" for i in range(5)] for who in ("a", "b")]


def test_two_threads_never_mix_their_files(tmp_path: Path) -> None:
    final = tmp_path / "evidence"
    with ThreadPoolExecutor(2) as pool:
        jobs = [pool.submit(_write_set, final, who, 0.01) for who in ("a", "b")]
        for job in jobs:
            job.result()  # neither writer fails
    assert _names(final) in WHOLE_SETS
    assert [p.name for p in tmp_path.iterdir()] == ["evidence"]


def _write_many(final: Path, who: str) -> None:
    for _ in range(600):
        _write_set(final, who)


def test_two_processes_never_mix_their_files(tmp_path: Path) -> None:
    final = tmp_path / "evidence"
    with ProcessPoolExecutor(2, mp_context=get_context("spawn")) as pool:
        jobs = [pool.submit(_write_many, final, who) for who in ("a", "b")]
        for job in jobs:
            job.result()
    assert _names(final) in WHOLE_SETS
    assert [p.name for p in tmp_path.iterdir()] == ["evidence"]


def test_failed_swap_puts_the_previous_folder_back(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    final = tmp_path / "evidence"
    _write_set(final, "a")
    real = os.replace

    def refuse(src: Path, dst: Path) -> None:
        if ".tmp-" in Path(src).name:
            raise PermissionError("in use")
        real(src, dst)

    monkeypatch.setattr(os, "replace", refuse)
    with pytest.raises(PermissionError):
        _write_set(final, "b")
    assert _names(final) == WHOLE_SETS[0]
    assert [p.name for p in tmp_path.iterdir()] == ["evidence"]
