import pandas as pd

from onca.subclonal.checks import load_s1
from scripts.validation.subclonal_s1_split import split_simulations


def _table() -> pd.DataFrame:
    rows = []
    for k, n in ((1, 46), (2, 21), (3, 20), (4, 19), (5, 20)):
        rows += [(f"S_{k}_{i}", k) for i in range(n)]
    rows += [("Sim_500_1", 2), ("X_clone_1", 1), ("X_clone_2", 3)]
    return pd.DataFrame(rows, columns=["sample", "clusters"])


EXCL = {"X_clone_1", "X_clone_2", "Sim_500_1"}


def test_split_excludes_clone_test_and_trial():
    out = split_simulations(_table(), EXCL, seed=1)
    assert not (EXCL & (set(out["tuning"]) | set(out["test"])))


def test_split_puts_30_clonal_in_test():
    t = _table()
    out = split_simulations(t, EXCL, seed=1)
    k = t.set_index("sample")["clusters"]
    assert sum(k[n] == 1 for n in out["test"]) == 30
    assert sum(k[n] == 1 for n in out["tuning"]) == 16
    for c, n in ((2, 21), (3, 20), (4, 19), (5, 20)):
        assert sum(k[x] == c for x in out["test"]) == n // 2
        assert sum(k[x] == c for x in out["tuning"]) == n - n // 2
    assert not set(out["test"]) & set(out["tuning"])


def test_split_is_deterministic():
    a = split_simulations(_table(), EXCL, seed=7)
    assert a == split_simulations(_table(), EXCL, seed=7)


def test_load_s1():
    s = load_s1()
    assert s.approval_commit == "17da5ce" and s.snv_grid == [50, 100, 200, 300, 500]
    assert s.seed == 20261209 and s.share_options == [0.05, 0.02]
