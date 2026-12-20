"""The faster 2D code (numpy rates, level-by-level species march, warm start) must give the
same numbers as the cell-by-cell reference code (kinetics.py)."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from bfmodel import kinetics as kn  # noqa: E402
from bfmodel import kinetics_vec as kv  # noqa: E402
from bfmodel import simulate2d  # noqa: E402
from bfmodel.config import load_case  # noqa: E402
from bfmodel.model2d import Furnace2D  # noqa: E402

RATES = ("R1", "R2", "R3", "R4", "R5", "R6")


@pytest.fixture(scope="module")
def solved():
    s = dict(ore_profile={"r": [0.0, 0.5, 1.0], "rel": [0.5, 1.1, 1.0]}, raceway_depth=1.35)
    case, kin = load_case("A")
    F = Furnace2D(case, kin, s)
    f = F.solve()
    return F, f, s


def _close(a, b):
    # equal up to round-off; rates below 1e-12 kgmol/m3 hr (e.g. CO2 rate where CO2 is gone) in absolute terms
    return np.allclose(a, b, rtol=1e-9, atol=1e-12)


def test_vector_rates_equal_scalar(solved):
    F, f, _ = solved
    st = {k: np.array(v) for k, v in f.data.items()}
    for shift in (0.0, 2.0, 80.0):
        a, b = F._rates(st, shift), F._rates_loop(st, shift)
        for k in RATES:
            assert _close(a[k], b[k]), k


def test_vector_rates_cover_all_branches():
    """Random states over the whole furnace range (both K1 tables, both R5 branches, fs, fl near 1)."""
    case, kin = load_case("D")
    F = Furnace2D(case, kin, dict(nr=4))
    rng = np.random.default_rng(1)
    n = (F.nz, F.nr)
    t = rng.uniform(450.0, 2000.0, n)
    st = dict(T=t + rng.uniform(0, 150, n), t=t, fs=rng.uniform(0, 1.0, n), fl=rng.uniform(0, 1.0, n),
              x=rng.uniform(0.15, 0.4, n), y=rng.uniform(0, 0.2, n), w=rng.uniform(0, 0.08, n),
              v=rng.uniform(0, 0.03, n), p=rng.uniform(1.4e4, 3e4, n),
              Nz=rng.uniform(500, 3000, n), Nr=rng.uniform(-200, 200, n))
    st["fs"][0, :] = 1.0
    st["fl"][1, :] = 1.0
    a, b = F._rates(st), F._rates_loop(st)
    for k in RATES:
        assert _close(a[k], b[k]), k


def test_vector_shift_equal_scalar():
    case, kin = load_case("A")
    rng = np.random.default_rng(2)
    x, y, w, v = (rng.uniform(0, 0.4, 200) for _ in range(4))
    T = rng.uniform(500, 2200, 200)
    for mode in ("consistent", "paper"):
        out = kv.shift_equilibrium(x, y, w, v, T, kin, mode)
        ref = np.array([kn.shift_equilibrium(*args, kin, mode) for args in zip(x, y, w, v, T)]).T
        assert np.allclose(np.array(out), ref, rtol=1e-12, atol=1e-14)


def test_species_march_equals_loop(solved):
    F, f, _ = solved
    st = {k: np.array(v) for k, v in f.data.items()}
    R = {k: st[k].copy() for k in RATES}
    _, _, flows = F._flow(st, F._species_sources({**R, "R7": st["R7"]})["tot"])
    R1, R2 = {k: v.copy() for k, v in R.items()}, {k: v.copy() for k, v in R.items()}
    ca, r7a, na = F._species(flows, R1, st["T"], st["t"])
    qa = F._dq4_closure.copy()
    cb, r7b, nb = F._species_loop(flows, R2, st["T"], st["t"])
    for k in ca:
        assert np.allclose(ca[k], cb[k], rtol=1e-12, atol=1e-15)
    assert np.allclose(r7a, r7b, rtol=1e-9, atol=1e-12)
    assert np.allclose(na, nb, rtol=1e-12)
    assert np.allclose(qa, F._dq4_closure, rtol=1e-12, atol=1e-9)
    for k in RATES:
        assert _close(R1[k], R2[k]), k


def test_warm_start_same_solution(solved):
    F, f, s = solved
    s2 = dict(s, t_solution_loss=1283.0)
    cold = simulate2d("A", settings=s2)
    warm = simulate2d("A", settings=s2, init=f)
    assert cold.meta["converged"] and warm.meta["converged"] and warm.meta["warm_start"]
    assert warm.meta["iterations"] < cold.meta["iterations"]
    assert warm.meta["top_gas"]["T"] == pytest.approx(cold.meta["top_gas"]["T"], abs=1.0)
    assert warm.meta["top_gas"]["x"] == pytest.approx(cold.meta["top_gas"]["x"], abs=1e-3)
    assert np.max(np.abs(warm["T"] - cold["T"])) < 10.0
    assert np.max(np.abs(warm["fs"] - cold["fs"])) < 0.01
