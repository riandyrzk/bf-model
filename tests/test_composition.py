"""Hot metal and slag composition (bfmodel/composition.py)."""
from pathlib import Path

import numpy as np
import pytest

from bfmodel import load_case
from bfmodel.composition import (LOG_EFFICIENCY, SOLUTES, carbon_saturation, composition, cross_check, log_sulphide_capacity,
                                 optical_basicity, partition_test, reference)
from bfmodel.operating import default_inputs, predicted_balance

ROOT = Path(__file__).resolve().parents[1]


def rate(b, name):
    return next(s.mass for s in b.streams if s.name == name)


@pytest.mark.parametrize("f", ["A", "D"])
def test_file_inputs_return_the_measured_hot_metal(f):
    case, _ = load_case(f)
    r = composition(case, default_inputs(case))
    for e, v in case["mass_balance"]["compositions"]["hot_metal"].items():
        assert r.hot_metal[e] == pytest.approx(v, rel=1e-6), e
    old = predicted_balance(case, default_inputs(case))         # rates used by the 1D and 2D models: unchanged
    assert rate(r.balance, "Hot metal") == pytest.approx(rate(old, "Hot metal"), rel=1e-6)
    assert rate(r.balance, "Slag") == pytest.approx(rate(old, "Slag"), rel=1e-3)
    assert r.slag["CaO"] / r.slag["SiO2"] == pytest.approx(old.slag_comp["CaO"] / old.slag_comp["SiO2"], rel=1e-6)


@pytest.mark.parametrize("f", ["A", "D"])
def test_slag_against_table_1(f):
    """Not fitted: main oxides, scaled to their own sum, against the measured slag."""
    case, _ = load_case(f)
    r, paper = composition(case, default_inputs(case)), case["mass_balance"]["compositions"]["slag"]
    ox = ("CaO", "SiO2", "Al2O3", "MgO")
    a, b = sum(r.slag[k] for k in ox), sum(paper[k] for k in ox)
    for k in ox:
        assert 100 * r.slag[k] / a == pytest.approx(100 * paper[k] / b, abs=4.5), k


@pytest.mark.parametrize("change", [{}, {"T_blast": 1450.0}, {"limestone": 0.0}, {"pci": 10.0, "coke": 60.0, "oil": 0.0}])
def test_every_element_closes(change):
    case, _ = load_case("A")
    r = composition(case, {**default_inputs(case), **change})
    assert not r.balance.meta["warnings"]
    assert r.balance.closure == pytest.approx(1.0, abs=1e-7)
    for row in r.balance.element_table():
        assert row["closure_pct"] == pytest.approx(100.0, abs=1e-4), row["element"]
    assert sum(r.slag.values()) < 1.0 and sum(r.slag_analysed.values()) == pytest.approx(1.0)


def test_directions():
    case, _ = load_case("A")
    b = default_inputs(case)
    r0 = composition(case, b)
    hot, lime = composition(case, b, T_hot_metal=r0.T + 50), composition(case, {**b, "limestone": 1.3 * b["limestone"]})
    assert hot.hot_metal["Si"] > r0.hot_metal["Si"] and hot.hot_metal["S"] < r0.hot_metal["S"]
    assert lime.basicity["B2"] > r0.basicity["B2"] and lime.LS > r0.LS and lime.hot_metal["S"] < r0.hot_metal["S"]
    assert composition(case, b, coke_S=0.012).hot_metal["S"] > r0.hot_metal["S"]
    assert composition(case, b, ore_P=0.0005).hot_metal["P"] < r0.hot_metal["P"]
    assert composition(case, {**b, "T_blast": b["T_blast"] + 50}).T > r0.T
    with pytest.raises(ValueError):
        composition(case, b, T_hot_metal=1550.0)
    ash = composition(case, {**b, "coke": 0.9 * b["coke"]})        # less coke ash, same flame: less Si
    assert ash.T_flame == pytest.approx(r0.T_flame) and 0.85 < ash.hot_metal["Si"] / r0.hot_metal["Si"] < 0.95


def test_relations():
    assert 100 * carbon_saturation(1773.0, {}) == pytest.approx(1.34 + 3.81)
    assert optical_basicity({"CaO": 1.0}) == pytest.approx(1.0)
    slag = {"CaO": 0.40, "SiO2": 0.35, "Al2O3": 0.15, "MgO": 0.08}
    assert -4.5 < log_sulphide_capacity(slag, 1773.0) < -3.0
    assert set(SOLUTES) < set(reference(load_case("A")[0])["hm"])


def test_cross_check_stays_as_documented():
    """README list 3g: furnace D predicted from furnace A [mass %]."""
    p = cross_check()["predicted"].hot_metal
    for e, v in {"C": 4.37, "Si": 0.74, "Mn": 0.89, "P": 0.12, "S": 0.061}.items():
        assert 100 * p[e] == pytest.approx(v, rel=0.03), e


def test_sulphur_partition_of_five_furnaces():
    """README list 3g: equilibrium x one efficiency for all furnaces; each predicted without its own data."""
    rows = {q["furnace"]: q for q in partition_test()}
    assert sum(q["log_ratio"] for q in rows.values()) / 5 == pytest.approx(LOG_EFFICIENCY, abs=0.001)
    for q in rows.values():
        assert q["LS"] == pytest.approx(q["LS_measured"], rel=0.16), q["furnace"]
    for n, S in {"A": 0.037, "D": 0.030, "Cardoso": 0.027, "Ma": 0.019}.items():
        assert rows[n]["S"] == pytest.approx(S, abs=0.0006), n


def test_silicon_level_is_not_a_function_of_temperature_between_furnaces():
    """README list 3g: why the Si level is taken from the literature and only its change is calculated."""
    q = np.genfromtxt(ROOT / "validation" / "jiao2017_furnaces.csv", delimiter=",", names=True, skip_header=1)
    assert len(q) == 21 and q["Si"].mean() == pytest.approx(0.434, abs=0.001)
    assert abs(np.corrcoef(q["T"], q["Si"])[0, 1]) < 0.15


def test_assumed_modern_data():
    from bfmodel.composition import assumed_point
    case, _ = load_case("A")
    b = default_inputs(case)
    c, ref, chem = assumed_point(case)
    r = composition(c, b, ref=ref, **chem)
    assert r.balance.closure == pytest.approx(1.0, abs=1e-7) and not r.balance.meta["warnings"]
    assert 100 * r.hot_metal["Si"] == pytest.approx(0.44, abs=0.005) and 0.005 < 100 * r.hot_metal["S"] < 0.04
    assert sum(r.hot_metal.values()) == pytest.approx(1.0)
    pci = composition(c, {**b, "pci": 15.0, "coke": 55.0, "oil": 0.0}, ref=ref, **chem)
    assert pci.balance.closure == pytest.approx(1.0, abs=1e-7)
    assert composition(case, b).hot_metal["Si"] == pytest.approx(0.0058)       # the 1967 data stay as they were
