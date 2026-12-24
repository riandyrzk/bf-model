"""Indonesian raw materials (data/materials_indonesia.yaml, README list 3h)."""
import pytest

from bfmodel import load_case, simulate2d
from bfmodel.composition import composition
from bfmodel.massbalance import ELEMENTS, compute
from bfmodel.operating import (ORES, air_moisture, balance_case, carbon_check, default_inputs, indonesian_inputs,
                               model_overrides, predicted_balance)


def test_same_analyses_change_nothing():
    """Materials equal to those of the file must give the file's own operating point."""
    case, _ = load_case("A")
    comp = case["mass_balance"]["compositions"]
    d = {**default_inputs(case), "materials": dict(compositions={**{k: comp["ore"] for k in ORES}, "coke": comp["coke"]},
                                                   coal=case["raceway"]["coal"], coal_ash=case["hearth"]["coal_ash"])}
    o = model_overrides(case, d)
    for block in ("operation", "burden", "top"):
        for k, v in o[block].items():
            assert v == pytest.approx(case[block].get(k, 0.0), rel=1e-6, abs=1e-9), (block, k)


def test_iron_follows_the_analysis_of_each_ore():
    case, _ = load_case("A")
    d, _ = indonesian_inputs(case)
    m, comp = d["materials"]["compositions"], case["mass_balance"]["compositions"]
    fe_mn = case["mass_balance"]["inputs"]["mn_ore"] / 1e3 * comp["mn_ore"]["TFe"]
    b = default_inputs(case)
    fe1 = sum(d[k] * m[k]["TFe"] for k in ORES) + fe_mn
    fe0 = sum(b[k] for k in ORES) * comp["ore"]["TFe"] + fe_mn
    assert model_overrides(case, d)["operation"]["FmH"] == pytest.approx(case["operation"]["FmH"] * fe1 / fe0)


def test_crystal_water_leaves_as_steam_and_elements_close():
    case, _ = load_case("A")
    d, charge = indonesian_inputs(case)
    b = composition(case, d, **charge).balance
    mass = {s.name: s.mass for s in b.streams}
    assert mass["Steam from the ore"] == pytest.approx(1e3 * d["lump_ore"] * 0.0958)
    assert b.closure == pytest.approx(1.0, abs=1e-9) and not b.meta["warnings"]
    for e in ELEMENTS:
        i, o = (sum(s.elements.get(e, 0.0) for s in b.streams if s.kind == k) for k in ("in", "out"))
        assert o == pytest.approx(i, rel=1e-6, abs=1e-3), e
    dry = {**d, "materials": {**d["materials"], "compositions": {
        k: {q: v for q, v in c.items() if q != "LOI"} for k, c in d["materials"]["compositions"].items()}}}
    assert predicted_balance(case, dry).top_gas == pytest.approx(predicted_balance(case, d).top_gas)
    # Table 4 route: the steam is an output there too
    assert any(s.name == "Steam from the ore" for s in compute(balance_case(case, d)).streams)


def test_air_moisture():
    assert air_moisture(27.1, 0.81) == pytest.approx(23.7, abs=0.2)
    assert air_moisture(27.1, 0.0) == 0.0


def test_start_values_are_a_consistent_operating_point():
    """Coke and coal cover the carbon this blast burns, and the slag is like the one sold in Cilegon."""
    case, _ = load_case("A")
    d, charge = indonesian_inputs(case)
    f0 = simulate2d("A")
    f = simulate2d("A", model_overrides(case, d), init=f0)
    assert f.meta["converged"]
    ratio = carbon_check(case, d, f)["ratio"] / carbon_check(case, default_inputs(case), f0)["ratio"]
    assert ratio == pytest.approx(1.0, abs=0.02)
    q = composition(case, d, **charge)
    assert 1.1 < q.basicity["B2"] < 1.4 and q.slag_analysed["Al2O3"] == pytest.approx(0.155, abs=0.02)
