"""Figures of a running furnace: elements, blast from the top gas, use of heat and carbon (production.py, list 3p)."""
from pathlib import Path

import pytest

from bfmodel import load_case
from bfmodel.composition import composition
from bfmodel.compounds import compound_balance
from bfmodel.enthalpy import FORMATION
from bfmodel.massbalance import frac
from bfmodel.operating import default_inputs, model_overrides
from bfmodel.production import blast_from_gas, distribution, heat_use, iron_loss, measured_state, model_state

ROOT = Path(__file__).resolve().parent.parent


def setup(name, **change):
    case, _ = load_case(name)
    i = {**default_inputs(case), **change}
    return case, i, composition(case, i)


@pytest.mark.parametrize("n", ["A", "D"])
def test_shares_add_up(n):
    b = setup(n, slag_FeO=0.005)[2].balance
    d = distribution(b)
    assert all(sum(q.values()) == pytest.approx(1.0) for q in d.values())
    assert d["Fe"]["Slag"] > 0 and d["Fe"]["Top gas"] == 0


@pytest.mark.parametrize("n", ["A", "D"])
def test_iron_in_the_slag(n):
    case, i, q0 = setup(n)
    _, i1, q1 = setup(n, slag_FeO=0.01)
    b0, b1 = q0.balance, q1.balance
    assert iron_loss(b0)["slag"] == 0 and b1.slag_comp["FeO"] == pytest.approx(0.01) and b1.closure == pytest.approx(1.0)
    s = {x.name: x for x in b1.streams}
    assert s["Slag"].elements["Fe"] == pytest.approx(0.01 * s["Slag"].mass * frac("FeO", "Fe"))
    for e in b1.element_table():
        if e["element"] in ("Fe", "C", "O", "N", "H", "Si", "Mn"):
            assert e["outputs_kg_h"] == pytest.approx(e["inputs_kg_h"], rel=1e-6), e["element"]
    assert next(r for r in compound_balance(b1) if r["compound"] == "Fe total")["closure"] == pytest.approx(1.0)
    assert next(x.mass for x in b0.streams if x.name == "Hot metal") > s["Hot metal"].mass
    assert model_overrides(case, i1) == {}                                    # the 2D furnace does not change


@pytest.mark.parametrize("change", [{}, {"O2_enrichment": 3.0, "pci": 15.0, "oil": 0.0}])
def test_blast_comes_back_from_the_gas_of_the_balance(change):
    """The gas of the element balance was made with this blast; a blower that gives 5 % more has a leakage of 1 - 1/1.05."""
    case, i, q = setup("A", **change)
    o2 = 0.21 + i["O2_enrichment"] / 100
    r = blast_from_gas(q.balance, q.balance.top_gas, i["Fb"], o2)
    assert r["blast"] == pytest.approx(i["Fb"], rel=2e-3) and r["leak"] == pytest.approx(0.0, abs=2e-3)
    assert blast_from_gas(q.balance, q.balance.top_gas, 1.05 * i["Fb"], o2)["leak"] == pytest.approx(1 - 1 / 1.05, abs=2e-3)


@pytest.mark.parametrize("n, leak, heat", [("A", -0.038, 0.900), ("D", -0.002, 0.921)])
def test_journal_furnaces(n, leak, heat):
    case, i, q = setup(n)
    gas = case["mass_balance"]["outputs"]["top_gas_observed"]
    assert blast_from_gas(q.balance, gas, i["Fb"])["leak"] == pytest.approx(leak, abs=0.002)
    u = heat_use(case, q.balance, measured_state(q.balance, gas, 482.15, i["Fb"]), q.T, case["top"]["t0"])
    assert u["K_heat"] == pytest.approx(heat, abs=0.003) and 0.02 < u["losses"] / u["total"] < 0.07
    assert sum(u["useful"].values()) + u["top_gas"] + u["losses"] == pytest.approx(u["total"]) == pytest.approx(sum(u["inputs"].values()))


def test_carbon_coefficient_runs_from_co_to_co2():
    case, i, q = setup("A", limestone=0.0)
    top = dict(T=482.0, w=0.05, v=0.0)
    k = [heat_use(case, q.balance, model_state(q.balance, {**top, "x": 1 - e, "y": e}), q.T, 298.15)["K_carbon"] for e in (0.0, 0.5, 1.0)]
    low = FORMATION["CO"] / FORMATION["CO2"]
    assert k == pytest.approx([low, (1 + low) / 2, 1.0])


def test_no_heat_coefficient_when_heat_is_missing():
    """The 2D model with the heat data of 1967 lets the gas leave too hot: the balance says so instead of giving a good coefficient."""
    case, i, q = setup("A")
    u = heat_use(case, q.balance, model_state(q.balance, dict(T=616.0, x=0.262, y=0.169, w=0.055, v=0.0016)), q.T, case["top"]["t0"])
    assert u["losses"] < 0 and u["K_heat"] is None


def test_wrong_gas_is_refused():
    case, i, q = setup("A")
    for gas in (dict(CO=0.0, CO2=0.2, H2=0.0), dict(CO=0.6, CO2=0.4, H2=0.1)):
        with pytest.raises(ValueError):
            blast_from_gas(q.balance, gas, i["Fb"])


def test_page():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=120).run()
    assert not at.exception and not at.error
    use = next(d.value for d in at.dataframe if {"%", "Measured gas"} <= set(d.value.columns)).set_index("%")
    assert use.loc["Heat used", "Measured gas"] == "90.0" and float(use.loc["Heat used", "Gas of the 2D model"]) == pytest.approx(90.0, abs=4)
    first = next(d for d in at.dataframe if list(d.value.columns)[:2] == ["Element", "Hot metal"])
    assert first.value.set_index("Element").loc["Fe", "Slag"] == "–"
    at.number_input(key="in_A_feo").set_value(1.0).run()
    assert not at.exception
    t = next(d.value for d in at.dataframe if list(d.value.columns)[:2] == ["Element", "Hot metal"]).set_index("Element")
    assert t.loc["Fe", "Slag"] == "0.3"
    at.number_input(key="in_A_pg_CO").set_value(0.0).run()
    assert not at.exception and any("cannot be calculated" in e.value for e in at.error)
