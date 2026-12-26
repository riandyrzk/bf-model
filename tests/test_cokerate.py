"""Coke rate from the carbon and heat balance of the 2D model (cokerate.py)."""
from pathlib import Path

import pytest

from bfmodel import load_case, simulate2d
from bfmodel.cokerate import WALL, carbon_demand, first_guess, solve_coke_rate
from bfmodel.energy import energy_and_co2, model2d_co2
from bfmodel.heatbalance import furnace_balance
from bfmodel.moisture import moisture_data
from bfmodel.operating import CORRECTED_2D, CORRECTED_KINETICS, corrected_overrides, default_inputs, ore_profile
from bfmodel.shen2015 import burden_flow_settings

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module", params=["A", "D"])
def result(request):
    return request.param, solve_coke_rate(request.param)


def test_both_balances_close_and_agree_with_the_measured_coke_rate(result):
    furnace, q = result
    case0, _ = load_case(furnace)
    assert q.converged
    hm = {k: v * q.hot_metal for k, v in q.comp.hot_metal.items()}
    c = carbon_demand(case0, q.inputs, q.field, hm)
    assert c["used"] / c["supplied"] == pytest.approx(1.0, abs=1e-3)
    assert q.balance["remainder"] + q.balance["outputs"][WALL] == pytest.approx(q.balance["loss_journal"], abs=1.0)
    measured = 1e6 * default_inputs(case0)["coke"] / case0["mass_balance"]["outputs"]["hot_metal_observed"]
    assert q.coke_rate == pytest.approx(measured, rel=0.07)               # nothing fitted; 3 and 5 % too high
    # element balance and 2D model now give the same carbon, so the same total CO2 (the 2D one leaves out Si, Mn, P and the hearth)
    e = energy_and_co2(q.case, q.comp.balance)
    assert model2d_co2(q.field, q.hot_metal)["total"] == pytest.approx(e["total"], rel=0.03)


def test_a_run_from_the_beginning_gives_the_same_balances(result):
    """The search starts every run from the one before; that must not decide the answer."""
    furnace, q = result
    over = corrected_overrides(load_case(furnace)[0], q.inputs)
    f = simulate2d(furnace, over, CORRECTED_KINETICS, CORRECTED_2D)
    hm = {k: v * q.hot_metal for k, v in q.comp.hot_metal.items()}
    slag = next(s.mass for s in q.comp.balance.streams if s.name == "Slag")
    b = furnace_balance(*load_case(furnace, over, CORRECTED_KINETICS), f, hm, q.comp.T, slag=slag)
    assert b["remainder"] + b["outputs"][WALL] == pytest.approx(q.loss, abs=2.0)


def test_typed_coke_and_blast_do_not_matter():
    case, _ = load_case("A")
    b = default_inputs(case)
    assert first_guess(case, {**b, "coke": 5.0, "Fb": 9000.0}) == first_guess(case, b)
    assert first_guess(case, b)["coke"] == pytest.approx(b["coke"]) and first_guess(case, b)["Fb"] == pytest.approx(b["Fb"])
    more = first_guess(case, {**b, **{k: 2 * b[k] for k in ("sinter", "lump_ore", "pellet", "oil")}})
    assert more["coke"] == pytest.approx(2 * b["coke"]) and more["Fb"] == pytest.approx(2 * b["Fb"])


def test_direction_of_the_effects(result):
    furnace, q = result
    if furnace != "A":
        pytest.skip("one furnace is enough")
    b = default_inputs(load_case("A")[0])
    ask = lambda change, loss=None: solve_coke_rate("A", {**b, **change}, loss=loss, init=q.field)      # noqa: E731
    assert ask({"T_blast": b["T_blast"] + 100}).coke_rate < q.coke_rate - 3
    assert ask({}, q.loss + 20).coke_rate > q.coke_rate + 5
    wet = ask({"moisture": moisture_data()})
    assert wet.converged and wet.coke_rate > q.coke_rate and wet.field.meta["top_gas"]["T"] < q.field.meta["top_gas"]["T"] - 30


def test_page_with_calculated_coke_rate():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=300).run()
    at.session_state["in_A_coke_by"] = "Calculated"
    at.run()
    assert not at.exception and not at.error
    text = next(m.value for m in at.markdown if "Calculated coke rate" in m.value)
    assert 480 < float(text.split("rate: ")[1].split(" kg")[0]) < 550
    assert at.session_state["in_A_bed"] == "Burden flow and liquid"


def test_burden_flow_and_liquid_gives_nearly_the_same_coke_rate():
    """The coke rate follows from the balances of the whole furnace, so the way the burden moves changes it little."""
    s = ore_profile()
    flow, mixed = (solve_coke_rate("A", settings=q) for q in (burden_flow_settings(s), s))
    assert flow.converged and mixed.converged
    assert flow.coke_rate == pytest.approx(mixed.coke_rate, rel=0.02)
