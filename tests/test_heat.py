"""Corrected heat data (enthalpy.py, heat_data = "corrected") and the heat balance of the whole furnace."""
import sys
from pathlib import Path

import numpy as np
import pytest

from bfmodel import enthalpy as en, load_case, raceway as rw, simulate2d
from bfmodel.heatbalance import furnace_balance, heat_balance
from bfmodel.model2d import Furnace2D
from bfmodel.operating import carbon_check, charged_reduction, corrected_overrides, default_inputs

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
S = {"heat_data": "corrected"}


@pytest.fixture(scope="module", params=["A", "D"])
def run(request):
    o = corrected_overrides(load_case(request.param)[0])
    return (request.param, *load_case(request.param, o), simulate2d(request.param, o, settings=S))


def test_gas_heat_agrees_with_the_flame_temperature_equation():
    """Eq. (91) of Muchi (1967) and the corrected Eq. (78) give one heat content; Eq. (78) as printed gives 19 % more."""
    case, kin = load_case("A")
    g = rw.gas(rw.feed(case["operation"], case["raceway"]))
    burning = sum(n * rw._h(s, 2200.0) for s, n in g.items())
    assert sum(n * float(en.h_gas(s, 2200.0)) for s, n in g.items()) == pytest.approx(burning, rel=1e-3)
    m = Furnace2D(case, kin, S)
    gi = m.gas_in
    assert gi["F"] * en.gas_mix(2200.0, gi["x"], gi["y"], gi["w"], gi["v"])[0] == pytest.approx(burning, rel=0.01)


def test_heat_contents_and_reaction_heats():
    # literature: iron as tapped at 1500 C about 1.3 MJ/kg, slag about 1.75 MJ/kg, graphite at 1500 C about 2.5 MJ/kg
    mj = lambda k: float(en.h_solid(k, 1773.15)[0]) * 4.184e-3      # noqa: E731
    assert mj("Fe_l") == pytest.approx(1.28, abs=0.05) and mj("slag_l") == pytest.approx(1.75, abs=0.06) and mj("C") == pytest.approx(2.5, abs=0.1)
    h = en.reaction_heats()
    assert h["R2"] == pytest.approx(h["R1_wus_to_fe"] * -1 + h["R3"])                    # Hess: FeO + CO, then C + CO2
    for a in ("hem_to_mag", "mag_to_wus", "wus_to_fe"):
        assert h[f"R1_{a}"] - h[f"R5_{a}"] == pytest.approx(h["R7"])
    b = en.Burden(np.array([10.0]), np.array([1.0]), np.array([500.0]), np.array([300.0]), en.gangue_shares(load_case("A")[0]), (1473.0, 1673.0))
    t = np.array([1550.0])
    f = lambda q: b.heat(q, np.array([0.6]), np.array([1.0]), np.array([400.0]))[0][0]          # noqa: E731
    assert b.heat(t, np.array([0.6]), np.array([1.0]), np.array([400.0]))[1][0] == pytest.approx((f(t + 1) - f(t - 1)) / 2, rel=1e-3)


def test_both_balances(run):
    q, case, kin, f = run
    assert f.meta["converged"]
    assert heat_balance(case, kin, f)["closure"] == pytest.approx(1.0, abs=0.001)
    # measured top gas 209 C (1967 data: 343 and 326 C)
    assert 235 < f.meta["top_gas"]["T"] - 273.15 < 265
    b = furnace_balance(case, kin, f)
    assert sum(b["outputs"].values()) + b["remainder"] == pytest.approx(b["total_in"])
    # all heat losses against those that the operating data of the journal leave (no model)
    from validate_heat import losses_from_data
    assert b["remainder"] + b["outputs"]["Wall loss above the tuyeres"] == pytest.approx(losses_from_data(q), abs=15)
    assert carbon_check(load_case(q)[0], default_inputs(load_case(q)[0]), f)["ratio"] == pytest.approx(1.0, abs=0.06)


def test_start_setting_and_limits():
    case, kin = load_case("A")
    assert Furnace2D(case, kin).s["heat_data"] == "1967" and charged_reduction(case) == pytest.approx(0.049, abs=0.001)
    with pytest.raises(ValueError, match="heat_data"):
        Furnace2D(case, kin, {**S, "burden_flow": "potential", "gas_flow": "layers", "raceway_depth": 1.35})
    with pytest.raises(ValueError, match="corrected"):
        furnace_balance(case, kin, simulate2d("A"))


def test_page_with_corrected_heat():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=120).run()
    at.session_state["in_A_heat"] = "Corrected"
    at.run()
    assert not at.exception and not at.error
    assert any("whole furnace" in m.value for m in at.markdown)
    at.session_state["in_A_bed"] = "Burden flow and liquid"
    at.run()
    assert not at.exception and not at.error
    assert any("corrected heat data" in c.value for c in at.caption)               # one mixed bed instead
    assert any("whole furnace" in m.value for m in at.markdown)
