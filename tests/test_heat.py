"""Corrected heat data (enthalpy.py, heat_data = "corrected") and the heat balance of the whole furnace."""
import sys
from pathlib import Path

import numpy as np
import pytest

from bfmodel import enthalpy as en, kinetics_vec as kv, load_case, raceway as rw, simulate2d
from bfmodel.heatbalance import furnace_balance, heat_balance
from bfmodel.model2d import Furnace2D
from bfmodel import shen2015 as sh
from bfmodel.moisture import moisture_data
from bfmodel.operating import CORRECTED_2D, CORRECTED_KINETICS, carbon_check, charged_reduction, corrected_overrides, default_inputs, ore_profile
from bfmodel.ores import ore_data, separate
from bfmodel.shen2015 import burden_flow_settings
from bfmodel.validation import compare, load_paper_points
from bfmodel.zones2d import boundary_depth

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
        Furnace2D(case, kin, {"heat_data": "x"})
    with pytest.raises(ValueError, match="corrected"):
        furnace_balance(case, kin, simulate2d("A"))


@pytest.mark.parametrize("q, wet, ores", [("A", False, False), ("D", False, False), ("A", True, True)])
def test_burden_flow_and_liquid(q, wet, ores):
    """Start setting of the page Model: solids to the raceway, liquid apart, gas at the flame temperature."""
    case0, inp = load_case(q)[0], default_inputs(load_case(q)[0])
    if wet:
        inp["moisture"] = moisture_data()
    if ores:
        inp["materials"] = separate(ore_data())
    o = corrected_overrides(case0, inp, raceway=True)
    case, kin = load_case(q, o)
    assert case["operation"]["T_tuyere_gas"] == pytest.approx(rw.flame_temperature(rw.feed(case["operation"], case["raceway"]), case["raceway"]))
    f = simulate2d(q, o, settings={**burden_flow_settings(ore_profile()), **S})
    assert f.meta["converged"]
    h, b, bd = heat_balance(case, kin, f), furnace_balance(case, kin, f), f.meta["burden"]
    assert h["closure"] == pytest.approx(1.0, abs=0.002)
    assert sum(b["outputs"].values()) + b["remainder"] == pytest.approx(b["total_in"])
    assert abs(b["remainder"]) < (0.08 if ores else 0.06) * b["total_in"]            # the assumed separate ores need more heat
    m = Furnace2D(case, kin, f.meta["settings"])
    # carbon and oxygen: charged = used + left at the tuyeres
    used = 12 * np.sum(f["V"] * (f["R2"] + f["R3"] + f["R6"]))
    assert bd["coke"] + used == pytest.approx(m.stock.carbon.sum(), rel=5e-3)
    taken = np.sum(f["V"] * (f["R1"] + f["R3"] + f["R5"]))
    assert 3 * (m.stock.fe2.sum() * (1 - m.fs0) - f.meta["oxide_left"]) == pytest.approx(taken, rel=2e-3)
    # measured top gas 209 C; dry charge too hot, with typical moisture close to it
    assert f.meta["top_gas"]["T"] - 273.15 == pytest.approx(209 if wet else 262, abs=15)


@pytest.mark.parametrize("q", ["A", "D"])
def test_cohesive_zone_with_the_rate_equation_of_gasification(q):
    """The rate equation alone, without the gas of the hearth and with the shift at equilibrium. The zone lies where the burden of the journal's curve reaches 1200 C, and the heat losses agree with the operating data."""
    from validate_heat import depth_of, losses_from_data
    o, flow = corrected_overrides(load_case(q)[0], raceway=True), burden_flow_settings(ore_profile())
    switch, rate = simulate2d(q, o, settings={**flow, **S}), simulate2d(
        q, o, CORRECTED_KINETICS, {**flow, **CORRECTED_2D, "hearth_gas": False, "shift": "equilibrium"})
    assert rate.meta["converged"]
    axis = lambda f, T: boundary_depth(f, T)[0]                                       # noqa: E731
    assert axis(rate, 1473.0) < axis(switch, 1473.0) - 0.8                            # higher, and thicker than about 1 m
    assert axis(rate, 1673.0) - axis(rate, 1473.0) > 1.3
    assert depth_of(rate.z, rate.mean("t"), 1473.0) == pytest.approx(depth_of(*load_paper_points(q)["t"], 1473.0), abs=0.7)
    gas_T = lambda f: next(r["mae"] for r in compare(f.mean_profile(), q) if r["variable"] == "T")       # noqa: E731
    assert gas_T(rate) < 0.8 * gas_T(switch)
    b = furnace_balance(*load_case(q, o, CORRECTED_KINETICS), rate)
    assert b["remainder"] + b["outputs"]["Wall loss above the tuyeres"] == pytest.approx(losses_from_data(q), abs=8)


@pytest.mark.parametrize("q", ["A", "D"])
def test_gas_of_the_hearth_and_shift_on_the_ore(q):
    """Carbon and oxygen of the whole furnace close with the top gas alone; the gas use comes closer to the measured one."""
    case0 = load_case(q)[0]
    o, flow = corrected_overrides(case0, raceway=True), burden_flow_settings(ore_profile())
    f = simulate2d(q, o, CORRECTED_KINETICS, {**flow, **CORRECTED_2D})
    old = simulate2d(q, o, CORRECTED_KINETICS, {**flow, **CORRECTED_2D, "hearth_gas": False, "shift": "equilibrium"})
    case, kin = load_case(q, o, CORRECTED_KINETICS)
    assert f.meta["converged"] and heat_balance(case, kin, f)["closure"] == pytest.approx(1.0, abs=0.002)
    tg, op = f.meta["top_gas"], case["operation"]
    assert f.meta["hearth_CO"] == pytest.approx(3 * f.meta["oxide_left"] + op["side_CO"], rel=0.01)
    # oxygen of the top gas = blast and its moisture + ore + limestone + SiO2, MnO, P2O5; psi: all hydrogen, burnt to nothing at the tuyeres
    m = Furnace2D(case, kin, f.meta["settings"])
    r = rw.feed(op, case["raceway"])
    lime = 2 * float(np.sum(f["V"] * f["R4"]))
    ore = 3 * float(m.stock.fe2.sum()) * (1 - m.fs0)
    out = tg["F"] / 22.4 * (tg["x"] + 2 * tg["y"] + tg["v"])
    assert out == pytest.approx(2 * r["O2"] + r["H2O"] + ore + lime + op["side_CO"], rel=0.01)
    seen = case0["mass_balance"]["outputs"]["top_gas_observed"]
    eta = lambda g: g["y"] / (g["x"] + g["y"])                                       # noqa: E731
    want = seen["CO2"] / (seen["CO"] + seen["CO2"])
    assert abs(eta(tg) - want) < min(0.045, abs(eta(old.meta["top_gas"]) - want) - 0.01)
    c = carbon_check(case0, default_inputs(case0), f)
    assert c["ratio"] == pytest.approx(1.0, abs=0.06)
    # depth where the mean burden passes 1200 C: A as in the journal's curve, D 1.0 m higher
    from validate_heat import depth_of
    assert depth_of(f.z, f.mean("t"), 1473.0) == pytest.approx(depth_of(*load_paper_points(q)["t"], 1473.0), abs=0.3 if q == "A" else 1.1)


def test_shift_on_the_ore():
    """Pellet bed of Kemppainen et al. (2014): the ore makes H2 at 500 C, the gas alone does not; the published rates are slower than the bed."""
    from shift_lab_check import bed
    _, h, equilibrium = bed()
    assert 0.01 < h[-1] < equilibrium and 0.04 < equilibrium < 0.06        # measured: 4 to 6 % and nearly equilibrium
    assert bed(on_ore=False)[1][-1] < 1e-4
    with pytest.raises(ValueError):
        simulate2d("A", settings={"shift": "on ore"})
    kin, T = load_case("A")[1], np.full(3, 900.0)
    hem, wus, iron = kv.shift_on_ore(T, T, np.full(3, 1.5e4), np.array([0.0, 1 / 3, 1.0]), 0.3, 1000.0, kin)
    assert 0 < hem and 0 < wus < iron                                     # metallic iron is the fastest


def test_liquid_carries_its_heat_of_fusion():
    """Everything melts at once: solid heat + heat of fusion = heat of the liquid."""
    b = en.Burden(np.array([10.0]), np.array([1.0]), np.array([0.0]), np.array([300.0]), en.gangue_shares(load_case("A")[0]), (1473.0, 1673.0))
    a = (np.array([1600.0]), np.array([0.8]), np.array([1.0]), np.array([0.0]))
    assert b.heat(*a, molten=1.0)[0] - b.heat(*a, molten=0.0)[0] == pytest.approx(b.heat(*a, parts=True, molten=1.0))
    hot = (np.array([1700.0]), *a[1:])
    assert b.heat(*hot)[0] == pytest.approx(b.heat(*hot, molten=1.0)[0])                 # above the melting range both descriptions agree


def test_shen_2015_uses_its_own_coke():
    m = Furnace2D(*(lambda c, k, s: (c, k, {**s, **S}))(*sh.build(sh.config(sh.config()["settings"]["flow"]))))
    assert m.stock.carbon.sum() == pytest.approx(1000 * sh.config()["operation"]["coke"] * sh.balance(sh.config())["hot_metal"], rel=5e-3)


def test_page_with_corrected_heat():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=120).run()
    whole = lambda: any("whole furnace" in m.value for m in at.markdown)            # noqa: E731
    assert at.session_state["in_A_heat"] == "Corrected" and at.session_state["in_A_bed"] == "Burden flow and liquid"      # the start setting
    assert not at.exception and not at.error and not at.warning and whole()
    at.session_state["in_A_bed"] = "Mixed"
    at.run()
    assert not at.exception and not at.error and whole()
    at.session_state["in_A_bed"] = "Burden flow and liquid"
    at.session_state["in_A_heat"] = "Muchi (1967)"
    at.run()
    assert not at.exception and not at.error and not whole()
