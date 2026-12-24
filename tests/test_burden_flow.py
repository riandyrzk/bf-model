"""burden_flow: solids that flow to the raceway around a deadman, liquid apart (bfmodel/burden.py)."""
import sys
from pathlib import Path

import numpy as np
import pytest

from bfmodel import load_case, simulate2d
from bfmodel import shen2015 as sh
from bfmodel.heatbalance import heat_balance
from bfmodel.model2d import Furnace2D
from bfmodel.specific_heat import coke_and_ore
from bfmodel.zones2d import boundary_depth

APP = Path(__file__).resolve().parent.parent / "app"
sys.path.insert(0, str(APP))


@pytest.fixture(scope="module")
def field():
    return sh.run(setting="flow")


def test_settles_and_conserves(field):
    f, b, bd = field, sh.balance(sh.config()), field.meta["burden"]
    assert f.meta["converged"]
    # oxygen: what the ore lost is in the gas
    tg, gi = f.meta["top_gas"], f.meta["gas_in"]
    gain = (tg["F"] * (tg["x"] + 2 * tg["y"]) - gi["F"] * gi["x"]) / 22.4
    assert gain == pytest.approx(3 * (bd["oxygen_out"] - bd["H"] * b["fs0"]), rel=1e-3)
    # iron: all ore leaves, as solid or as liquid
    assert sum(bd["H_solid"]) + sum(bd["H_liquid"]) == pytest.approx(bd["H"], rel=1e-9)
    # carbon: coke charged = coke out + coke in the gas and the melt
    used = 12 * np.sum(f["V"] * (f["R2"] + f["R3"] + f["R6"]))
    assert bd["coke"] + used == pytest.approx(1000 * sh.config()["operation"]["coke"] * b["hot_metal"], rel=5e-3)
    # volume: charged = melted + gasified + out through the raceway
    assert abs(bd["volume_error"]) < 1e-3
    case, kin, _ = sh.build(sh.config(sh.config()["settings"]["flow"]))
    h = heat_balance(case, kin, f)
    assert h["closure"] == pytest.approx(1.0, abs=0.01)
    assert h["outputs"]["Liquid at tuyeres"] > h["outputs"]["Burden at tuyeres"] > 0


def test_flow_pattern(field):
    f = field
    v = np.hypot(f["solid_down"], f["solid_out"])
    assert v[0].std() < 0.05 * v[0].mean()                              # even at the stock line
    k = np.searchsorted(f.z, 21.0)
    assert v[k].mean() < 0.4 * v[0].mean()                              # slow below the cohesive zone
    assert np.array(f.meta["burden"]["solid"])[:6].sum() == 0           # out only through the raceway
    dead = f["deadman"] > 0
    assert dead[-1, 0] and not dead[:, -1].any() and not dead[f.z < 20].any()


def test_closer_to_the_journal(field):
    a = {r["variable"]: r["pct_range"] for r in sh.errors(sh.run())}
    b = {r["variable"]: r["pct_range"] for r in sh.errors(field)}
    for k in ("Ts", "wCO", "eta", "MFcoke", "MFore"):
        assert b[k] < a[k] - 2, k
    p = sh.field_points()["Ts"]
    p = p[np.abs(p[:, 2] - 2240) < 1]                                   # line of 2240 K, below the cohesive zone
    assert abs(np.mean(sh.at(field, field["t"], p[:, 0], p[:, 1]) - 2240)) < 250
    up, low = boundary_depth(field, 1473.0), boundary_depth(field, 1673.0)
    assert low[0] - up[0] < 3.0 and abs(up[0] - 16.2) < 1.0             # journal: 2.3 m thick on the axis, from 16.2 m
    assert np.all(np.diff(up) > 0) and np.all(np.isfinite(low))         # inverted V; all ore molten above the tuyeres


def test_plain_plug_flow_carries_the_same_amounts():
    """One pass through the furnace without reactions: nothing is lost."""
    m = Furnace2D(*sh.build(sh.config(sh.config()["settings"]["flow"])))
    b = m.burden
    b.flow()
    zero = {k: np.zeros((m.nz, m.nr)) for k in ("R1", "R2", "R3", "R4", "R5", "R6")}
    s = b.march(zero, np.full((m.nz, m.nr), 500.0))
    assert np.sum(s["H"][-1] * b.leave) == pytest.approx(b.H0.sum())
    assert np.sum(s["C"][-1] * b.leave) == pytest.approx(b.C0.sum())
    s = b.march(zero, np.full((m.nz, m.nr), 1573.0))                    # half of the ore melts
    assert np.sum(s["Hl"][-1]) == pytest.approx(0.5 * b.H0.sum())


def test_furnace_of_the_simulator():
    s = sh.burden_flow_settings({})
    assert "heat_exchange" not in s and s["liquid"] == {"area": "niu", "heat": 1.0}
    f = simulate2d("A", settings=s)
    assert f.meta["converged"]
    assert heat_balance(*load_case("A"), f)["closure"] == pytest.approx(1.0, abs=0.01)


def test_specific_heat_of_coke():
    """Coke as carbon (Yagi & Muchi 1970), ore the rest: the charge keeps the specific heat of Muchi (1967)."""
    t, share, ab = np.array([300.0, 900.0, 1273.0, 1274.0, 1500.0, 2200.0]), 0.2345, (0.1897, 3.147e-5)
    ore, coke = coke_and_ore(t, ab, share)
    np.testing.assert_allclose((1 - share) * ore + share * coke, ab[0] + ab[1] * t)
    h = lambda T: coke_and_ore(T, ab, share)[1] * T                     # noqa: E731
    assert h(1273.15) - h(273.15) == pytest.approx(352.3, abs=0.1)      # mean 0.352 from 0 to 1000 C, as printed
    assert (h(1501.0) - h(1500.0)) == pytest.approx(0.454, abs=0.005) and np.all(np.diff(coke * t) > 0)


def test_coke_keeps_its_heat_exchange():
    """fusion_of = "ore": the factor for hot burden acts on the share of the ore only; coke has its own factor, 0.3."""
    cfg = sh.config(sh.config()["settings"]["flow"])
    q = {}
    for who in ("ore", "all"):
        cfg["heat_exchange"]["fusion_of"] = who
        m = Furnace2D(*sh.build(cfg))
        st = m.initial_state()
        st["t"][:] = 1800.0
        m.burden.initial(st)
        fo = m.burden.bed()[0]
        seen = {}
        m._energy_liquid = lambda *a, seen=seen: seen.update(ah=a[9])
        flows = m._flow(st, np.zeros((m.nz, m.nr)))[2]
        zero = np.zeros((m.nz, m.nr))
        m._energy(st, flows, zero, zero, zero, zero)
        q[who] = seen["ah"]
    np.testing.assert_allclose(q["ore"] / q["all"], (0.3 * (1 - fo) + 0.02 * fo) / 0.02)


def test_liquid_surface():
    """Onda et al. (1968) against the equation worked out by hand; Niu et al. (1996) against their own measurement."""
    m = Furnace2D(*sh.build(sh.config(sh.config()["settings"]["flow"])))
    b = m.burden
    b.q["area"] = "onda"
    b.state = {"Ml": np.full((m.nz, m.nr), 0.5 * 3600.0) * m.V / m.dz, "fo": np.zeros((m.nz, m.nr))}      # 0.5 kg/m2 s
    _, void, d = b.bed()
    at = 6 * (1 - void) / d
    want = at * (1 - np.exp(-1.45 * (0.056 / 1.1) ** 0.75 * (0.5 / (at * 0.005)) ** 0.1 * (0.25 * at / (6600.0 ** 2 * 9.81)) ** -0.05
                            * (0.25 / (6600 * 1.1 * at)) ** 0.2))
    np.testing.assert_allclose(b.liquid_area(0.0), want)
    assert np.all((want > 0.5) & (want < 3)) and np.all(want < 0.05 * at)
    # Fig. 7 of Niu et al.: 35 % CaCl2 solution, 109.1 degrees, 1.67e-6 m3/s in a bed of 10 cm, spheres of 10 mm (void not printed: 0.40): 0.355
    rho, u = 1334.0, 1.67e-6 / (np.pi * 0.05 ** 2)
    b.q.update(area="niu", niu_metal=(rho, 0.0060, 0.0901, 109.1))
    b.bed = lambda: (None, np.full((m.nz, m.nr), 0.40), np.full((m.nz, m.nr), 0.010))
    b.state["Ml"] = rho * u * 3600.0 * m.V / m.dz
    np.testing.assert_allclose(b.liquid_area(0.0) / (6 * 0.60 / 0.010), 0.355, rtol=0.10)


def test_refused():
    with pytest.raises(ValueError):
        simulate2d("A", settings={"heat_exchange": {"fusion_of": "ore"}})
    for s in (dict(burden_flow="potential"), dict(burden_flow="potential", gas_flow="layers"), dict(burden_flow="x"),
              dict(burden_flow="potential", gas_flow="explicit", dz=0.1, raceway_depth=1.35, layer_stack={"pair_height": 1.0})):
        with pytest.raises(ValueError):
            simulate2d("A", settings=s)


def test_pages():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(APP / "streamlit_app.py"), default_timeout=180)
    at.session_state["val_paper"] = "Shen et al. (2015), 2D"
    at.session_state["val15_set"] = "flow"
    at.session_state["val15_view"] = "Burden and liquid"
    at.run()
    box = next(s for s in at.selectbox if s.label == "Ore and coke in the calculation")
    box.set_value("Burden flow and liquid").run()
    at.session_state["in_view"] = "Burden flow"
    at.run()
    assert not at.exception and not at.error
    assert any("drip straight down" in c.value for c in at.caption)
    next(s for s in at.selectbox if s.label == "Ore and coke in the calculation").set_value("Mixed").run()
    assert not at.exception and not at.error
    at.switch_page("validation.py").run()
    assert not at.exception
    assert any("turn towards the raceway" in c.value for c in at.caption)
