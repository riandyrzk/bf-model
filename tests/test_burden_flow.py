"""burden_flow: solids that flow to the raceway around a deadman, liquid apart (bfmodel/burden.py)."""
import sys
from pathlib import Path

import numpy as np
import pytest

from bfmodel import load_case, simulate2d
from bfmodel import shen2015 as sh
from bfmodel.heatbalance import heat_balance
from bfmodel.model2d import Furnace2D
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


def test_better_shaft_and_burden_colder_dripping_zone(field):
    a = {r["variable"]: r["pct_range"] for r in sh.errors(sh.run())}
    b = {r["variable"]: r["pct_range"] for r in sh.errors(field)}
    for k in ("wCO", "eta", "MFcoke", "MFore"):
        assert b[k] < a[k] - 2, k
    assert b["Ts"] < 16
    up, low = boundary_depth(field, 1473.0), boundary_depth(field, 1673.0)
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
    s = dict(gas_flow="layers", burden_flow="potential", raceway_depth=1.35, damp_after=150, liquid={"heat": 0.1})
    f = simulate2d("A", settings=s)
    assert f.meta["converged"]
    assert heat_balance(*load_case("A"), f)["closure"] == pytest.approx(1.0, abs=0.01)


def test_refused():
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
