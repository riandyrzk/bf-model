"""Free water of the charge (bfmodel/moisture.py, data/moisture.yaml, README list 3j)."""
from pathlib import Path

import numpy as np
import pytest

from bfmodel import load_case, simulate, simulate2d
from bfmodel.composition import composition
from bfmodel.heatbalance import heat_balance
from bfmodel.massbalance import ELEMENTS, WATER, compute
from bfmodel.moisture import LATENT, drying_heat, moisture_data, nm3, steam_heat, water_of
from bfmodel.operating import default_inputs, model_overrides, predicted_balance
from bfmodel.shen2015 import burden_flow_settings

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module")
def base():
    case, _ = load_case("A")
    return case, default_inputs(case), simulate2d("A")


def wet(case, d, t0=None):
    o = model_overrides(case, {**d, "moisture": moisture_data()})
    if t0:
        o["top"] = {"t0": t0}
    return o


def test_water_is_on_the_wet_mass(base):
    _, d, _ = base
    w = water_of({**d, "moisture": {"coke": 0.05}})["coke"]
    assert w / (w + 1e3 * d["coke"]) == pytest.approx(0.05)
    for bad in ({"coke": -0.01}, {"coke": 0.9}, {"sand": 0.01}):
        with pytest.raises(ValueError):
            water_of({**d, "moisture": bad})


def test_no_water_changes_nothing(base):
    case, d, f0 = base
    assert model_overrides(case, {**d, "moisture": {k: 0.0 for k in moisture_data()}}) == {}
    f = simulate2d("A", {"operation": {"burden_water": {"coke": 0.0}}})
    assert set(f.data) == set(f0.data) and all(np.array_equal(f[k], f0[k]) for k in f0.data)


def test_only_the_water_is_added(base):
    case, d, _ = base
    assert set(wet(case, d)) == {"operation"} and set(wet(case, d)["operation"]) == {"burden_water"}


@pytest.mark.parametrize("t0", [None, 298.0])
def test_2d_conserves_water_and_heat(base, t0):
    case, d, f0 = base
    o = wet(case, d, t0)
    f = simulate2d("A", o)
    c, k = load_case("A", o)
    tg, W = f.meta["top_gas"], sum(o["operation"]["burden_water"].values())
    assert f.meta["converged"]
    assert tg["F"] * tg["s"] == pytest.approx(nm3(W), rel=1e-3)
    N2 = lambda g: g["F"] * (1 - sum(g.get(q, 0.0) for q in "xywvs"))      # noqa: E731
    assert N2(tg) == pytest.approx(N2(f0.meta["top_gas"]), rel=1e-6)
    hb = heat_balance(c, k, f)
    assert hb["closure"] == pytest.approx(1.0, abs=0.003)
    assert hb["outputs"]["Drying of the charge"] == pytest.approx(W * LATENT * 4.1868e-6)
    left = f.mean("water_left")
    assert np.all(np.diff(left) <= 1e-12) and left[f.z > 3.0].max() < 1e-9
    # below the drying zone nothing changes: same gas at the tuyeres, same reserve zone
    below = f.z > 5.0
    assert np.abs(f.mean("t") - f0.mean("t"))[below].max() < 6.0


def test_top_gas_cools_by_the_heat_of_the_water(base):
    """Independent estimate: heat to make steam of top gas temperature, over the heat capacity flow of the top gas."""
    case, d, f0 = base
    o = wet(case, d)
    f = simulate2d("A", o)
    T0, T1 = f0.meta["top_gas"]["T"], f.meta["top_gas"]["T"]
    W, g = sum(o["operation"]["burden_water"].values()), f0.meta["top_gas"]
    from bfmodel import properties as pr
    h = lambda T: g["F"] * pr.gas_density_std(g["y"], g["w"], g["v"]) * pr.gas_cp(T, g["x"], g["y"], g["w"], g["v"])[0] * T       # noqa: E731
    assert h(T0) - h(T1) == pytest.approx(W * drying_heat(T1), rel=0.05)
    assert T0 - T1 > 40


def test_steam_heat_is_that_of_steam():
    assert (steam_heat(573.0) - steam_heat(373.0)) * 4.1868 == pytest.approx(398, rel=0.15)      # kJ/kg, steam tables; h = C T of Muchi is 12 % high


def test_1d_and_2d_agree(base):
    case, d, _ = base
    o = wet(case, d, 298.0)
    dry = {"top": {"t0": 298.0}}
    p, p0, f, g = simulate("A", o, dz=0.05), simulate("A", dry, dz=0.05), simulate2d("A", o), simulate2d("A", dry)
    assert p.meta["status"] == "ok"
    assert p["F"][0] * p["s"][0] == pytest.approx(f.meta["top_gas"]["F"] * f.meta["top_gas"]["s"], rel=1e-3)
    d1, d2 = p0["T"][0] - p["T"][0], g.meta["top_gas"]["T"] - f.meta["top_gas"]["T"]
    assert d1 == pytest.approx(d2, abs=8.0) and d2 > 40


@pytest.mark.parametrize("settings", [burden_flow_settings({}), dict(gas_flow="layers", raceway_depth=1.35)])
def test_other_beds_work_with_water(base, settings):
    case, d, f0 = base
    o = wet(case, d)
    f = simulate2d("A", o, settings=settings, init=f0)
    c, k = load_case("A", o)
    assert heat_balance(c, k, f)["closure"] == pytest.approx(1.0, abs=0.01)
    assert f.meta["top_gas"]["F"] * f.meta["top_gas"]["s"] == pytest.approx(nm3(f.meta["water"]["charged"]), rel=5e-3)


def test_mass_balance_closes_and_dry_gas_stays(base):
    case, d, _ = base
    i = {**d, "moisture": moisture_data()}
    a, b = predicted_balance(case, d), predicted_balance(case, i)
    W = sum(water_of(i).values())
    assert next(s.mass for s in b.streams if s.name == WATER) == pytest.approx(W)
    assert b.total_in == pytest.approx(a.total_in + W) and b.closure == pytest.approx(1.0, abs=1e-9)
    assert b.top_gas == pytest.approx(a.top_gas)
    q = composition(case, i).balance                 # P and S of the charge are known here
    for e in ELEMENTS:
        x, z = (sum(s.elements.get(e, 0.0) for s in q.streams if s.kind == k) for k in ("in", "out"))
        assert z == pytest.approx(x, rel=1e-6, abs=1e-3), e
    assert composition(case, i).hot_metal == pytest.approx(composition(case, d).hot_metal)
    c, _ = load_case("A", {"mass_balance": {"inputs": {"burden_water": water_of(i)}}})
    assert compute(c).total_out == pytest.approx(compute(case).total_out + W)


def test_page_with_a_wet_charge():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=120)
    at.session_state["in_A_wet"] = "Wet"
    at.run()
    assert not at.exception and not at.error and not at.warning
    assert "H2O in top gas" in " ".join(m.value for m in at.markdown)
    at.number_input(key="in_A_t0").set_value(25).run()
    assert not at.exception and not at.error
