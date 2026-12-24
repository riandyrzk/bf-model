"""Sinter, lump ore and pellet as separate ores (bfmodel/ores.py, data/ores.yaml, README list 3i)."""
import copy
from pathlib import Path

import numpy as np
import pytest

from bfmodel import load_case, simulate, simulate2d
from bfmodel.composition import composition, limestone_for_basicity
from bfmodel.heatbalance import heat_balance
from bfmodel.massbalance import ELEMENTS
from bfmodel.operating import ORES, _mean_ore_size, default_inputs, model_overrides
from bfmodel.ores import ore_data, rate_factor, reducibility, separate
from bfmodel.shen2015 import burden_flow_settings

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module")
def base():
    case, _ = load_case("A")
    return case, default_inputs(case), simulate2d("A")


def mixed(d, pellet=70.0):
    """Part of the sinter replaced by pellet."""
    return {**d, "sinter": d["sinter"] - pellet, "pellet": d["pellet"] + pellet, "materials": separate()}


def oxygen_error(f, H):
    """Largest difference between the oxygen the rates remove and the reduction degree of each ore at the outlet, share of the ore's oxygen."""
    V, out = f["V"], []
    for k, s in f.meta["ores"].items():
        gas = np.sum(V * (f[f"R1_{k}"] + f[f"R5_{k}"])) / (3 * H * s)
        out.append(gas - np.average(f[f"fs_{k}"][-1], weights=f.area_frac))
    return out


def test_factor_returns_the_measured_reducibility():
    for k, q in ore_data().items():
        if k == "test":
            continue
        f = rate_factor(q["composition"], q["porosity"], q["RI"])
        assert reducibility(q["composition"], q["porosity"], f) == pytest.approx(q["RI"], abs=1e-3)
        assert 0.5 < f < 1.5                    # the constants of Muchi (1967) are already close
    with pytest.raises(ValueError):
        rate_factor(ore_data()["pellet"]["composition"], 0.3, 1.0)


def test_equal_ores_are_the_single_ore(base):
    """Three ores with the same data in a bed of one density react exactly like the one ore of the file."""
    case, d, f0 = base
    o = {"burden": {"ores": {k: dict(d=case["burden"]["d_ore"], N=case["burden"]["N_ore"] / 3, porosity=case["assumed"]["eps_p_ore"], k_factor=1.0,
                                     share=1 / 3) for k in ORES}}}
    f = simulate2d("A", o)
    assert np.abs(f["t"] - f0["t"]).max() < 1.0 and np.abs(f["fs"] - f0["fs"]).max() < 2e-3
    for k in ORES:
        assert np.allclose(f[f"fs_{k}"], f["fs"], atol=1e-9)
    p0, p = simulate("A", dz=0.05), simulate("A", o, dz=0.05)
    assert np.allclose(p["fs"], p0["fs"], atol=1e-6) and np.allclose(p["T"], p0["T"], atol=0.1)


def test_mean_size_of_the_charge_table():
    assert _mean_ore_size(load_case("A")[0]) == pytest.approx(0.0194, abs=1e-4)


def test_iron_and_elements_close(base):
    case, d, _ = base
    i = mixed(d)
    m, comp = i["materials"]["compositions"], case["mass_balance"]["compositions"]
    fe_mn = case["mass_balance"]["inputs"]["mn_ore"] / 1e3 * comp["mn_ore"]["TFe"]
    r = (sum(i[k] * m[k]["TFe"] for k in ORES) + fe_mn) / (sum(d[k] for k in ORES) * comp["ore"]["TFe"] + fe_mn)
    o = model_overrides(case, i)
    assert o["operation"]["FmH"] == pytest.approx(case["operation"]["FmH"] * r)
    assert sum(q["share"] for q in o["burden"]["ores"].values()) == pytest.approx(1.0)
    b = composition(case, i).balance
    assert b.closure == pytest.approx(1.0, abs=1e-9)
    for e in ELEMENTS:
        a, z = (sum(s.elements.get(e, 0.0) for s in b.streams if s.kind == k) for k in ("in", "out"))
        assert z == pytest.approx(a, rel=1e-6, abs=1e-3), e


def test_limestone_follows_the_mix(base):
    case, d, _ = base
    need = []
    for p in (0.0, 70.0):
        i = mixed(d, p)
        i["limestone"] = limestone_for_basicity(case, i, 1.24)
        assert composition(case, i).basicity["B2"] == pytest.approx(1.24, abs=1e-3)
        need.append(i["limestone"])
    assert need[1] > need[0] + 5             # the lump ore is acid and there is less basic sinter
    acid = {"CaO": 0.0066, "SiO2": 0.0736}   # pellet P-A of Zeng et al. (2025)
    i = {**mixed(d, 70.0), "materials": separate({"pellet": {"composition": acid}})}
    assert limestone_for_basicity(case, i, 1.24) > need[1] + 5
    assert limestone_for_basicity(case, mixed(d, 0.0), 0.8) == 0.0


def test_2d_keeps_the_balances_and_the_order_of_the_ores(base):
    case, d, f0 = base
    o = model_overrides(case, mixed(d))
    f = simulate2d("A", o)
    c, k = load_case("A", o)
    H = c["operation"]["Fs"] * c["operation"]["cH0"]
    assert f.meta["converged"] and heat_balance(c, k, f)["closure"] == pytest.approx(1.0, abs=0.003)
    share = f.meta["ores"]
    assert np.allclose(sum(s * f[f"fs_{q}"] for q, s in share.items()), f["fs"], atol=1e-6)
    assert np.allclose(sum(f[f"R1_{q}"] for q in share), f["R1"])
    # what gas removes from each ore; the rest of its reduction happens in the common melt
    assert all(-1.0 < e < 1e-6 for e in oxygen_error(f, H))
    at = {q: np.interp(1273, f.mean("t"), f.mean(f"fs_{q}")) for q in share}
    assert at["lump_ore"] < at["sinter"] < at["pellet"]             # large and dense; middle; small
    # warm start finds the same state
    g = simulate2d("A", o, init=f0)
    assert g.meta["converged"] and abs(g.meta["top_gas"]["T"] - f.meta["top_gas"]["T"]) < 1.0


@pytest.mark.parametrize("settings", [burden_flow_settings({}), dict(gas_flow="layers", raceway_depth=1.35)])
def test_other_beds_work_with_separate_ores(base, settings):
    case, d, f0 = base
    o = model_overrides(case, mixed(d))
    f = simulate2d("A", o, settings=settings, init=f0)
    c, k = load_case("A", o)
    assert heat_balance(c, k, f)["closure"] == pytest.approx(1.0, abs=0.01)
    assert np.allclose(sum(f[f"R1_{q}"] for q in f.meta["ores"]), f["R1"], atol=1e-6)
    assert all(0 <= f[f"fs_{q}"].min() and f[f"fs_{q}"].max() <= 1 for q in f.meta["ores"])


def test_no_pellet_and_own_values(base):
    case, d, _ = base
    m = separate({"sinter": {"RI": 0.70}})
    assert m["ores"]["sinter"]["RI"] == 0.70 and separate()["ores"]["sinter"]["RI"] == ore_data()["sinter"]["RI"]
    o = model_overrides(case, {**copy.deepcopy(d), "pellet": 0.0, "materials": m})
    assert set(o["burden"]["ores"]) == {"sinter", "lump_ore"}


def test_page_separate_ores():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=120)
    at.session_state["in_A_ores"] = "Separate ores"
    at.session_state["in_A_sinter"], at.session_state["in_A_pellet"] = 74.1, 70.0
    table = lambda: next(q.value for q in at.dataframe if "Reduced at 1000 °C (%)" in q.value.index)     # noqa: E731
    at.run()
    assert not at.exception and not at.error
    before = float(table().loc["Reduced at 1000 °C (%)", "Pellet"])
    at.number_input(key="in_A_ore_pellet_RI").set_value(85.0)
    at.number_input(key="in_A_b2").set_value(1.10).run()
    assert not at.exception and not at.error
    assert float(table().loc["Reduced at 1000 °C (%)", "Pellet"]) > before + 2
    at.number_input(key="in_A_ore_pellet_TFe").set_value(69.0).run()
    assert not at.exception and "analysis of pellet is not possible" in at.error[0].value
