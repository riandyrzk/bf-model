"""Three-panel page: plant inputs -> model parameters, heat balance, and the page itself."""
import sys
from pathlib import Path

import numpy as np
import pytest

from bfmodel import load_case, simulate2d
from bfmodel.heatbalance import heat_balance
from bfmodel.layers import charge_layers
from bfmodel.operating import ORES, START_ORE_SHARE, carbon_check, default_inputs, model_overrides, ore_profile, predicted_balance
from bfmodel.zones2d import boundary_depth

ROOT = Path(__file__).resolve().parent.parent


@pytest.mark.parametrize("f", ["A", "D"])
def test_file_inputs_leave_the_case_unchanged(f):
    case, _ = load_case(f)
    assert model_overrides(case, default_inputs(case)) == {}


@pytest.mark.parametrize("f", ["A", "D"])
def test_tiny_change_is_continuous(f):
    """The scaling itself must return the file's values, not only the shortcut for unchanged inputs."""
    case, _ = load_case(f)
    d = default_inputs(case)
    o = model_overrides(case, {**d, "coke": d["coke"] * (1 + 1e-7)})
    for block in ("operation", "burden", "top"):
        for k, v in o[block].items():
            assert v == pytest.approx(case[block].get(k, 0.0), rel=1e-5), (block, k)


@pytest.mark.parametrize("f", ["A", "D"])
def test_everything_scaled_together_scales_only_the_flows(f):
    case, _ = load_case(f)
    fixed = case["mass_balance"]["inputs"]
    fixed["mn_ore"] = fixed["silica"] = 0.0          # not an input of the page, so not scaled
    d = default_inputs(case)
    o = model_overrides(case, {k: v * (1 if k == "humidity" else 1.3) for k, v in d.items()})
    op, op0 = o["operation"], case["operation"]
    for k in ("Fs", "FmH", "Fb", "Fb_wet"):
        assert op[k] == pytest.approx(1.3 * op0[k])
    for k in ("rho_b0", "cH0", "cL0"):
        assert op[k] == pytest.approx(op0[k])
    assert o["burden"]["dp"] == pytest.approx(case["burden"]["dp"])


def test_more_coke_means_more_coke_in_the_bed_and_conserves_iron():
    case, _ = load_case("A")
    d = default_inputs(case)
    o = model_overrides(case, {**d, "coke": 1.2 * d["coke"]})
    assert o["operation"]["Fs"] * o["operation"]["cH0"] == pytest.approx(case["operation"]["Fs"] * case["operation"]["cH0"])
    assert o["burden"]["vol_frac_coke"] > case["burden"]["vol_frac_coke"]
    new, _ = load_case("A", o)
    assert charge_layers(new)["v_coke"] == pytest.approx(1.2 * charge_layers(case)["v_coke"])
    assert charge_layers(new)["v_ore"] == pytest.approx(charge_layers(case)["v_ore"])


def test_impossible_inputs_are_refused():
    case, _ = load_case("A")
    d = default_inputs(case)
    with pytest.raises(ValueError):
        model_overrides(case, {**d, **{k: 0.0 for k in ORES}})
    with pytest.raises(ValueError):
        model_overrides(case, {**d, "coke": 0.6 * d["coke"]})


@pytest.mark.parametrize("f", ["A", "D"])
def test_heat_balance_closes_and_carbon_follows_the_inputs(f):
    case, kin = load_case(f)
    d = default_inputs(case)
    base = simulate2d(f)
    hb = heat_balance(case, kin, base)
    assert hb["closure"] == pytest.approx(1.0, abs=0.003)
    assert carbon_check(case, d, base)["ratio"] == pytest.approx(1.0, abs=0.06)
    less = {**d, "coke": 0.9 * d["coke"]}
    o = model_overrides(case, less)
    fld = simulate2d(f, o, init=base)
    c, k = load_case(f, o)
    assert fld.meta["converged"] and heat_balance(c, k, fld)["closure"] == pytest.approx(1.0, abs=0.003)
    assert carbon_check(case, less, fld)["ratio"] > 1.05 * carbon_check(case, d, base)["ratio"]
    assert predicted_balance(case, less).closure == pytest.approx(1.0, abs=1e-6)


def test_page_runs_and_reacts():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=90).run()
    assert not at.exception and not at.error
    assert not at.warning
    at.number_input(key="in_A_coke").set_value(58.0).run()
    assert not at.exception and "Too little coke" in at.warning[0].value
    at.number_input(key="in_A_coke").set_value(68.0)
    at.number_input(key="in_A_Tb").set_value(1150)
    at.number_input(key="in_A_pci").set_value(5.0).run()
    assert not at.exception and not at.error
    at.number_input(key="in_A_coke").set_value(30.0).run()
    assert not at.exception and "cannot be calculated" in at.error[0].value


def test_page_hot_metal_and_slag():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=90).run()
    at.checkbox(key="in_A_ownT").check().run()
    at.number_input(key="in_A_T_hm").set_value(1500)
    at.number_input(key="in_A_cokeS").set_value(0.60).run()
    assert not at.exception and not at.error
    hm = next(d.value for d in at.dataframe if "Element" in d.value.columns).set_index("Element")
    assert float(hm.loc["Si", "Calculated"]) > float(hm.loc["Si", "Start"]) == 0.58
    assert float(hm.loc["S", "Calculated"]) < float(hm.loc["S", "Start"])


def test_page_modern_assumed_data():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=90)
    at.session_state["in_A_set"] = "Modern (assumed)"
    at.run()
    assert not at.exception and not at.error
    assert at.number_input(key="in_A_cokeS_m").value == pytest.approx(0.52)
    assert any("Literature" in d.value.columns for d in at.dataframe)


def test_heat_sankey_keeps_every_stream():
    """Widths equal the heat streams; a charge below 25 °C (negative heat) moves to the output side."""
    sys.path.insert(0, str(ROOT / "app"))
    from furnacefig import heat_sankey
    hb = dict(inputs={"Hot gas": 100.0, "Charge": -2.0}, outputs={"Top gas": 60.0, "Wall loss": 38.0}, total_in=98.0)
    trace = heat_sankey(hb).data[0]
    hub = len(trace.node.label) - 1
    into = [v for v, t in zip(trace.link.value, trace.link.target) if t == hub]
    out = [v for v, s in zip(trace.link.value, trace.link.source) if s == hub]
    assert into == [100.0] and out == [60.0, 38.0, 2.0]
    assert "61.2 %" in trace.node.label[1] and "below 25 °C" in trace.node.label[-2]


def test_start_ore_share_is_the_line_of_shen_2015():
    line = 0.4 + 0.4 * np.array([0.0, 0.5, 1.0])                 # Fig. 4 of Shen et al. (2015)
    assert START_ORE_SHARE == pytest.approx(line / (0.4 + 0.4 * 2 / 3))
    assert ore_profile((1.0, 1.0, 1.0)) == {}


def test_start_ore_share_gives_an_inverted_v():
    f = simulate2d("A", settings=ore_profile())
    top = boundary_depth(f, 1473.0)
    assert f.meta["converged"]
    assert np.all(np.diff(top) > 0) and top[-1] - top[0] > 3.0
    even = boundary_depth(simulate2d("A"), 1473.0)
    assert even[-1] - even[0] < 1.5


def test_page_starts_with_less_ore_in_the_centre():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=90).run()
    assert [at.number_input(key=f"in_A_rel{i}").value for i in range(3)] == pytest.approx([0.6, 0.9, 1.2])
    assert not any("start " in m.value for m in at.markdown if "Top gas" in m.value)      # the start values are the base case
    at.selectbox(key="in_A_bed").select("Sloping layers, averaged").run()                 # there the angles set the ore share
    assert not at.exception and not at.error
    assert [at.number_input(key=f"in_A_rel{i}_s").value for i in range(3)] == [1.0, 1.0, 1.0]
