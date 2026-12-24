"""gas_flow = "explicit": every ore layer and coke layer calculated in its own cells."""
import sys
from pathlib import Path

import numpy as np
import pytest

from bfmodel import load_case, simulate2d
from bfmodel import shen2015 as sh
from bfmodel.layers import charge_layers
from bfmodel.model2d import Furnace2D
from bfmodel.zones2d import boundary_depth

APP = Path(__file__).resolve().parent.parent / "app"
sys.path.insert(0, str(APP))


@pytest.fixture(scope="module")
def layered():
    return sh.run(setting="layers")


def _model(**layers):
    return Furnace2D(*sh.build(sh.config({**sh.config()["settings"]["layers"], "layers": layers})))


@pytest.mark.parametrize("phase", [0.0, 0.3])
def test_layers_keep_their_volume(phase):
    """The whole pairs of every column hold the charged ore share, however the cells cut the layers."""
    m = _model(phase=phase)
    pair = m.s["layer_stack"]["pair_height"] * np.pi * m.Rf[0] ** 2 * m.af
    n = np.cumsum(m.V, axis=0) / pair
    ore = np.cumsum(m.V * m.fo_cell, axis=0) / pair
    assert np.all(np.abs(ore - n * m._lay_d[2]) < 0.26)                 # never more than a part of one layer off
    assert m.fo_cell.min() == 0.0 and m.fo_cell.max() == 1.0            # pure ore and pure coke cells exist


def test_thickness_agrees_with_figure_6d():
    """33 coke bands down to 18.4 m near the wall in Fig. 6(d)."""
    m = _model()
    s = m.s["layer_stack"]
    v = np.interp(18.4, m.zf, np.r_[0.0, np.cumsum(m.V.sum(axis=1))]) / (np.pi * m.Rf[0] ** 2)
    assert v / s["pair_height"] == pytest.approx(33, abs=1)


def test_settles_and_conserves(layered):
    f, b = layered, sh.balance(sh.config())
    assert f.meta["converged"]
    tg, gi = f.meta["top_gas"], f.meta["gas_in"]
    gain = (tg["F"] * (tg["x"] + 2 * tg["y"]) - gi["F"] * gi["x"]) / 22.4 / b["hot_metal"]
    done = np.sum(f["fs"][-1] * f.area_frac * np.array(f.meta["m_ore"]))
    assert gain == pytest.approx(b["O_ore"] * (done - b["fs0"]) / (1 - b["fs0"]), rel=1e-6)


def test_reactions_stay_in_their_layer(layered):
    f = layered
    solid = f["melted"] == 0
    small = 1e-4                                                        # what under-relaxation leaves of earlier iterations
    assert f["R1"][solid & (f["ore_layer"] == 0)].max() < small * f["R1"].max()
    assert f["R2"][solid & (f["ore_layer"] == 1)].max() < small * f["R2"].max()
    assert f["R1"][solid & (f["ore_layer"] == 1)].max() > 0


def test_same_agreement_as_the_averaged_layers(layered):
    a = {r["variable"]: r["pct_range"] for r in sh.errors(sh.run())}
    b = {r["variable"]: r["pct_range"] for r in sh.errors(layered)}
    for k in a:
        assert b[k] == pytest.approx(a[k], abs=1.0), k
    assert np.all(np.diff(boundary_depth(layered, 1473.0)) > 0)         # inverted V


def test_coke_windows_and_figure(layered):
    import layerfig as lf
    assert lf.window_ratio(layered) > 3
    assert sum(t.type == "heatmap" for t in lf.figure(layered).data) == 3


def test_furnace_of_the_simulator():
    case, _ = load_case("A")
    ch = charge_layers(case)
    f = simulate2d("A", settings=dict(gas_flow="explicit", dz=0.1, raceway_depth=1.35, layer_stack=dict(pair_height=ch["h_ore"] + ch["h_coke"])))
    assert f.meta["converged"]


def test_refused():
    for s in (dict(), dict(layer_stack={"pair_height": 0.3}), dict(layer_stack={"pair_height": 1.0}, layer_angles={"ore": 35.0, "coke": 30.0})):
        with pytest.raises(ValueError):
            simulate2d("A", settings=dict(gas_flow="explicit", **s))


def test_pages():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(APP / "streamlit_app.py"), default_timeout=180)
    at.session_state["val_paper"] = "Shen et al. (2015), 2D"
    at.session_state["val15_set"] = "layers"
    at.session_state["val15_view"] = "Layers"
    at.run()
    assert not at.exception
    box = next(s for s in at.selectbox if s.label == "Ore and coke in the calculation")
    at.session_state["in_view"] = "Layers"
    box.set_value("Every layer").run()
    assert not at.exception and not at.error
    assert any("layers of the calculation" in c.value for c in at.caption)
    at.switch_page("validation.py").run()
    assert not at.exception
    assert any("coke windows" in c.value for c in at.caption)
