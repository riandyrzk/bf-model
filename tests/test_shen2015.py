"""2D model with the furnace and settings of Shen et al., Metall. Mater. Trans. B 46 (2015) 432-448."""
import sys
from pathlib import Path

import numpy as np
import pytest

from bfmodel import load_case, simulate2d
from bfmodel import shen2015 as sh
from bfmodel.heatbalance import heat_balance
from bfmodel.zones2d import boundary_depth

APP = Path(__file__).resolve().parent.parent / "app"


@pytest.fixture(scope="module")
def field():
    return sh.run()


def test_table_vi():
    b = sh.balance(sh.config())
    assert b["fs0"] == pytest.approx(0.07, abs=0.001)                  # lowest value of the scale of Fig. 17
    assert b["hot_metal"] == pytest.approx(65.95, abs=0.1)


def test_settles_and_conserves(field):
    f, b = field, sh.balance(sh.config())
    assert f.meta["converged"]
    tg, gi = f.meta["top_gas"], f.meta["gas_in"]
    gain = (tg["F"] * (tg["x"] + 2 * tg["y"]) - gi["F"] * gi["x"]) / 22.4 / b["hot_metal"]
    done = np.sum(f["fs"][-1] * f.area_frac * np.array(f.meta["m_ore"]))
    assert gain == pytest.approx(b["O_ore"] * (done - b["fs0"]) / (1 - b["fs0"]), rel=1e-6)      # oxygen: ore -> gas
    case, kin, _ = sh.build(sh.config(sh.config()["settings"]["journal"]))
    h = heat_balance(case, kin, f)
    assert h["closure"] == pytest.approx(1.0, abs=0.01)
    assert h["outputs"]["Melting of the ore"] > 0


def test_agreement(field):
    e = {r["variable"]: r["pct_range"] for r in sh.errors(field)}
    for k, lim in dict(Ts=14, wCO=29, eta=17, fs=10, MFcoke=17, MFore=17).items():
        assert e[k] < lim, k
    up = boundary_depth(field, 1473.0)
    assert np.all(np.diff(up) > 0)                                      # inverted V: highest on the axis


def test_utilisation_of_the_journal_is_by_mass():
    c = sh.journal_checks()
    assert c["mass"]["carbon_top"] == pytest.approx(c["mass"]["carbon_8m"], rel=0.04)
    assert c["volume"]["carbon_top"] > 1.2 * c["volume"]["carbon_8m"]
    assert sh.eta_mass_to_volume(0.0) == 0 and sh.eta_mass_to_volume(1.0) == 1


def test_equations_for_the_simulator():
    case, _ = load_case("A")
    over, kin, settings = sh.simulator_options(case)
    f = simulate2d("A", over, kin, settings)
    assert f.meta["converged"]
    assert heat_balance(*load_case("A", over, kin), f)["closure"] == pytest.approx(1.0, abs=0.01)


def test_new_options_are_off_by_default():
    from bfmodel.model2d import DEFAULTS_2D
    assert not DEFAULTS_2D["latent_heat"] and DEFAULTS_2D["heat_exchange"]["factor"] == 1.0
    with pytest.raises(ValueError):
        simulate2d("A", settings=dict(layered_voids=True, coke_size_profile={"r": [0, 1], "rel": [1.2, 0.8]}))


def test_figures(field):
    sys.path.insert(0, str(APP))
    import furnace3d as f3
    for view in f3.VIEWS:
        fig = f3.furnace(field, view)
        n = sum(t.type == "surface" for t in fig.data)
        assert n >= 1 + 3 + 9 + 2                                      # plane, furnace body, slices, cohesive zone
    bar = next(t for t in f3.furnace(field, "Solid temp.").data if t.type == "surface" and t.showscale)
    assert (bar.cmax - bar.cmin) % 50 == 0


def test_page():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(APP / "streamlit_app.py"), default_timeout=120)
    at.session_state["val_paper"] = "Shen et al. (2015), 2D"
    at.run()
    at.switch_page("validation.py").run()
    assert not at.exception
    assert any("Shen, Guo" in c.value for c in at.caption)


def test_mixed_reduction_zone(field):
    """Rate equation for coke gasification: indirect and direct reduction overlap over a wide range that ends in or below the cohesive zone."""
    from bfmodel.zones2d import MIXED, ZONE_NAMES, zones
    zz = zones(field)
    assert 1173.0 < zz["t_mix"] < 1323.0 and zz["t_direct"] > 1473.0       # coke gasification from about 950 C, Nicolle (2023)
    vs = zz["volume_share"]
    assert vs[ZONE_NAMES[1]] > 0.1 and vs[ZONE_NAMES[2]] == 0.0 and vs[ZONE_NAMES[6]] > 0.0
    assert sum(vs.values()) == pytest.approx(1.0)
    V, t = field["V"], field["t"]
    for m, low in ((t < zz["t_mix"] - 25, True), (t > zz["t_direct"] + 25, False)):
        share = np.sum((V * zz["direct"])[m]) / np.sum((V * (zz["direct"] + zz["indirect"]))[m])
        assert share < MIXED[0] if low else share > MIXED[1]
