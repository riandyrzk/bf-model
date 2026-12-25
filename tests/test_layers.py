"""Layer view: charge data of Table 1, layer volumes and the page data."""
import json
import math
import re

import numpy as np
import pytest

from bfmodel import load_case, simulate
from bfmodel.layers import NEVER, build_html, charge_layers, payload

TABLE1_SUM = {"A": 39.68, "D": 34.655}


@pytest.mark.parametrize("f", ["A", "D"])
def test_charge_matches_table1_and_model(f):
    case, _ = load_case(f)
    c = charge_layers(case)
    assert c["v_charge"] == pytest.approx(TABLE1_SUM[f], abs=0.01)
    assert c["v_coke"] / c["v_charge"] == pytest.approx(case["burden"]["vol_frac_coke"], abs=1e-3)
    assert c["Fs_table1"] == pytest.approx(case["operation"]["Fs"], rel=0.02)   # charges/day x volume = Fs


def test_mix_keeps_the_ore_volume():
    case, _ = load_case("A")
    a, b = charge_layers(case), charge_layers(case, {"sinter": 7, "pellet": 3})
    assert sum(b["vol"].values()) == pytest.approx(a["v_ore"])
    assert b["vol"]["pellet"] == pytest.approx(0.3 * a["v_ore"])
    assert b["v_charge"] == pytest.approx(a["v_charge"])
    with pytest.raises(ValueError):
        charge_layers(case, {"sinter": 0})


def test_payload_1d_and_page():
    case, _ = load_case("A")
    prof = simulate("A", dz=0.05, tol=1e-4)
    d = payload(case, prof)
    iso = [c[0] for c in d["iso"]]
    assert iso == sorted(iso)
    assert prof.at("t", iso[0]) == pytest.approx(1473.0, abs=2.0)
    assert iso[-1] == pytest.approx(prof.meta["z_melt"], abs=0.06)
    page = build_html(d)
    assert "/*DATA*/null" not in page
    assert json.loads(re.search(r"^const D=(.*);$", page, re.M).group(1))["H"] == d["H"]


def test_payload_2d_radial_burden():
    """Isotherms per column, NEVER where not reached, ore share follows the model's own columns."""
    class F(dict):
        pass
    nz, nr = 20, 4
    f = F({k: np.zeros((nz, nr)) for k in ("T", "fs", "x", "y")})
    f["t"] = np.linspace(500, 1800, nz)[:, None] - np.array([0, 50, 100, 400])[None, :]
    f.update({k: np.zeros((nz, nr)) for k in ("R2", "R4", "R5", "R6")}, V=np.ones((nz, nr)))
    f["R1"], f["R3"] = 1.0 * (f["t"] < 1500), 1.0 * (f["t"] >= 1300)          # gas alone, both, carbon alone
    f.z, f.xi = np.linspace(0, 24.7, nz), (np.arange(nr) + 0.5) / nr
    f.meta = {"settings": {"t_solution_loss": 1273.0}, "m_ore": [0.4, 0.9, 1.0, 1.1]}
    case, _ = load_case("A")
    d = payload(case, f)
    assert d["model"] == "2D" and d["iso"][0][0] < d["iso"][0][1] < d["iso"][0][2]
    assert d["iso"][0][3] == NEVER
    assert all(m <= k for m, k in zip(d["mixed"], d["direct"])) and d["mixed"][0] < d["direct"][0] < NEVER
    assert d["f_ore"][0] / d["f_ore"][2] == pytest.approx(0.4)
    assert all(math.isfinite(v) for v in d["f_ore"])
