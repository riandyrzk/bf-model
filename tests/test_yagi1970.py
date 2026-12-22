"""Stage checks against Yagi & Muchi, Trans. ISIJ 10 (1970) 181-187."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from bfmodel import yagi1970 as yg  # noqa: E402


@pytest.fixture(scope="module")
def run30():
    return yg.run_case("eta30_eq12", dz=0.04)


def test_table1_heat_transfer():
    r = {q["eq"]: q for q in yg.table1()}
    for e in (12, 13, 14, 16, 17):          # Eq. 15 as printed gives 255, the table 221
        assert r[e]["hp"] == pytest.approx(r[e]["paper"], rel=0.02)


def test_silica_temperature_dependence():
    f = {t: yg.silica(t)["fSi"][-1] for t in (1822, 1872, 1922)}
    paper = {t: yg.points()[("1", f"t{t}", "fSi")][1][-1] for t in f}
    ratio = np.array([f[t] / paper[t] for t in f])
    assert np.ptp(ratio) < 0.05             # same temperature effect ...
    assert np.all((ratio > 1.0) & (ratio < 1.35))   # ... at a level about 25 % high


def test_fig3_from_top_gas():
    for n in yg.A_CASES:
        b = yg.overall_balance(n)
        assert b["Wp"] == pytest.approx(b["Wp_paper"], rel=0.04)
        assert b["Cr"] == pytest.approx(b["Cr_paper"], rel=0.03)


def test_r1_needs_actual_pressure():
    assert yg.r1_on_paper_profiles(True)["mae"] < 0.6
    assert yg.r1_on_paper_profiles(False)["mae"] > 1.2


def test_furnace_profiles(run30):
    assert {r["variable"]: r["mae"] for r in yg.compare(run30, "5", "eta30_eq12")}["R1"] < 0.8
    err = {r["variable"]: r["mae"] for r in yg.compare(run30, "2", "eta30_eq12")}
    assert err["fs"] < 0.06 and err["w"] < 0.006 and err["x"] < 0.01 and err["y"] < 0.01


def test_kinetic_shift_conserves_elements(run30):
    p = run30
    h = p["F"] * (p["w"] + p["v"])
    assert np.allclose(h, h[0], rtol=1e-3)
    k = p.z < 14                            # shift still kinetic here (t < 1173 K)
    gasC = p["F"][k] * (p["x"][k] + p["y"][k])
    src = 22.4 * p["A"][k] * (p["R2"] + p["R3"] + p["R4"] + p["R6"])[k]
    assert gasC[0] - gasC[-1] == pytest.approx(np.trapezoid(src, p.z[k]), abs=1e-3 * gasC[0])


def test_defaults_unchanged():
    """The 1967 furnaces do not use the 1970 options."""
    from bfmodel import load_case
    for f in "AD":
        o = load_case(f)[0]["options"]
        assert o["shift_mode"] == "consistent" and "hp_eq" not in o
