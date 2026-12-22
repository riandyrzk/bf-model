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


def test_coke_surface_below_the_melting_level(run30):
    """Only the coke takes up heat below the melting level: the shaft is unchanged, the tuyere zone no longer overheats."""
    old = yg.run_case("eta30_eq12", dz=0.04, extra={"options": {"melt_heat_area": "burden"}})
    zm = run30.meta["z_melt"] - 0.05
    k = run30.z < zm
    assert np.allclose(run30["T"][k], old["T"][k], rtol=1e-3)
    err = [{r["variable"]: r["mae"] for r in yg.compare(p, "2", "eta30_eq12")} for p in (run30, old)]
    assert err[0]["T"] < 0.75 * err[1]["T"] and err[0]["t"] < 0.75 * err[1]["t"]


def test_eq81_on_the_paper_profile_moves_more_heat_than_the_gas_gives():
    """With all particles, Eq. (81) and the paper's own T, t (Fig. 2) at 21-22 m exceed the gas enthalpy change > 4 times."""
    from bfmodel import load_case
    from bfmodel.model1d import I, STATE, Furnace1D
    P, q3 = yg.page_points("eta30_eq12"), {}
    for area in ("burden", "coke"):
        m = Furnace1D(*load_case("A", yg.deep_merge(yg.overrides_A("eta30_eq12"), {"options": {"melt_heat_area": area}})))
        Y = np.zeros(len(STATE))
        for k in ("T", "t", "x", "y", "w"):
            Y[I[k]] = np.interp(21.5, *P[k])
        Y[I["fs"]], Y[I["fl"]], Y[I["p"]], Y[I["rho_b"]] = 0.999, 1.0, 2.9e4, 900.0
        r = m.sources(21.5, Y, True)
        q3[area] = r["q3"] * r["A"]
        gas = r["rho"] * r["F"] * (r["C"] + Y[I["T"]] * r["dC"]) * (np.interp(22, *P["T"]) - np.interp(21, *P["T"]))
    assert q3["burden"] > 4 * gas and q3["coke"] < 2.5 * gas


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
