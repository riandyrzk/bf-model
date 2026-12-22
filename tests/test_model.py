"""Checks of the 1D model: geometry, conservation, equilibrium, closure, paper agreement."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from bfmodel import kinetics as kn  # noqa: E402
from bfmodel import load_case, simulate  # noqa: E402
from bfmodel.geometry import ShaftGeometry  # noqa: E402
from bfmodel.validation import compare  # noqa: E402


@pytest.fixture(scope="module", params=["A", "D"])
def prof(request):
    return request.param, simulate(request.param, dz=0.02, tol=1e-5)  # fine step: R3 spike at melting


def test_geometry_matches_fig5():
    case, _ = load_case("A")
    g = ShaftGeometry.from_dict(case["geometry"])
    assert g.H == pytest.approx(24.7)
    assert g.omega1_deg == pytest.approx(84 + 57 / 60, abs=0.05)   # 84 deg 57'
    assert g.omega2_deg == pytest.approx(81 + 52 / 60, abs=0.05)   # 81 deg 52'


def test_runs_and_hits_tuyere_target(prof):
    f, p = prof
    assert p.meta["status"] == "ok"
    assert p["T"][-1] == pytest.approx(2200.0, abs=30.0)
    assert 0.9 < p["fs"][-1] <= 1.0


def test_nitrogen_and_hydrogen_conserved(prof):
    _, p = prof
    n2 = p["F"] * p["N2"]
    assert np.allclose(n2, n2[0], rtol=1e-6)
    h = p["F"] * (p["w"] + p["v"])
    assert np.allclose(h, h[0], rtol=1e-3)


def test_carbon_balance(prof):
    """Gas carbon falls going down by exactly the carbon gasified (R2, R3, R4, R6)."""
    _, p = prof
    gasC = p["F"] * (p["x"] + p["y"])
    src = 22.4 * p["A"] * (p["R2"] + p["R3"] + p["R4"] + p["R6"])
    integ = np.trapezoid(src, p.z)
    assert gasC[0] - gasC[-1] == pytest.approx(integ, rel=0.03)


def test_shift_equilibrium_holds(prof):
    _, p = prof
    _, kin = load_case("A")
    m = (p["v"] > 1e-4) & (p["x"] > 1e-3)
    K = np.array([kn.K7(T, kin) for T in p["T"][m]])
    ratio = p["y"][m] * p["w"][m] / (p["x"][m] * p["v"][m])
    assert np.allclose(ratio[1:], K[1:], rtol=0.05)


def test_gas_composition_matches_paper(prof):
    f, p = prof
    err = {r["variable"]: r["mae"] for r in compare(p, f)}
    assert err["y"] < (0.027 if f == "A" else 0.02)     # A: all points of the curve traced Dec 22 2026 (was 7 points by eye)
    assert err["x"] < 0.03


def test_reaction_lab_data():
    """R1 (Fig. 2, all four tests) and R4 (Fig. 3) single-particle data are reproduced."""
    from bfmodel.reaction_checks import check_R1, check_R4
    _, kin = load_case("A")
    m1 = {m["check"]: m["mean_abs_error"] for m in check_R1(kin, {}).metrics}
    fig2 = {k: v for k, v in m1.items() if k.startswith("Fig. 2") and "pure CO instead" not in k}
    assert len(fig2) == 4 and max(fig2.values()) < 0.08
    assert fig2["Fig. 2 ref.22 (773 K, dp 0.56 cm, 100% CO)"] < 0.03
    m4 = [m["mean_abs_error"] for m in check_R4(kin, {}).metrics]
    assert max(m4) < 0.06


def test_dco_exponent_option_raises_shaft_temperature():
    """Default n_high=1.78 (vs Eq. 12 as printed, T^2) slows R1 above 848 K and warms the shaft."""
    from bfmodel.model1d import simulate
    base = simulate("A", kinetics_overrides={"R1": {"D_CO": {"n_high": 2.0}}}, dz=0.05)
    alt = simulate("A", dz=0.05)
    assert alt.meta["T0_used"] > base.meta["T0_used"] + 15


def test_geometry_sections_and_profile_agree():
    """Named sections and the same shape given point by point give the same furnace."""
    case, _ = load_case("D")
    g1 = ShaftGeometry.from_dict(case["geometry"])
    g2 = ShaftGeometry.from_dict({"profile": {"z": list(g1.zp), "D": list(g1.Dp)}})
    assert g2.H == pytest.approx(g1.H)
    assert g2.volume() == pytest.approx(g1.volume(), rel=1e-9)
    assert [s["name"] for s in g1.sections()] == ["shaft", "belly", "bosh"]
    g3 = ShaftGeometry.from_dict(dict(case["geometry"], Lt=2.0, Lh=4.0))
    assert g3.H == pytest.approx(g1.H + 2.0)
    assert g3.diameter(1.0) == pytest.approx(g1.D0)
    assert g3.inner_volume() == pytest.approx(g3.volume() + np.pi * g1.D1 ** 2 / 4 * 4.0)
    with pytest.raises(ValueError):
        ShaftGeometry.from_dict({"profile": {"z": [0, 5, 3], "D": [7, 9, 9]}})


def test_other_geometry_runs():
    """A taller furnace with a throat: the 1D shooting still reaches the tuyere target."""
    p = simulate("A", overrides={"geometry": {"Lt": 1.5, "Ls": 20.0, "Db": 10.5}}, dz=0.05, tol=1e-4)
    assert p.meta["status"] == "ok"
    assert p.meta["H"] == pytest.approx(1.5 + 20.0 + 2.5 + 3.5)
    assert p["T"][-1] == pytest.approx(2200.0, abs=40.0)


def test_apply_angles_round_trip():
    """Setting the paper's own shaft/bosh angles gives back the same dimensions."""
    from bfmodel.geometry import ShaftGeometry, apply_angles
    case, _ = load_case("A")
    d = {k: case["geometry"][k] for k in ("D0", "Db", "D1", "Ls", "Lb", "Lbosh")}
    g = ShaftGeometry.from_dict(d)
    for sd, bd in (("Ls", "Lbosh"), ("Db", "D1"), ("D0", "D1")):
        e = apply_angles(d, g.omega1_deg, sd, g.omega2_deg, bd)  # noqa: E501
        for k in d:
            assert e[k] == pytest.approx(d[k], rel=1e-9)
    e = apply_angles(d, 85.0, "Ls")
    assert ShaftGeometry.from_dict(e).omega1_deg == pytest.approx(85.0)
