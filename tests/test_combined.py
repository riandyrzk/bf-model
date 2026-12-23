"""Combined figure (Spirin, Yaroshenko & Lavrov 2016 layout): derived quantities follow from the balances."""
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "app"))

from bfmodel import simulate  # noqa: E402
from bfmodel.combined import FRAMES, M, derive, iron_phases, plot, thermal_boundary  # noqa: E402


@pytest.fixture(scope="module", params=["A", "D"])
def prof(request):
    return simulate(request.param, dz=0.05, tol=1e-5)


def test_iron_phases_stages_and_oxygen():
    pure = iron_phases([0.0, 1 / 9, 1 / 3, 1.0])
    for i, k in enumerate(("Fe2O3", "Fe3O4", "FeO", "Fe")):
        assert pure[k][i] == pytest.approx(100.0)
    fs = np.linspace(0, 1, 201)
    p = iron_phases(fs)
    assert np.allclose(sum(p.values()), 100.0)
    n = {k: p[k] / M[k] for k in p}                      # kgmol per 100 kg
    fe = 2 * n["Fe2O3"] + 3 * n["Fe3O4"] + n["FeO"] + n["Fe"]
    ox = 3 * n["Fe2O3"] + 4 * n["Fe3O4"] + n["FeO"]
    assert np.allclose(ox / fe, 1.5 * (1 - fs), atol=1e-3)


def test_gasified_carbon_closes_gas_carbon(prof):
    """q_g plus the limestone carbon equals the carbon the gas gains between tuyeres and top."""
    d = derive(prof)
    gas = prof["F"] * (prof["x"] + prof["y"]) / 22.4
    lime = np.trapezoid(prof["A"] * prof["R4"], prof.z)
    assert d["qg"][-1] * 3600 / 12.011 + lime == pytest.approx(gas[0] - gas[-1], rel=0.05)


def test_heat_capacity_flows_reproduce_solid_heating(prof):
    """Eq. (67) rebuilt from W_m, q_chem, q3 and q5 gives the slope of the solid temperature."""
    r = {k: prof[k] for k in ("t", "A", "Wm", "qchem", "q3", "R1", "R2", "R3", "R4", "R5", "R6")}
    q5 = 16 * r["R1"] + 28 * r["R3"] + 12 * r["R2"] + 44 * r["R4"] + 16 * r["R5"] + 12 * r["R6"]
    from bfmodel import load_case
    cs = load_case("A" if "(A)" in prof.meta["name"] else "D")[0]["burden"]["Cs"]
    rhs = r["A"] * (r["q3"] + r["qchem"] + (cs["a"] + cs["b"] * r["t"]) * r["t"] * q5) / r["Wm"]
    slope = np.gradient(r["t"], prof.z)
    mid = (prof.z > 7.0) & (prof.z < 13.0)               # smooth part; Fe2O3 -> Fe3O4 ends at 6.4-6.6 m
    assert np.allclose(rhs[mid], slope[mid], rtol=0.15, atol=1.5)


def test_boundary_is_where_co2_runs_out(prof):
    zb = thermal_boundary(prof)
    assert 18.0 < zb < 24.0
    assert prof.at("y", zb + 0.1) < 1e-3 < prof.at("y", zb - 1.0)


def test_figures_build(prof, tmp_path):
    import matplotlib
    matplotlib.use("Agg")
    import tabcombined
    plot(prof, tmp_path / "c.png")
    assert (tmp_path / "c.png").stat().st_size > 20_000
    fig = tabcombined.build(prof.to_frame(), prof.meta)
    assert len(fig.data) == sum(len(a["series"]) for f in FRAMES for a in f["axes"])
