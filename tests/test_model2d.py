"""Checks of the 2D model: agreement with 1D when radially uniform, conservation, radial effects."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from bfmodel import simulate, simulate2d  # noqa: E402
from bfmodel.validation import compare  # noqa: E402


@pytest.fixture(scope="module")
def one_column():
    """A single radial column with the 1D model's own tuyere-level gas: must reproduce the 1D model."""
    p1 = simulate("A", dz=0.02, tol=1e-5)
    gi = {k: float(p1[k][-1]) for k in ("F", "x", "y", "w", "v")}
    t_sl = float(p1["t"][np.argmax(p1["y"] < 1e-3)])     # where the 1D model runs out of CO2 (1372 K)
    f = simulate2d("A", settings=dict(nr=1, bosh_gas=gi, t_solution_loss=t_sl))
    return p1, f


@pytest.fixture(scope="module")
def field_D():
    return simulate2d("D", settings=dict(nr=6))


def test_one_column_matches_1d(one_column):
    p1, f = one_column
    assert f.meta["converged"]
    tg = f.meta["top_gas"]
    assert tg["T"] == pytest.approx(p1["T"][0], abs=25.0)
    assert tg["x"] == pytest.approx(p1["x"][0], abs=0.01)
    assert tg["y"] == pytest.approx(p1["y"][0], abs=0.01)
    m = f.mean_profile()
    for z in (5.0, 10.0, 15.0, 20.0):
        assert m.at("fs", z) == pytest.approx(p1.at("fs", z), abs=0.04)
        assert m.at("T", z) == pytest.approx(p1.at("T", z), abs=70.0)


def test_converges_and_conserves(field_D):
    f = field_D
    assert f.meta["converged"]
    gi, tg = f.meta["gas_in"], f.meta["top_gas"]
    n2_in = gi["F"] * (1 - gi["x"] - gi["y"] - gi["w"] - gi["v"])
    n2_out = tg["F"] * (1 - tg["x"] - tg["y"] - tg["w"] - tg["v"])
    assert n2_out == pytest.approx(n2_in, rel=1e-6)
    h_in = gi["F"] * (gi["w"] + gi["v"])
    h_out = tg["F"] * (tg["w"] + tg["v"])
    assert h_out == pytest.approx(h_in, rel=1e-6)


def test_paper_agreement_D(field_D):
    f = field_D
    tg = f.meta["top_gas"]
    assert tg["T"] == pytest.approx(575.0, abs=50.0)     # Table 6
    assert tg["x"] == pytest.approx(0.224, abs=0.03)     # Table 4
    assert tg["y"] == pytest.approx(0.198, abs=0.02)
    err = {r["variable"]: r["mae"] for r in compare(f.mean_profile(), "D")}
    assert err["T"] < 80 and err["y"] < 0.03 and err["fs"] < 0.1
    assert f.meta["p_bottom"] * 1e-4 == pytest.approx(2.83, abs=0.15)


def test_wall_is_cooler_than_centre(field_D):
    i = int(np.argmin(abs(field_D.z - 12.0)))
    assert field_D["T"][i, 0] > field_D["T"][i, -1] + 50


def test_less_ore_in_centre_heats_centre():
    f = simulate2d("D", settings=dict(nr=6, ore_profile={"r": [0, 0.3, 1.0], "rel": [0.4, 1.0, 1.1]}))
    assert f.meta["converged"]
    i = int(np.argmin(abs(f.z - 12.0)))
    assert f["T"][i, 0] > f["T"][i, 3] + 50
    assert f["fs"][i, 0] > f["fs"][i, 3]


def test_2d_other_geometry():
    """The 2D model on a furnace given point by point (throat, wider belly)."""
    geo = {"profile": {"z": [0.0, 1.5, 20.0, 22.5, 26.0], "D": [6.7, 6.7, 10.6, 10.6, 9.2]}}
    f = simulate2d("A", overrides={"geometry": geo}, settings=dict(nr=4, dz=0.25))
    assert f.meta["converged"]
    assert f.z[-1] == pytest.approx(26.0 - 0.125, abs=0.01)
    assert f.R[0] == pytest.approx(3.35, abs=1e-6)
    V = f.meta["volume_cells"]
    assert V == pytest.approx(f.meta["volume_geometry"], rel=1e-6)


def test_zones_split_and_order():
    """Indirect + direct = all ore oxygen removed; zones ordered top-down along each column."""
    from bfmodel.zones2d import boundary_depth, reduction_split, zones
    f = simulate2d("A")
    ind, dr = reduction_split(f)
    assert np.all(ind >= -1e-12) and np.all(dr >= -1e-12)
    assert np.allclose(ind + dr, f["R1"] + f["R3"] + f["R5"])
    zz = zones(f)
    assert 0.0 < zz["rd"] < 1.0
    assert 1200.0 < zz["t_mix"] < 1273.0 < zz["t_direct"] < 1323.0          # thin band around the switch at 1273 K
    assert sum(zz["volume_share"].values()) == pytest.approx(1.0)
    top, bot = boundary_depth(f, 1473.0), boundary_depth(f, 1673.0)
    ok = np.isfinite(top) & np.isfinite(bot)
    assert ok.any() and np.all(top[ok] <= bot[ok])


def test_raceway_inlet_annulus():
    """With a raceway, gas enters only through the outer annulus; moles are still conserved."""
    from bfmodel.model2d import Furnace2D
    from bfmodel import load_case
    case, kin = load_case("A")
    fz = Furnace2D(case, kin, {"raceway_depth": 1.35})
    R1 = fz.Rf[-1]
    assert fz.w_in[0] == 0.0 and fz.w_in[-1] == 1.0
    assert np.sum(fz.af * fz.w_in) == pytest.approx(1 - (1 - 1.35 / R1) ** 2)
    f = simulate2d("A", settings={"raceway_depth": 1.35})
    assert f.meta["converged"]


def test_layered_voids_keep_uniform_and_open_centre():
    """Layer voids (Dong et al. 2010) leave a uniform burden unchanged and make a coke-rich centre more permeable."""
    from bfmodel.model2d import Furnace2D
    from bfmodel import load_case
    case, kin = load_case("A")
    fu = Furnace2D(case, kin, {"layered_voids": True})
    assert np.allclose(fu.fa_z, 1.0) and np.allclose(fu.fb_z, 1.0)
    assert 0.40 < fu.eps_layers["ore"] < fu.eps_layers["coke"] < 0.60
    fc = Furnace2D(case, kin, {"layered_voids": True, "ore_profile": {"r": [0, 0.5, 1], "rel": [0.4, 1.1, 1.1]}})
    assert fc.fa_z[0] < 1.0 < fc.fa_z[-1] + 1e-9
    assert np.all(fc.fa_r < fc.fa_z)          # layers are easier to cross sideways (parallel)


def test_layered_flow_matches_the_finite_element_model():
    """Sloping layers as one directional bed (simulator) against the flow through every layer (Yagi et al. 1982)."""
    import importlib.util
    from pathlib import Path
    path = Path(__file__).resolve().parents[1] / "scripts" / "check_layered_flow.py"
    spec = importlib.util.spec_from_file_location("check_layered_flow", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    for angles, limit in (((35.0, 30.0), 10.0), ((0.01, 0.01), 3.0)):
        rows = mod.compare(*angles, refine=2)
        err = mod.errors(rows)
        assert err["gas flow"] < limit and err["pressure"] < 10.0
    steep = mod.compare(35.0, 30.0, refine=2)[1]
    assert steep["G"][0] > 1.1 * steep["G"][-1] and steep["G_fem"][0] > 1.1 * steep["G_fem"][-1]     # more gas in the centre


def test_layered_flow_with_reactions():
    """gas_flow = "layers" with the reactions: moles close, and less ore in the centre gives an inverted-V cohesive zone."""
    from bfmodel.zones2d import boundary_depth
    f = simulate2d("A", settings=dict(gas_flow="layers", layer_angles={"ore": 35.0, "coke": 30.0}, raceway_depth=1.35))
    assert f.meta["converged"]
    assert f.meta["m_ore"][0] < 0.7 < 1.1 < f.meta["m_ore"][-1]
    assert np.sum(f.area_frac * np.array(f.meta["m_ore"])) == pytest.approx(1.0, abs=1e-6)
    assert f.meta["p_bottom"] == pytest.approx(2.96e4, rel=0.05)          # Muchi (1967), Fig. 6; voids from the literature, not fitted
    top = boundary_depth(f, 1473.0)
    assert np.all(np.diff(top) > 0) and top[-1] - top[0] > 2.0
    tg = f.meta["top_gas"]
    N2_in = f.meta["gas_in"]["F"] * (1 - sum(f.meta["gas_in"][k] for k in "xywv"))
    assert tg["F"] * (1 - sum(tg[k] for k in "xywv")) == pytest.approx(N2_in, rel=1e-6)


def test_layer_options_are_checked():
    with pytest.raises(ValueError):
        simulate2d("A", settings=dict(gas_flow="layer"))
    with pytest.raises(ValueError):
        simulate2d("A", settings=dict(gas_flow="layers", layer_angles={"ore": 45.0, "coke": 20.0}))
