"""Gas speed and streamlines (bfmodel/gasflow.py), against Fig. 9(b) of Shen et al. (2015)."""
import numpy as np
import pytest

from bfmodel import gasflow as gf
from bfmodel import load_case, simulate2d
from bfmodel import shen2015 as sh
from bfmodel.layers import NEVER, payload
from bfmodel.operating import ore_profile


@pytest.fixture(scope="module")
def flow():
    return simulate2d("A", settings=sh.burden_flow_settings(ore_profile()))


@pytest.fixture(scope="module")
def mixed():
    return simulate2d("A", settings=ore_profile())


def test_speed_carries_the_gas(flow, mixed):
    for f in (flow, mixed):
        up, _ = gf.velocity(f)
        area = np.pi * f.R[:, None] ** 2 * f.area_frac
        volume = np.sum(up * f["void"] * area, axis=1) * 3600 * 273.0 / 10332.0                 # x p / T: Nm3/h
        i = 5
        assert np.sum(up[i] * f["void"][i] * area[i] * f["p"][i] / f["T"][i]) * 3600 * 273 / 10332 == pytest.approx(f.meta["top_gas"]["F"], rel=0.03)
        assert np.all(volume > 0) and np.all((f["void"] > 0.05) & (f["void"] < 0.6))


def test_streamlines(flow, mixed):
    for f in (flow, mixed):
        z, q = gf.streamlines(f, 7)
        assert len(z) == len(q) and np.all(np.diff(q, axis=1) > 0) and q.min() > 0 and q.max() < 1       # they never cross
        assert np.allclose(np.diff(q[0]), 1 / 7, atol=1e-6)                                                # evenly over the radius at the top
    edge = gf.raceway_edge(flow)
    assert np.all(gf.streamlines(flow, 7)[1][-1] > edge)                    # all gas comes out of the raceway
    assert gf.raceway_edge(mixed) is None and gf.deadman_top(mixed) is None
    assert np.nanmin(gf.deadman_top(flow)) > 0.9 * flow.meta["H"]


def test_payload_for_the_drawing(flow, mixed):
    case, _ = load_case("A")
    g = payload(case, flow)["gas"]
    assert g["raceway"] == pytest.approx(gf.raceway_edge(flow)) and min(g["deadman"]) < flow.meta["H"] and len(g["q"]) == len(g["u"])
    assert payload(case, mixed)["gas"]["deadman"] is None
    assert NEVER > flow.meta["H"]


def test_gas_speed_of_shen_2015():
    e = sh.gas_speed_error(sh.run())
    assert e["n"] == len(sh.gas_speed_points()) and 0.40 < e["void"] < 0.48     # the journal shows the speed between the particles
    assert e["rmse_shaft"] < 0.5


def test_gas_speed_with_burden_flow():
    e = sh.gas_speed_error(sh.run(setting="flow"))
    assert e["pct_range"] < 18 and e["rmse_shaft"] < 0.6
