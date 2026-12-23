"""Finite element model of Yagi, Takeda & Omori, Trans. ISIJ 22 (1982) 884-892."""
import math
from pathlib import Path

import numpy as np
import pytest

from bfmodel import yagi1982 as y

APP = Path(__file__).resolve().parent.parent / "app"


@pytest.fixture(scope="module")
def runs():
    return {c: y.solve(c) for c in ("1", "2", "3", "4", "5", "A", "B")}


def test_mesh():
    cfg = y.config()
    m = y.build_mesh(cfg, "fig2")
    assert (m.area > 0).all()
    s = y.Shape(cfg)
    assert m.vol.sum() == pytest.approx(s.volume_below(s.top, "ore"), rel=0.003)      # whole bed filled
    v1 = m.vol[m.layer == 1].sum()
    assert v1 == pytest.approx(cfg["meshes"]["fig2"]["V_ore"], rel=0.02)
    assert m.vol[m.layer == 20].sum() == pytest.approx(cfg["meshes"]["fig2"]["V_coke"], rel=0.02)   # constant on descent
    assert (m.kind == y.COHESIVE).sum() == 2 * sum(b - a + 1 for a, b in cfg["meshes"]["fig2"]["cohesive"].values())
    zw = m.z[m.wall_nodes]                                   # Fig. 5: belly between surfaces 36 and 42, bosh ends at 53
    assert zw[35] == pytest.approx(13.8, abs=0.4) and zw[52] == pytest.approx(6.8, abs=0.4)


def test_uniform_bed_gives_the_ergun_pressure_drop():
    """One material in a cylinder with flat layers: compare with the one-dimensional Ergun equation, Eq. (2)."""
    flat = {"furnace": {"profile": [[0, 5], [30, 5]], "z_centre": 30.0}, "angles": {"ore": 0.0, "coke": 0.0},
            "operation": {"T_top": 1000.0, "T_gas_in": 1000.0}}
    same = {k: {"d": 0.03, "phi": 0.9, "void": 0.4} for k in ("ore", "coke", "cohesive", "raceway")}
    r = y.solve("4", overrides={**flat, "layers": same})
    m, G = r.mesh, 205.0 / (math.pi * 25)
    mu = y.viscosity(1000.0) / 3600
    f = 150 * 0.6 ** 2 * mu * G / (0.027 ** 2 * 0.4 ** 3) + 1.75 * 0.6 * G * G / (0.027 * 0.4 ** 3)
    axis = np.isclose(m.r, 0)
    p2 = np.interp(15.0, m.z[axis][::-1], r.P[axis][::-1]) ** 2 - 0.167e6 ** 2             # p dp = f R T / M dz
    assert p2 == pytest.approx(2 * f * y.RGAS * 1000 / 0.028 * 15, rel=0.01)


def test_flow_agrees_with_the_paper(runs):
    assert all(r.meta["converged"] for r in runs.values())
    e = {(c, q["variable"]): q["nrmse"] for c in "45AB" for q in (y.errors(runs[c]) if c != "5" else [])}
    assert e["4", "P"] < 3 and e["4", "P_wall"] < 3
    assert e["A", "G"] < 8 and e["B", "G"] < 8
    assert e["A", "P"] < 15 and e["B", "P"] < 28                                      # too high, see README
    assert e["A", "Tg"] < 6 and e["A", "Ts"] < 7
    assert e["B", "Tg"] < 10 and e["B", "Ts"] < 11
    drop = {c: r.P.max() for c, r in runs.items()}
    assert 5e3 < drop["2"] - drop["1"] < 15e3                                          # paper: about 10 kPa
    top = lambda c: runs[c].at("G", [0.3], [29.8])[0]                                   # noqa: E731
    assert top("3") > 1.1 * top("1")                                                   # more gas in the centre
    assert drop["5"] < drop["4"]                                                       # cohesive layers off the wall


@pytest.mark.parametrize("c", ["A", "B"])
def test_heat_balance_closes(runs, c):
    q = y.heat_balance(runs[c])
    assert q["gas"] == pytest.approx(q["solid"], rel=0.04)
    assert runs[c].Ts.min() > 290 and runs[c].Tg.max() < 1815


def test_void_equations():
    assert y.void_ore(0.0214) == pytest.approx(0.448, abs=0.002) and y.void_coke(0.0477) == pytest.approx(0.522, abs=0.002)   # Fig. 7


@pytest.mark.parametrize("case", ["4", "A", "B"])
def test_page(case, monkeypatch):
    from streamlit.testing.v1 import AppTest
    monkeypatch.syspath_prepend(str(APP))
    at = AppTest.from_file(str(APP / "validation.py"), default_timeout=90)
    at.session_state["val_paper"], at.session_state["val82_case"] = "Yagi et al. (1982), 2D", case
    at.run()
    assert not at.exception and not at.error
    assert len(at.dataframe[0].value) == (2 if case == "4" else 4)
