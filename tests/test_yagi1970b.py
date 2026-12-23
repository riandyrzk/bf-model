"""Productivity validation, Yagi & Muchi, Trans. ISIJ 10 (1970) 392-405."""
from pathlib import Path

import numpy as np
import pytest

from bfmodel import kinetics as kn
from bfmodel import kinetics_vec as kv
from bfmodel import properties as pr
from bfmodel import yagi1970b as yb
from bfmodel.config import load_case
from bfmodel.model1d import Furnace1D

APP = Path(__file__).resolve().parent.parent / "app"


def _rates(p, **opts):
    case, kin = load_case("A", {"options": opts})
    m = Furnace1D(case, kin)
    q = dict(T=1250.0, t=1220.0, fs=0.5, fl=0.3, x=0.3, y=0.1, w=0.04, v=0.01, p=p, rho=1.28, G=5000.0)
    s = kn.LocalState(**q)
    one = {k: getattr(kn, f"rate_{k}")(s, m.env, kin, m.opts) for k in ("R1", "R2", "R4", "R5", "R6")}
    vec = kv.rates(**{k: np.array([v]) for k, v in q.items()}, env=m.env, kin=kin, opts=m.opts)
    return one, vec


@pytest.mark.parametrize("p", [1.4e4, 5e4])
def test_pressure_options_same_in_both_versions(p):
    one, vec = _rates(p, pressure_in_concentration=True, pressure_in_diffusivity=True)
    for k, v in one.items():
        assert vec[k][0] == pytest.approx(v, rel=1e-9)


def test_pressure_raises_the_rate_less_than_in_proportion():
    """P' raises the concentration and lowers the diffusivity (paper, Sec. II)."""
    on = dict(pressure_in_concentration=True, pressure_in_diffusivity=True)
    a, b = _rates(pr.P_STD, **on)[0]["R1"], _rates(4 * pr.P_STD, **on)[0]["R1"]
    assert a < b < 4 * a
    assert _rates(pr.P_STD)[0]["R1"] == pytest.approx(a)          # no change at 1 atm


def test_stored_runs():
    rows = yb.stored()
    assert all(r["ok"] and abs(r["carbon_ratio"] - 1) < 0.003 for r in rows)
    t = yb.target_temperature("journal")
    assert all(abs(r["t_end"] - t) < 4 for r in rows if r["setting"] == "journal")
    for r in yb.errors("journal"):
        assert r["nrmse"] < 6, r
    keys = {k[:2] for k in yb.operation_points()}
    for s in yb.config()["settings"]:
        assert keys == {k[:2] for k in yb.model_curves(s)}


def test_solve_reproduces_a_stored_run():
    r = next(q for q in yb.stored() if q["setting"] == "journal" and q["series"] == "P2.033" and q["figure"] == "profile")
    s = yb.solve(yb.condition("profile", "P2.033", 0), "journal", yb.target_temperature("journal"))
    assert s["ok"] and s["Wp"] == pytest.approx(r["Wp"], rel=0.01) and s["Cr"] == pytest.approx(r["Cr"], rel=0.01)


@pytest.mark.parametrize("view", ["Productivity", "Along the furnace"])
def test_page(view, monkeypatch):
    from streamlit.testing.v1 import AppTest
    monkeypatch.syspath_prepend(str(APP))
    at = AppTest.from_file(str(APP / "validation.py"), default_timeout=90)
    at.session_state["val_paper"], at.session_state["val70b_view"] = "Yagi & Muchi (1970), productivity", view
    at.run()
    assert not at.exception and not at.error
    assert len(at.dataframe[0].value) >= 5
