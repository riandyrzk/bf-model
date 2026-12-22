"""Page Validation: metrics, verdicts and the page itself."""
from pathlib import Path

import numpy as np
import pytest

from bfmodel import available_furnaces, simulate
from bfmodel.model1d import Profile
from bfmodel.validation import assess, load_paper_points, validation_settings

APP = Path(__file__).resolve().parent.parent / "app"


def test_perfect_and_shifted_profiles_get_the_right_verdict():
    z = np.linspace(0, 24.7, 500)
    pts = load_paper_points("A")
    exact = {k: np.interp(z, *v) for k, v in pts.items()}
    rows = assess(Profile({"z": z, **exact}, {}), "A")
    assert len(rows) == 11 and all(r["ok"] and r["nrmse"] < 2 for r in rows)
    off = {r["variable"]: r for r in assess(Profile({"z": z, "T": exact["T"] * 1.25, "x": exact["x"] * 1.4}, {}), "A")}
    assert off["T"]["grade"] == "fair" and off["T"]["ok"] is False
    assert off["x"]["grade"] == "poor"


def test_model_against_muchi():
    cfg = validation_settings()
    assert set(cfg["cases"]) <= set(available_furnaces())
    r = {x["variable"]: x for x in assess(simulate("A", cfg["cases"]["A"]["overrides"], dz=0.05), "A")}
    for k in ("T", "t", "x", "w", "p", "rho_b", "rho", "F"):
        assert r[k]["nrmse"] < 10, k
    assert all(x["ok"] for x in r.values()) and r["fs"]["nrmse"] < 10 and r["y"]["nrmse"] < 10


@pytest.mark.parametrize("f,m", [("A", "1D"), ("A", "2D"), ("D", "1D")])
def test_page(f, m, monkeypatch):
    from streamlit.testing.v1 import AppTest
    monkeypatch.syspath_prepend(str(APP))
    at = AppTest.from_file(str(APP / "validation.py"), default_timeout=90)
    at.session_state["val_furnace"], at.session_state["val_model"] = f, m
    at.run()
    assert not at.exception and not at.error
    assert len(at.dataframe[0].value) >= 9 and "Error %" in at.dataframe[0].value


def test_ore_diameter_null_is_mean_diameter_and_previous_settings_fit_worse():
    v = validation_settings()["cases"]["A"]["variants"][-1]
    o = {"top": {"w0": 0.044}, "burden": {"d_ore": None}}
    assert v["overrides"]["burden"]["d_ore"] is None
    a = simulate("A", o, v["kinetics"], dz=0.05)
    b = simulate("A", {**o, "burden": {"d_ore": 2.97e-2}}, v["kinetics"], dz=0.05)
    assert np.allclose(a["fs"], b["fs"])
    r = {x["variable"]: x for x in assess(a, "A")}
    assert not r["fs"]["ok"]


def test_yagi1970_rate_does_not_decide_the_ore_size():
    """R1 on the 1970 profiles: T^2 with 2.1 cm ore fits as well as T^1.78 with the mean size, T^2 with the mean size does not."""
    from bfmodel import yagi1970 as yg
    old, new = yg.r1_on_paper_profiles(True)["mae"], yg.r1_on_paper_profiles(True, 2.0, d_ore=2.1e-2)["mae"]
    assert old < 0.5 and new < 0.5 and abs(new - old) < 0.05
    assert yg.r1_on_paper_profiles(True, 2.0)["mae"] > 1.2


@pytest.mark.parametrize("case", ["eta30_eq12", "eta42_eq12", "D"])
def test_page_1970(case, monkeypatch):
    from streamlit.testing.v1 import AppTest
    monkeypatch.syspath_prepend(str(APP))
    at = AppTest.from_file(str(APP / "validation.py"), default_timeout=90)
    at.session_state["val_paper"], at.session_state["val70_case"] = "Yagi & Muchi (1970)", case
    at.run()
    assert not at.exception and not at.error
    assert bool(at.warning) == (case == "eta42_eq12")       # this run stops below the melting level
    assert len(at.dataframe[0].value) >= 8
