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
    assert r["y"]["nrmse"] < 20 and r["fs"]["nrmse"] < 30 and r["fl"]["nrmse"] < 30


@pytest.mark.parametrize("f,m", [("A", "1D"), ("A", "2D"), ("D", "1D")])
def test_page(f, m, monkeypatch):
    from streamlit.testing.v1 import AppTest
    monkeypatch.syspath_prepend(str(APP))
    at = AppTest.from_file(str(APP / "validation.py"), default_timeout=90)
    at.session_state["val_furnace"], at.session_state["val_model"] = f, m
    at.run()
    assert not at.exception and not at.error
    assert "variables are within the tolerance" in (at.warning or at.success)[0].value


def test_proposed_settings_and_ore_diameter_option():
    from bfmodel import load_case
    from bfmodel.model1d import Furnace1D
    assert Furnace1D(*load_case("A")).env["d_ore"] is None          # default unchanged: dp
    v = {c["label"]: c for c in validation_settings()["cases"]["A"]["variants"]}["Proposed, ore size fitted (2.1 cm)"]
    r = {x["variable"]: x for x in assess(simulate("A", {"top": {"w0": 0.044}, **v["overrides"]}, v["kinetics"], dz=0.04), "A")}
    assert all(x["ok"] for x in r.values())
    assert r["fs"]["nrmse"] < 10 and r["y"]["nrmse"] < 10
