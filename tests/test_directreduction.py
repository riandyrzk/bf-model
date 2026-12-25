"""Iron reduced directly or indirectly (directreduction.py)."""
from pathlib import Path

import numpy as np
import pytest

from bfmodel import load_case, simulate2d
from bfmodel.directreduction import HEAT, iron_reduction
from bfmodel.enthalpy import reaction_heats
from bfmodel.heatbalance import furnace_balance
from bfmodel.operating import corrected_overrides
from bfmodel.zones2d import reduction_split, zones

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module", params=[("A", "1967"), ("A", "corrected"), ("D", "corrected")], ids="-".join)
def run(request):
    furnace, heat = request.param
    over = corrected_overrides(load_case(furnace)[0]) if heat == "corrected" else {}
    case, kin = load_case(furnace, over)
    f = simulate2d(furnace, over, settings={"heat_data": heat})
    return heat, case, kin, f, iron_reduction(case, kin, f, case["mass_balance"]["outputs"]["hot_metal"])


def test_heats_agree_with_the_reaction_heats():
    h = reaction_heats()
    for key, name in (("direct", "R3"), ("CO", "R1_wus_to_fe"), ("H2", "R5_wus_to_fe")):
        assert HEAT[key] == pytest.approx(h[name] * 4.184e-3)
    assert HEAT["direct"] / 55.845 == pytest.approx(2.89, abs=0.01) and HEAT["CO"] / 55.845 == pytest.approx(-0.20, abs=0.01)


def test_routes_add_up(run):
    heat, case, kin, f, d = run
    q = d["routes"]
    assert sum(v["iron"] for v in q.values()) == pytest.approx(1.0) and all(v["iron"] >= 0 for v in q.values())
    direct = [q[k] for k in ("gasified", "melt", "hearth")]
    assert sum(v["iron"] for v in direct) == pytest.approx(d["share"])
    assert sum(v["heat"] for v in direct) == pytest.approx(d["heat"]) and sum(v["carbon"] for v in q.values()) == pytest.approx(d["carbon"])
    assert zones(f)["rd"] < d["oxygen_share"] < d["share"] < 1
    if heat == "corrected":            # FeO left at the tuyeres: the same heat as in the balance of the whole furnace
        assert q["hearth"]["heat"] == pytest.approx(furnace_balance(case, kin, f)["outputs"]["Reduction of the FeO left"], rel=0.02)


def test_carbon_reduces_only_wustite(run):
    """One direct O is counted as one Fe: holds if carbon takes hardly any oxygen while the ore is still Fe2O3 or Fe3O4."""
    f = run[3]
    direct = f["V"] * reduction_split(f)[1]
    assert np.sum(direct[f["fs"] < 1 / 3]) < 0.02 * np.sum(direct)


def test_page_shows_the_iron_basis():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=120).run()
    assert not at.exception and any("Iron reduced directly" in m.value for m in at.markdown)
    at.session_state["in_A_bed"] = "Burden flow and liquid"
    at.run()
    assert not at.exception and any("Iron reduced directly" in m.value for m in at.markdown)
