"""Effect of one factor on the calculated coke rate (cokefactors.py, list 3q)."""
from pathlib import Path

import pandas as pd
import pytest

from bfmodel import load_case
from bfmodel.cokefactors import FACTORS, changed_inputs, literature, solve_factor
from bfmodel.cokerate import solve_coke_rate
from bfmodel.composition import composition
from bfmodel.operating import ORES, default_inputs, ore_profile
from bfmodel.ores import separate

ROOT = Path(__file__).resolve().parent.parent


def masses(q):
    return {s.name: s for s in q.balance.streams}


def start(furnace="A", three=False):
    case, _ = load_case(furnace)
    i = default_inputs(case)
    if three:
        i = {**i, "sinter": 140.0, "lump_ore": 40.0, "pellet": 50.0, "materials": separate()}
    q = composition(case, i)
    return case, i, q, masses(q)["Hot metal"].mass / 1e3


@pytest.mark.parametrize("furnace, three", [("A", False), ("D", False), ("A", True)])
def test_only_the_named_factor_changes(furnace, three):
    case, i, q, hm = start(furnace, three)
    iron = lambda c: sum(s.elements.get("Fe", 0.0) for s in c.balance.streams if s.kind == "in")      # noqa: E731
    run = lambda k: composition(case, changed_inputs(case, k, i, hm, q.slag))                          # noqa: E731
    slag = run("slag")
    assert iron(slag) == pytest.approx(iron(q), rel=1e-9)
    assert masses(slag)["Slag"].mass - masses(q)["Slag"].mass == pytest.approx(100 * hm, rel=0.03)
    assert slag.basicity["B2"] == pytest.approx(q.basicity["B2"], abs=0.01)
    stone = run("limestone")
    assert iron(stone) == pytest.approx(iron(q), rel=1e-9) and stone.basicity["B2"] == pytest.approx(q.basicity["B2"], abs=0.01)
    assert masses(stone)["Limestone"].mass - masses(q)["Limestone"].mass == pytest.approx(50 * hm)
    assert masses(stone)["Slag"].mass == pytest.approx(masses(q)["Slag"].mass, rel=0.01)
    ash = changed_inputs(case, "ash", i, hm, q.slag)["materials"]["compositions"]["coke"]
    assert ash["C"] == pytest.approx(case["mass_balance"]["compositions"]["coke"]["C"] - 0.01)
    fe = changed_inputs(case, "Fe", i, hm, q.slag)
    assert iron(composition(case, fe)) - iron(q) == pytest.approx(10 * sum(i[k] for k in ORES), rel=1e-6)
    assert i == start(furnace, three)[1]                                   # the given inputs are not touched


def test_literature_names_known_factors():
    lit = literature()
    assert set(lit) <= set(FACTORS) and all(e["unit"] in ("%", "kg/t") and e["source"] for e in lit.values())


def test_saved_table():
    d = pd.read_csv(ROOT / "results" / "coke_factors.csv").set_index(["furnace", "factor"])
    assert len(d) == 2 * len(FACTORS) and d.converged.all()
    for f in "AD":
        q = d.loc[f]
        assert (q.loc[["T_blast", "Fe", "pci"], "change"] < 0).all() and (q.loc[["humidity", "slag", "limestone", "ash", "Si", "loss"], "change"] > 0).all()
        assert q.loc["Fe", "B2"] == pytest.approx(q.loc["loss", "B2"], abs=0.01) and q.loc["Si", "Si"] == pytest.approx(q.loc["loss", "Si"] + 0.1, abs=0.02)


def test_table_is_what_the_model_gives():
    b = solve_coke_rate("A", settings=ore_profile())
    d = pd.read_csv(ROOT / "results" / "coke_factors.csv").set_index(["furnace", "factor"])
    for k in ("slag", "Si"):
        r = solve_factor("A", k, b)
        assert r["converged"] and r["change"] == pytest.approx(d.loc[("A", k), "change"], abs=0.7)


def test_page():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=120).run()
    assert not at.exception and not at.error and any("Factor" in d.value.columns for d in at.dataframe)
    assert all(b.key != "go_factors" for b in at.button)                    # only with a calculated coke rate
