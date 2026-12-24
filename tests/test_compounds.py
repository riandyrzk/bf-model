"""Balance of the compounds (list 3k): every input counted once, closed for total iron and the slag oxides."""
from pathlib import Path

import pytest

from bfmodel import load_case
from bfmodel.composition import assumed_point, composition
from bfmodel.compounds import GANGUE, IRON, TOTAL_FE, compound_balance, measured_check, with_magnetite
from bfmodel.massbalance import compute, frac
from bfmodel.operating import default_inputs
from bfmodel.ores import separate

ROOT = Path(__file__).resolve().parent.parent


def rows(b, **kw):
    return {q["compound"]: q for q in compound_balance(b, **kw)}


def cases():
    a, d = load_case("A")[0], load_case("D")[0]
    i = default_inputs(a)
    mixed = {**i, "pellet": 60.0, "sinter": 90.0, "pci": 15.0, "oil": 0.0, "materials": separate()}
    modern, ref, charge = assumed_point(a)
    return [composition(a, i).balance, composition(d, default_inputs(d)).balance, composition(a, mixed).balance,
            composition(modern, {**i, "pci": 15.0}, ref=ref, **charge).balance]


@pytest.mark.parametrize("n", range(4))
@pytest.mark.parametrize("magnetite", [True, False])
def test_iron_and_slag_oxides_close(n, magnetite):
    b = cases()[n]
    r = rows(b, magnetite=magnetite)
    for k in (TOTAL_FE, *GANGUE):
        assert r[k]["closure"] == pytest.approx(1.0, abs=1e-9), k
    el = {q["element"]: q for q in b.element_table()}
    assert r[TOTAL_FE]["total_in"] == pytest.approx(el["Fe"]["inputs_kg_h"])
    for k, e in (("SiO2", "Si"), ("Al2O3", "Al"), ("CaO", "Ca"), ("MgO", "Mg"), ("MnO", "Mn")):
        assert r[k]["total_in"] * frac(k, e) == pytest.approx(el[e]["inputs_kg_h"]), k


def test_oxides_used_up_equal_iron_formed_plus_oxygen():
    b = cases()[0]
    for m in (True, False):
        r = rows(b, magnetite=m)
        used = -sum(r[k]["converted"] * frac(k, "Fe") for k in IRON[:3])
        assert used == pytest.approx(r["Fe"]["converted"])
        assert r["FeO"]["total_in"] == pytest.approx(0.0, abs=1e-6) if m else r["Fe3O4"]["total_in"] == 0.0


def test_magnetite_keeps_mass_and_leaves_an_excess_of_feo():
    c = {"FeO": 10.0, "Fe2O3": 5.0}
    m = with_magnetite(c)
    assert sum(m.values()) == pytest.approx(15.0, rel=1e-4) and m["Fe2O3"] == 0.0 and m["FeO"] > 7.0


def test_coal_ash_and_own_analyses_are_counted():
    r = rows(cases()[2])
    ores = separate()["compositions"]
    assert r["CaO"]["inputs"]["Pellet"] == pytest.approx(60e3 * ores["pellet"]["CaO"])
    assert r["SiO2"]["inputs"]["PCI (coal)"] > 500


def test_measured_outputs_of_the_journal():
    """Not closed by construction: hot metal and slag as observed. MgO is known to be poor."""
    case, _ = load_case("A")
    r = {q["compound"]: q["closure"] for q in measured_check(case, cases()[0])}
    for k in (TOTAL_FE, "SiO2", "Al2O3", "CaO"):
        assert r[k] == pytest.approx(1.0, abs=0.05), k
    assert r["MgO"] == pytest.approx(0.82, abs=0.01) and "MnO" not in r


def test_table_4_outputs_do_not_have_to_close():
    b = compute(load_case("D")[0], observed=True)
    assert abs(rows(b)["SiO2"]["difference"]) > 1000


def test_page_shows_the_compounds():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=90).run()
    assert not at.exception and not at.error
    find = lambda col: [d.value.set_index(col) for d in at.dataframe if col in d.value.columns]     # noqa: E731
    out = find("Out")[0]
    assert out.loc["Fe total", "Out / in %"] == "100.0" and find("In")[0].loc["Fe3O4", "Sinter"] == "52.12"
    assert any("Out, measured" in d.value.columns for d in at.dataframe)
    at.segmented_control(key="in_A_iron").set_value("FeO (laboratory)").run()
    assert not at.exception and find("In")[0].loc["Fe3O4", "Sinter"] == "–"
