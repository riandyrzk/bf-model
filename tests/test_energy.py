"""Energy use and CO2 of the blast furnace (energy.py)."""
import pytest

from bfmodel import load_case
from bfmodel.energy import LHV_C, charged_co2, coal_lhv, energy_and_co2, journal_co2
from bfmodel.operating import charged_reduction, default_inputs, model_overrides, predicted_balance


def result(name, **change):
    case0, _ = load_case(name)
    inputs = {**default_inputs(case0), **change}
    case, _ = load_case(name, model_overrides(case0, inputs))
    return energy_and_co2(case, predicted_balance(case0, inputs))


@pytest.mark.parametrize("f", ["A", "D"])
def test_carbon_sources_add_up_to_the_co2_of_the_gas(f):
    r = result(f)
    assert sum(r["sources"].values()) == pytest.approx(r["total"], rel=1e-9)
    assert r["direct"] + r["from_CO"] == pytest.approx(r["total"])


@pytest.mark.parametrize("f", ["A", "D"])
def test_co2_against_table_4(f):
    case, _ = load_case(f)
    r, m = result(f), journal_co2(case, observed=True)
    assert r["total"] == pytest.approx(m["total"], rel=0.05) and r["direct"] == pytest.approx(m["direct"], rel=0.10)
    assert charged_co2(case) == pytest.approx(m["total"], rel=0.05)          # measured charge against measured gas


@pytest.mark.parametrize("f", ["A", "D"])
def test_net_energy_covers_what_the_furnace_needs(f):
    """Independent check: reduction of the ore, carbon of the metal and dust, limestone, and the heat of metal, slag and top gas."""
    case, _ = load_case(f)
    b = predicted_balance(case, default_inputs(case))
    s = {q.name: q for q in b.streams}
    hm = s["Hot metal"].mass
    need = s["Hot metal"].elements["Fe"] / 55.845 * 412.1 * (1 - charged_reduction(case))     # 1/2 Fe2O3 -> Fe [MJ/kmol]
    need += (s["Hot metal"].elements["C"] + s["Dust"].elements["C"]) * LHV_C
    need += s["Limestone"].elements["C"] / 12.011 * 178.3 + s["Hot metal"].elements["Si"] / 28.086 * 910.7
    need += hm * 1.26 + s["Slag"].mass * 1.75 + s["Top gas"].mass * 1.05 * (209 - 25) / 1e3 * 1.0
    assert 0.95 < need / hm / result(f)["net"] <= 1.01                       # the rest is heat loss


def test_inputs_move_the_result():
    b, r = default_inputs(load_case("A")[0]), result("A")
    more = result("A", coke=b["coke"] + 5)
    assert more["total"] > r["total"] and more["gross"] > r["gross"]
    pci = result("A", pci=10.0)
    assert pci["energy"]["Coal (PCI)"] == pytest.approx(10e3 * coal_lhv(load_case("A")[0]["raceway"]["coal"]) / pci["hot_metal"])
    assert result("A", O2_enrichment=3.0)["direct"] > r["direct"]
    assert result("A", limestone=0.0)["total"] < r["total"]
