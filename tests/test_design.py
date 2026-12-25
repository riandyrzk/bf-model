"""Design for a given hot metal (design.py, list 3r)."""
from pathlib import Path

import pytest

from bfmodel.design import design, gas_limit, journal_values, start_values, with_process
from bfmodel.flows import balance_table, material_flows
from bfmodel.massbalance import basicity
from bfmodel.operating import ORES

ROOT = Path(__file__).resolve().parent.parent


@pytest.mark.parametrize("furnace", ["A", "D"])
def test_coke_and_blast_near_the_journal(furnace):
    case, spec, m = journal_values(furnace)
    d = design(case, spec)
    assert d.rates["coke"] == pytest.approx(m["coke"], rel=0.10)
    assert d.blast == pytest.approx(m["blast"], rel=0.07)
    assert sum(d.rates[k] for k in ORES) == pytest.approx(m["ore"], rel=0.02)


def test_the_design_is_what_was_asked_for():
    case, spec = start_values()
    d = design(case, spec)
    b = d.balance
    assert sum(s.mass for s in b.streams if s.name == "Hot metal") == pytest.approx(1000.0, abs=0.01)
    assert basicity(b.slag_comp)["B2"] == pytest.approx(spec["process"]["basicity"], abs=1e-4)
    assert d.losses == pytest.approx(spec["process"]["heat_loss"], abs=0.5)
    assert d.hot_metal["C"] == spec["hot_metal"]["C"] and sum(d.hot_metal.values()) == pytest.approx(1.0)
    fuel = sum(s.elements.get("C", 0.0) for s in b.streams if s.name in ("Coke", "PCI (coal)", "Injected oil"))
    assert sum(d.carbon.values()) == pytest.approx(fuel, abs=0.01)
    for e in ("Fe", "C", "O", "Si", "Ca", "N", "S", "P", "Ti", "Mn"):            # every element: in = out
        flow = {k: sum(s.elements.get(e, 0.0) for s in b.streams if s.kind == k) for k in ("in", "out")}
        assert flow["in"] == pytest.approx(flow["out"], rel=1e-3), e


def test_directions():
    case, spec = start_values()
    d = design(case, spec)
    more = design(case, with_process(spec, r_d=0.55))
    assert more.rates["coke"] > d.rates["coke"] and more.eta_w < d.eta_w
    assert gas_limit(case, with_process(spec, r_d=0.35)) > gas_limit(case, spec)          # less direct reduction needs more gas
    coal = design(case, {**spec, "blast": {**spec["blast"], "pci": 150.0}})
    assert 0.6 < (d.rates["coke"] - coal.rates["coke"]) / 50.0 < 1.0                      # coal replaces less than its own mass of coke
    assert design(case, spec, d.rates["coke"] + 30.0).losses > d.losses


def test_inputs_that_cannot_work():
    case, spec = start_values()
    with pytest.raises(ValueError):
        design(case, spec, 60.0)
    basic = design(case, {**spec, "mix": {"sinter": 100.0, "lump_ore": 0.0, "pellet": 0.0}})
    assert basic.lime_free and basic.rates["limestone"] == 0.0


@pytest.mark.parametrize("furnace, limit", [("A", 0.02), ("D", 0.03)])
def test_slag_analysis_of_the_journal(furnace, limit):
    """Without the part of the charge that has no analysis, the slag has the CaO and SiO2 that were measured."""
    case, spec, m = journal_values(furnace)
    d, q = design(case, spec), case["mass_balance"]["compositions"]["slag"]
    for k in ("CaO", "SiO2", "Al2O3"):
        assert d.balance.slag_comp[k] == pytest.approx(q[k], abs=limit), k
    assert d.slag == pytest.approx(m["slag"], rel=0.15)


def test_element_distribution():
    case, spec = start_values()
    spec["analyses"]["sinter"].update(V2O5=0.004, Nb2O5=0.001, S=0.0003)
    spec["to_metal"].update(P=0.9, Nb=0.5)
    d = design(case, spec)
    for r in d.distribution():
        assert r["charge"] == pytest.approx(sum(r[k] for k in ("metal", "slag", "gas", "dust")), rel=1e-6), r["element"]
        if r["element"] != "S":
            assert r["metal"] / (r["charge"] - r["dust"]) == pytest.approx(spec["to_metal"][r["element"]], abs=1e-4), r["element"]
        else:
            assert r["gas"] == pytest.approx(0.05 * r["charge"])
    assert {"V2O5", "Nb2O5", "P2O5"} <= set(d.balance.slag_comp)
    ca = {k: sum(s.elements.get("Ca", 0.0) for s in d.balance.streams if s.name == k or s.kind == k) for k in ("in", "Dust")}
    assert d.slag == pytest.approx((ca["in"] - ca["Dust"]) * 56.077 / 40.078 / d.balance.slag_comp["CaO"], rel=1e-4)      # CaO balance
    with pytest.raises(ValueError):
        design(case, {**spec, "hot_metal": {**spec["hot_metal"], "S": 0.01}})


def test_material_balance_table_and_flows():
    case, spec = start_values()
    spec["blast"]["oil"], spec["moisture"] = 20.0, {"coke": 0.04, "sinter": 0.01}
    d = design(case, {**spec, "scrap": 50.0})
    q = balance_table(d.balance, d.gas["H2O"] * 18.015)
    assert abs(q["relative"]) < 1e-9 and q["inputs"]["Scrap"] == 50.0
    assert sum(q["outputs"].values()) == pytest.approx(d.balance.total_out)
    n = sum(d.gas[k] * m for k, m in (("CO", 28.010), ("CO2", 44.009), ("H2", 2.016), ("N2", 28.014)))
    assert q["outputs"]["Top gas (dry)"] == pytest.approx(n, abs=0.5)                     # plus the little S that leaves with the gas
    flows = material_flows(d.balance)
    assert min(v for f in flows.values() for v in f.values()) > -1e-6
    for name, kg in q["inputs"].items():
        assert sum(sum(f.values()) for k, f in flows.items() if k[0] == name) == pytest.approx(kg, abs=1e-6), name
    for s in (s for s in d.balance.streams if s.kind == "out"):
        assert sum(sum(f.values()) for k, f in flows.items() if k[1] == s.name) == pytest.approx(s.mass, abs=1e-6), s.name
    assert set(flows["Flux", "Top gas"]) == {"C", "O"} and ("Blast", "Hot metal") not in flows and "Fe" in flows["Scrap", "Hot metal"]


def test_scrap_saves_ore_and_coke():
    case, spec = start_values()
    d, s = design(case, spec), design(case, {**spec, "scrap": 100.0})
    assert sum(d.rates[k] - s.rates[k] for k in ORES) == pytest.approx(100.0 / 0.584, rel=0.03)      # Fe of the mixed ore 58.4 %
    assert 15.0 < d.rates["coke"] - s.rates["coke"] < 45.0


def test_page():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "design.py"), default_timeout=60).run()
    assert not at.exception and not at.error and not at.warning
    first = float(at.metric[0].value)
    at.number_input(key="in_design_r_d").set_value(55.0).run()
    assert not at.exception and float(at.metric[0].value) > first
    at.segmented_control(key="in_design_view").set_value("Material to product").run()
    assert not at.exception
    at.segmented_control(key="in_design_mode").set_value("Typed in").run()
    at.number_input(key="in_design_coke").set_value(300.0).run()
    assert not at.exception and at.warning
    at.number_input(key="in_design_coke").set_value(100.0).run()
    assert not at.exception and at.error
    at.button(key="design_reset").click().run()
    assert not at.exception and float(at.metric[0].value) == first
