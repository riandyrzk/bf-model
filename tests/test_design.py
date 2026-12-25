"""Design for a given hot metal (design.py, list 3r)."""
from pathlib import Path

import pytest

from bfmodel.design import design, gas_limit, journal_values, start_values, with_process
from bfmodel.massbalance import basicity
from bfmodel.operating import ORES

ROOT = Path(__file__).resolve().parent.parent


@pytest.mark.parametrize("furnace", ["A", "D"])
def test_coke_and_blast_near_the_journal(furnace):
    case, spec, m = journal_values(furnace)
    d = design(case, spec)
    assert d.rates["coke"] == pytest.approx(m["coke"], rel=0.10)
    assert d.blast == pytest.approx(m["blast"], rel=0.06)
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
    for e in ("Fe", "C", "O", "Si", "Ca", "N"):            # every element: in = out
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


def test_page():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(str(ROOT / "app" / "design.py"), default_timeout=60).run()
    assert not at.exception and not at.error and not at.warning
    first = float(at.metric[0].value)
    at.number_input(key="in_design_r_d").set_value(55.0).run()
    assert not at.exception and float(at.metric[0].value) > first
    at.segmented_control(key="in_design_mode").set_value("Typed in").run()
    at.number_input(key="in_design_coke").set_value(300.0).run()
    assert not at.exception and at.warning
    at.number_input(key="in_design_coke").set_value(100.0).run()
    assert not at.exception and at.error
    at.button(key="design_reset").click().run()
    assert not at.exception and float(at.metric[0].value) == first
