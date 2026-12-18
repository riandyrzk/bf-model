"""Mass balance (Muchi 1967 Tables 1, 3, 4, 5) must close."""
import pytest

from bfmodel import load_case
from bfmodel.massbalance import compute, sankey_data


@pytest.mark.parametrize("furnace,tol", [("A", 0.005), ("D", 0.01)])
def test_total_closes(furnace, tol):
    case, _ = load_case(furnace)
    b = compute(case)
    assert abs(b.closure - 1.0) < tol


@pytest.mark.parametrize("furnace", ["A", "D"])
def test_main_elements_close(furnace):
    case, _ = load_case(furnace)
    t = compute(case).element_table()
    rows = {r["element"]: r for r in t}
    for el in ["Fe", "C", "N"]:
        assert abs(rows[el]["closure_pct"] - 100.0) < 1.2, el


def test_observed_closes_A():
    case, _ = load_case("A")
    assert abs(compute(case, observed=True).closure - 1.0) < 0.01


@pytest.mark.parametrize("furnace", ["A", "D"])
def test_sankey_balanced(furnace):
    case, _ = load_case(furnace)
    b = compute(case)
    nodes, src, tgt, val = sankey_data(b)
    fz = nodes.index("BLAST FURNACE")
    v_in = sum(v for t, v in zip(tgt, val) if t == fz)
    v_out = sum(v for s_, v in zip(src, val) if s_ == fz)
    assert v_in == pytest.approx(v_out, rel=1e-9)


@pytest.mark.parametrize("furnace", ["A", "D"])
def test_predicted_reproduces_table4(furnace):
    """With the paper's inputs, the outputs computed from element balances match Table 4."""
    case, _ = load_case(furnace)
    out = case["mass_balance"]["outputs"]
    b = compute(case, predicted=True)
    assert b.closure == pytest.approx(1.0, abs=1e-9)
    m = {s.name: s.mass for s in b.streams if s.kind == "out"}
    assert m["Hot metal"] == pytest.approx(out["hot_metal"], rel=0.01)
    assert m["Slag"] == pytest.approx(out["slag"], rel=0.03)
    for sp in ("CO", "CO2", "N2"):
        assert b.top_gas[sp] == pytest.approx(out["top_gas"][sp], abs=0.005)


def test_predicted_varied_inputs_close():
    """Varied inputs (more pellet with its own analysis, PCI, O2 enrichment) still close at 100 %."""
    import copy
    case, _ = load_case("A")
    c = copy.deepcopy(case)
    mb = c["mass_balance"]
    mb["ore_split"] = {"sinter": 50, "lump_ore": 20, "pellet": 30}
    mb["compositions"]["pellet"] = {"TFe": 0.65, "FeO": 0.01, "SiO2": 0.03, "CaO": 0.02, "Al2O3": 0.01}
    mb["inputs"]["pci"] = 10e3
    mb["compositions"]["pci"] = {"C": 0.8, "H": 0.045, "O": 0.05, "N": 0.015, "SiO2": 0.05, "Al2O3": 0.03}
    mb["inputs"]["O2_blast"] = 0.25
    b = compute(c, predicted=True, eta_H2=0.3)
    assert b.closure == pytest.approx(1.0, abs=1e-9)
    assert not b.meta["warnings"]
    assert "PCI (coal)" in [s.name for s in b.streams]
    for r in b.element_table():
        if r["element"] not in ("P", "S"):
            assert r["closure_pct"] == pytest.approx(100.0, abs=1e-6)


def test_basicity_paper_slag():
    from bfmodel.massbalance import basicity
    case, _ = load_case("A")
    b = basicity(case["mass_balance"]["compositions"]["slag"])
    assert b["B2"] == pytest.approx(0.3954 / 0.3350)


@pytest.mark.parametrize("index,flux,target", [("B2", "limestone", 1.15), ("B3", "dolomite", 1.6)])
def test_solve_flux_hits_target(index, flux, target):
    from bfmodel.massbalance import basicity, solve_flux
    case, _ = load_case("D")
    rate, b = solve_flux(case, target, index, flux)
    assert rate > 0
    assert basicity(b.slag_comp)[index] == pytest.approx(target, abs=1e-3)
    assert b.closure == pytest.approx(1.0, abs=1e-9)
