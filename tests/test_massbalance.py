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
