"""Tuyere zone: flame temperature (Muchi Eqs. 91-92), oxygen, coal, and their effect on the 2D model."""
import pytest

from bfmodel import load_case, simulate2d
from bfmodel.massbalance import compute
from bfmodel.operating import balance_case, carbon_check, default_inputs, model_overrides
from bfmodel.raceway import coal_formation_heat, feed, flame_temperature, gas, reference_eta


def flame(f="A", **change):
    case, _ = load_case(f)
    op, rw = dict(case["operation"]), dict(case["raceway"])
    for k, v in change.items():
        (rw if k in rw else op)[k] = v
    return flame_temperature(feed(op, rw), rw)


def test_eta_is_the_same_for_both_furnaces():
    """Not fitted together: A (1093 C blast, oil) and D (922 C, no oil) both need eta of about 0.4 for 2200 K."""
    eta = [reference_eta(load_case(f)[0]) for f in "AD"]
    assert eta == pytest.approx([0.38, 0.38], abs=0.03)


def test_printed_equation_91_gives_no_possible_eta_for_D():
    """With one C per O2 in the coke sensible heat (as printed) the flame is colder than 2200 K for D."""
    case, _ = load_case("D")
    rw = case["raceway"]
    f = feed(case["operation"], rw)
    half = {**f, "C_coke": f["C_coke"] - f["O2"]}
    assert flame_temperature(half, rw) < case["operation"]["T_tuyere_gas"]


def test_flame_temperature_sensitivities():
    t0, op = flame(), load_case("A")[0]["operation"]
    assert 60 < flame(T_blast=1466.0) - t0 < 80                    # +100 C blast
    assert 35 < flame(O2_blast=0.22) - t0 < 55                     # +1 % O2
    assert -60 < flame(humidity=op["humidity"] + 10) - t0 < -40    # +10 g/Nm3
    assert -30 < flame(pci=0.02 * 145.8e3) - t0 < -15              # +20 kg/t coal


def test_flame_temperature_of_a_published_pci_case():
    """200 kg/t coal, 1200 C blast with 26.8 % O2: 2117 C in the reference data, 2405 C in the authors' own
    model with coke at 1200 C (Bailera et al., ISIJ Int. 62 (2022) 2454, Table 4). Per t hot metal."""
    o2, n2 = 345.4 / 32.0, 826.7 / 28.014
    coal = {"C": 0.768, "H": 0.0415, "O": 0.051, "N": 0.0155}
    case, _ = load_case("A")
    coal["HHV"] = case["raceway"]["coal"]["HHV"] * 0.768 / 0.806
    op = dict(Fb=(o2 + n2) * 22.4 / 60, O2_blast=o2 / (o2 + n2), humidity=0.0)
    rw = dict(T_blast=1473.0, coal=coal, oil_analysis=case["raceway"]["oil_analysis"], pci=200.0, oil=0.0)
    assert 2117 < flame_temperature(feed(op, rw), rw, 1473.0) - 273 < 2405


def test_coal_heat_of_formation_is_small():
    assert abs(coal_formation_heat(load_case("A")[0]["raceway"]["coal"])) < 300      # kcal/kg, of 7700 heating value


def test_injection_conserves_elements():
    case, _ = load_case("A")
    i = {**default_inputs(case), "pci": 20.0, "O2_enrichment": 3.0}
    b = compute(balance_case(case, i), predicted=True)
    assert b.closure == pytest.approx(1.0, abs=1e-6)
    o = model_overrides(case, i)
    new, _ = load_case("A", o)
    f = feed(new["operation"], new["raceway"])
    g = gas(f)
    assert g["CO"] == pytest.approx(f["C_coke"] + f["C_inj"])
    assert new["operation"]["O2_blast"] == pytest.approx(0.24)


def test_too_much_coal_is_refused():
    case, _ = load_case("A")
    with pytest.raises(ValueError):
        model_overrides(case, {**default_inputs(case), "pci": 60.0, "coke": 40.0})


def test_blast_oxygen_and_coal_in_the_2d_model():
    case, _ = load_case("A")
    d = default_inputs(case)
    base = simulate2d("A")
    run = lambda **c: (i := {**d, **c}, simulate2d("A", model_overrides(case, i), init=base))     # noqa: E731
    _, hot = run(T_blast=d["T_blast"] + 100)
    assert hot.meta["converged"] and hot.mean("t")[-1] > base.mean("t")[-1] + 20
    i, pci = run(pci=10.0, coke=d["coke"] - 8.0)
    assert pci.meta["converged"]
    assert pci.meta["top_gas"]["w"] > base.meta["top_gas"]["w"] + 0.01          # hydrogen of the coal
    assert pci.meta["gas_in"]["F"] > base.meta["gas_in"]["F"]
    # coal replaces coke: the carbon balance stays closed with about 0.8 kg coke per kg coal
    assert carbon_check(case, i, pci)["ratio"] == pytest.approx(carbon_check(case, d, base)["ratio"], abs=0.05)
