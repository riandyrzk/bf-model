"""Energy use and CO2 of the blast furnace itself, per tonne of hot metal (page Model, tab *Energy and CO2*).

Everything comes from the element balance (massbalance.py), so coke, coal, oil, limestone and ore as charged decide the result.

  CO2      Carbon leaves the furnace as CO2 and CO in the top gas. ``direct``: the CO2 in the top gas. ``total``: also the CO, counted as the
           CO2 it becomes when the gas is burnt later. The total is the carbon balance of IPCC (2006), Vol. 3, Eq. (4.9):
           carbon in - hot metal - dust, times 44/12.
  Energy   ``gross`` = heating value of coke, coal and oil + sensible heat of the hot blast. ``net`` = gross - heating value of the
           CO and H2 left in the top gas.

The boundary is the furnace: coke making, sintering, stove losses, oxygen making and electricity are not counted. Assumptions: README list 3m.
"""
from __future__ import annotations

from . import raceway as rw
from .massbalance import MassBalance, compute

MJ_KCAL = 4.1868e-3
M_C, M_CO2 = 12.011, 44.010
LHV_C = -rw.DH_CO2 * MJ_KCAL / M_C          # carbon to CO2 [MJ/kg], 32.8
LHV_OIL = 40.4                              # residual fuel oil [MJ/kg], net: IPCC (2006), Vol. 2, Table 1.2
LHV_CO, LHV_H2 = 282.98, 241.83             # [MJ/kmol], net, from standard heats of formation at 25 C
EVAPORATION = 2.442                         # water at 25 C [MJ/kg], gross -> net heating value of coal
IPCC_IRON = 1.35                            # t CO2 per t pig iron: default of IPCC (2006), Vol. 3, Table 4.1
FUELS = {"Coke": "Coke", "PCI (coal)": "Coal (PCI)", "Injected oil": "Oil"}


def coal_lhv(coal: dict) -> float:
    """Net heating value of dry coal [MJ/kg]: gross value less the evaporation of the water its hydrogen makes."""
    return coal["HHV"] - EVAPORATION * 18.015 / 2.016 * coal["H"]


def top_gas_co2(F_CO2: float, F_CO: float, hot_metal: float) -> dict:
    """CO2 and CO in the top gas [Nm3/h] -> kg CO2 per t hot metal; hot_metal in kg/h."""
    k = M_CO2 / rw.VM / hot_metal * 1e3
    return dict(direct=F_CO2 * k, from_CO=F_CO * k, total=(F_CO2 + F_CO) * k, eta=F_CO2 / (F_CO2 + F_CO))


def _stream(b: MassBalance, name: str):
    return next((s for s in b.streams if s.name == name), None)


def gas_flows(b: MassBalance) -> dict:
    """Dry top gas of a predicted element balance [Nm3/h]."""
    F = _stream(b, "Top gas").elements["C"] / M_C * rw.VM / (b.top_gas["CO"] + b.top_gas["CO2"])
    return {k: F * v for k, v in b.top_gas.items()}


def energy_and_co2(case: dict, b: MassBalance) -> dict:
    """case: furnace with the inputs merged in; b: predicted balance of the same inputs. Per t hot metal: GJ and kg CO2."""
    hm = _stream(b, "Hot metal").mass
    g = gas_flows(b)
    f = rw.feed(case["operation"], case["raceway"])
    per_t = lambda mj: mj / hm      # MJ/h / (kg/h) = GJ/t      # noqa: E731
    energy = {}
    for name, label in FUELS.items():
        s = _stream(b, name)
        if s:
            energy[label] = per_t(s.elements["C"] * LHV_C if name == "Coke" else
                                  s.mass * (LHV_OIL if name == "Injected oil" else coal_lhv(case["raceway"]["coal"])))
    energy["Hot blast"] = per_t(sum(f[k] * float(rw._h(k, case["raceway"]["T_blast"])) for k in ("O2", "N2", "H2O")) * MJ_KCAL)
    gas = per_t((g["CO"] * LHV_CO + g["H2"] * LHV_H2) / rw.VM)
    gross = sum(energy.values())

    skip = ("Top gas", "Hot metal", "Dust")
    k = M_CO2 / M_C / hm * 1e3
    sources = {FUELS.get(s.name, s.name): s.elements["C"] * k for s in b.streams if s.name not in skip and s.elements.get("C", 0.0) > 0}
    for name in ("Hot metal", "Dust"):
        sources[name] = -_stream(b, name).elements.get("C", 0.0) * k
    return dict(energy=energy, gross=gross, top_gas_energy=gas, net=gross - gas, sources=sources, hot_metal=hm,
                gas_MJ_Nm3=gas * hm / sum(g.values()), **top_gas_co2(g["CO2"], g["CO"], hm))


def model2d_co2(field, hot_metal: float) -> dict:
    """The same CO2 numbers from the 2D model. With the corrected heat data, FeO that is left at the tuyeres is reduced by coke in the
    hearth (as in operating.carbon_check); its CO is added here unless the run already had it in the gas (setting hearth_gas)."""
    t = field.meta["top_gas"]
    hearth = 0.0
    if "oxide_left" in field.meta and "hearth_CO" not in field.meta:
        hearth = 3.0 * rw.VM * field.meta["oxide_left"]
    return {**top_gas_co2(t["F"] * t["y"], t["F"] * t["x"] + hearth, hot_metal), "eta": t["y"] / (t["x"] + t["y"])}


def journal_co2(case: dict, observed: bool = False) -> dict:
    """CO2 from Table 4 of Muchi (1967). The measured column has no gas flow of its own here: it follows from the N2 of the blast."""
    mb = case["mass_balance"]
    o, i = mb["outputs"], mb["inputs"]
    g = o["top_gas_observed" if observed else "top_gas"]
    F = 60.0 * i["Fb"] * (1.0 - i.get("O2_blast", 0.21)) / g["N2"] if observed else o["F0"]
    return dict(top_gas_co2(F * g["CO2"], F * g["CO"], o["hot_metal_observed" if observed else "hot_metal"]), F=F,
                CO2=g["CO2"], CO=g["CO"])


def charged_co2(case: dict) -> float:
    """Total CO2 of the furnace file from its measured charge and hot metal [kg/t], without any gas analysis."""
    b = compute(case, observed=True)
    c = sum(s.elements.get("C", 0.0) * (1 if s.kind == "in" else -1) for s in b.streams if s.name != "Top gas")
    return c * M_CO2 / M_C / _stream(b, "Hot metal").mass * 1e3
