"""Tuyere zone: hot-blast temperature, oxygen enrichment, moisture, oil and coal -> gas entering the furnace.

Muchi (1967), Eqs. (91)-(92). The burning zone in front of the tuyeres is a closed system: blast, steam, oil,
coal and coke (at temperature t_c) become CO, H2 and N2. The heat of
reaction and the sensible heats give the theoretical flame temperature T_t. The mean gas temperature over
the tuyere level is T_m = (1 - eta) T_t + eta t_c, and the furnace models start from T_m.

t_c and eta are fixed per furnace (``t_c_ref`` and the file's own operating point). Letting t_c follow the
calculated burden temperature was tried and dropped: once the ore is fully reduced nothing absorbs heat any
more, burden and gas then heat each other up (2580 K for the coke with 3 % oxygen), which is not physical.

Two changes against the printed equations (README list 3f):
  * the coke carbon carries its sensible heat with 2 C per O2; the printed c' terms contain only one;
  * pulverised coal is added, with its heat of formation from the measured heating value (Hess).
Units: kmol/hr, kcal, K. Enthalpies are A T + B 1e-3 T^2 + C 1e5 / T, the forms inside Eq. (91).
"""
from __future__ import annotations

import math

VM = 22.4
T_REF = 298.0
CP = {                                      # (A, B, C) of h(T) [kcal/kmol], read from Eq. (91)
    "N2": (6.50, 0.50, 0.0), "O2": (8.27, 0.129, 1.877), "H2O": (7.16, 1.29, 0.0), "C": (2.93, 1.00, 0.0),
    "CO": (6.60, 0.60, 0.0), "H2": (6.62, 0.405, 0.0),
}
DH_CO = -26416.0                            # C + 1/2 O2 = CO        [kcal/kmol], Eq. (91): 52 832 / 2
DH_STEAM = 31382.0                          # H2O + C = CO + H2      [kcal/kmol], Eq. (91)
DH_CO2, DH_H2O_LIQ = -94052.0, -68317.0     # formation at 298 K, used only for the heat of formation of coal
T_INJ = 298.0                               # K, coal and oil as injected


def _h(sp: str, T: float) -> float:
    """Sensible heat above 298 K [kcal/kmol]."""
    a, b, c = CP[sp]
    f = lambda x: a * x + b * 1e-3 * x * x + c * 1e5 / x      # noqa: E731
    return f(T) - f(T_REF)


def coal_formation_heat(coal: dict) -> float:
    """Heat of formation of dry coal [kcal/kg] from its analysis (mass fractions) and higher heating value [MJ/kg]."""
    return coal["C"] / 12.011 * DH_CO2 + coal["H"] / 2.016 * DH_H2O_LIQ + coal["HHV"] * 1000.0 / 4.1868


def feed(op: dict, rw: dict) -> dict:
    """Streams into the burning zone [kmol/hr]. ``op``: operation block, ``rw``: raceway block of the furnace file."""
    o2f = op.get("O2_blast", 0.21)
    Fb = 60.0 * op["Fb"]
    coal, oil = rw["coal"], rw["oil_analysis"]
    pci, w_oil = rw.get("pci", 0.0), rw.get("oil", 0.0)
    f = dict(O2=Fb * o2f / VM, N2=Fb * (1.0 - o2f) / VM,
             H2O=op["humidity"] * op.get("Fb_wet", op["Fb"]) * 60.0 / 18000.0,
             C_inj=pci * coal["C"] / 12.011 + w_oil * oil["C"] / 12.011,
             H2_inj=pci * coal["H"] / 2.016 + w_oil * oil["H"] / 2.016,
             O_coal=pci * coal["O"] / 15.999, N2_coal=pci * coal["N"] / 28.014, pci=pci)
    f["C_total"] = 2.0 * f["O2"] + f["H2O"] + f["O_coal"]           # all oxygen leaves as CO
    f["C_coke"] = f["C_total"] - f["C_inj"]
    if f["C_coke"] <= 0:
        raise ValueError("more injected carbon than this blast can burn: lower the PCI (or oil), or add oxygen")
    return f


def gas(f: dict) -> dict:
    """Gas leaving the burning zone [kmol/hr]."""
    return dict(CO=f["C_total"], H2=f["H2O"] + f["H2_inj"], N2=f["N2"] + f["N2_coal"])


def flame_temperature(f: dict, rw: dict, t_c: float | None = None) -> float:
    """Theoretical flame temperature T_t [K], Eq. (91) in general form; t_c: coke temperature [K] (default t_c_ref)."""
    t_c = rw["t_c_ref"] if t_c is None else t_c
    T_b = rw["T_blast"]
    q = (f["O2"] * _h("O2", T_b) + f["N2"] * _h("N2", T_b) + f["H2O"] * _h("H2O", T_b)
         + f["C_coke"] * _h("C", t_c))                               # sensible heat in
    # reactions at 298 K: O2 and coal oxygen burn carbon to CO, steam is gasified; oil counts as C and H2
    q -= (2.0 * f["O2"] + f["O_coal"]) * DH_CO + f["H2O"] * DH_STEAM
    q += f["pci"] * coal_formation_heat(rw["coal"])
    g = gas(f)
    A = sum(n * CP[s][1] for s, n in g.items()) * 1e-3
    B = sum(n * CP[s][0] for s, n in g.items())
    q += (A * T_REF + B) * T_REF
    return (math.sqrt(B * B + 4.0 * A * q) - B) / (2.0 * A)


def reference_eta(case: dict) -> float:
    """eta of Eq. (92) that gives the file's T_tuyere_gas at the file's own operating point.

    Eq. (92) needs the raceway depth and the coke size there, which the paper does not give.
    """
    rw, op = case["raceway"], case["operation"]
    T_t = flame_temperature(feed(op, rw), rw)
    return (T_t - op["T_tuyere_gas"]) / (T_t - rw["t_c_ref"])


def tuyere_gas_temperature(op: dict, rw: dict, eta: float) -> float:
    """Eq. (92): mean gas temperature T_m over the tuyere level [K]."""
    return (1.0 - eta) * flame_temperature(feed(op, rw), rw) + eta * rw["t_c_ref"]


def summary(case: dict) -> dict:
    """Key figures of the tuyere zone (temperatures in K, carbon in kg/hr, gas in Nm3/hr)."""
    op, rw = case["operation"], case["raceway"]
    f = feed(op, rw)
    return dict(T_flame=flame_temperature(f, rw), coke_carbon=12.011 * f["C_coke"], injected_carbon=12.011 * f["C_inj"],
                bosh_gas=VM * sum(gas(f).values()), O2_added=60.0 * op["Fb"] * (op.get("O2_blast", 0.21) - 0.21) / 0.79)
