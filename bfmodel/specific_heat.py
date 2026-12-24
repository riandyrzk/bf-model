"""Specific heat of each burden component, Yagi & Muchi (1970) Eqs. (18)-(38).

c_i in kcal/kg C with t in **C**. The values are mean specific heats counted from 0 C (e.g. carbon 0.352 at
1000 C), so the enthalpy of a component is c_i t and its heat capacity is c_i + t dc_i/dt.
Outside a printed range the nearest expression is used.
"""
from __future__ import annotations

import numpy as np

M = {"Fe2O3": 159.70, "Fe3O4": 231.55, "FeO": 71.85, "Fe": 55.85, "CaCO3": 100.09, "CaO": 56.08}


def _q(t, a, b=0.0, c=0.0):
    return a + b * t + c * t * t, b + 2.0 * c * t


def cp(name: str, t: float) -> tuple[float, float]:
    """(c_i, dc_i/dt) at t [C]."""
    if name == "C":
        return _q(t, 0.1716, 0.344e-3, -0.1633e-6) if t <= 1000 else _q(t, 0.2920, 0.6617e-4)
    if name == "SiO2":
        return (_q(t, 0.1663, 0.1854e-3) if t <= 250 else
                _q(t, 0.2195, 0.5244e-4) if t <= 600 else _q(t, 0.2366, 0.235e-4))
    if name == "Al2O3":
        return _q(t, 0.1910, 0.1278e-3, -0.04799e-6)
    if name == "MnO":
        return _q(t, 0.1539, 0.2011e-4)
    if name == "MgO":
        return _q(t, 0.2200, 0.1104e-3, -0.06781e-6) if t <= 600 else _q(t, 0.2448, 0.0300e-3)
    if name == "CaCO3":
        return _q(t, 0.1941, 0.1428e-3, -0.06883e-6)
    if name == "CaO":
        return _q(t, 0.1845, 0.0530e-3) if t <= 400 else _q(t, 0.1980, 0.0200e-3)
    if name == "FeO":
        return _q(t, 0.1692, 0.1978e-4)
    if name == "Fe3O4":
        return _q(t, 0.1507, 0.1278e-3, -0.05536e-6)
    if name == "Fe2O3":
        return _q(t, 0.1520, 0.09500e-3) if t <= 300 else _q(t, 0.1636, 0.06200e-3)
    if name == "Fe":
        if t <= 768:
            return _q(t, 0.1073, 0.06115e-3)
        if t <= 906:
            return 0.1700, 0.0
        return 0.1504 + 22.25 / t, -22.25 / t ** 2
    if name == "pig":
        return 0.203, 0.0
    if name == "slag":
        return _q(min(t, 1700.0), 0.4083, -0.08600e-3)
    raise KeyError(name)


def coke_and_ore(t_K, Cs_ab: tuple, share: float):
    """Mean specific heats (ore, coke) [kcal/kg K], counted from 0 K, so that a stream carries c t with t in K.

    Coke: carbon, Yagi & Muchi (1970); the small step of that formula at 1000 C is taken out. Ore: what is left of the mean specific heat of the
    whole burden, Cs = a + b t (Muchi 1967), so the charge as a whole keeps it. share: mass share of coke in the charge.
    At 0 C both have the heat content of the burden."""
    t_K = np.asarray(t_K, float)
    a, b = Cs_ab
    t, ref = t_K - 273.15, (a + b * 273.15) * 273.15
    step = 1000.0 * (cp("C", 1000.0)[0] - cp("C", 1000.0 + 1e-9)[0])
    h = np.where(t <= 1000.0, t * _q(t, 0.1716, 0.344e-3, -0.1633e-6)[0], t * _q(t, 0.2920, 0.6617e-4)[0] + step)
    coke = (ref + h) / t_K
    return ((a + b * t_K) - share * coke) / (1.0 - share), coke


def burden_masses(ch: dict, fs: float, fl: float, total: float) -> dict[str, float]:
    """Mass flow of each component [kg/hr] at conversions fs, fl; carbon closes the total."""
    fe2, m = ch["FmH"], {}
    if fs < 1 / 9:
        a = fs * 9.0
        m["Fe2O3"], m["Fe3O4"] = fe2 * (1 - a) * M["Fe2O3"], fe2 * 2 / 3 * a * M["Fe3O4"]
    elif fs < 1 / 3:
        a = (fs - 1 / 9) / (2 / 9)
        m["Fe3O4"], m["FeO"] = fe2 * 2 / 3 * (1 - a) * M["Fe3O4"], fe2 * 2 * a * M["FeO"]
    else:
        a = (fs - 1 / 3) / (2 / 3)
        m["FeO"], m["Fe"] = fe2 * 2 * (1 - a) * M["FeO"], fe2 * 2 * a * M["Fe"]
    m["CaCO3"] = ch["FmL"] * (1 - fl) * M["CaCO3"]
    m["CaO"] = ch.get("CaO", 0.0) + ch["FmL"] * fl * M["CaO"]
    for k in ("SiO2", "Al2O3", "MnO", "MgO"):
        m[k] = ch.get(k, 0.0)
    m["C"] = max(total - sum(m.values()), 0.0)
    return m


def burden_cp(ch: dict, t_K: float, fs: float, fl: float, total: float, melted: bool) -> tuple[float, float]:
    """Mean specific heat and heat capacity d(c t)/dt of the burden [kcal/kg K] at solid temperature t_K."""
    # Slag and pig iron: Eqs. (37)-(38) are used as heat capacities (the falling slag expression contains the heat
    # of fusion, which the model takes up separately at the melting point).
    t = max(t_K - 273.15, 1.0)
    m = burden_masses(ch, fs, fl, total)
    liquid = {"Fe": "pig", "SiO2": "slag", "Al2O3": "slag", "CaO": "slag", "MgO": "slag", "MnO": "slag"}
    S = sum(m.values())
    c = h = 0.0
    for k, mi in m.items():
        ci, dci = cp(liquid.get(k, k) if melted else k, t)
        c += mi * ci
        h += mi * (ci if melted and k in liquid else ci + t * dci)
    return c / S, h / S
