"""Heat content of gas and burden for the corrected heat balance (setting ``heat_data = "corrected"`` of the 2D model).

Muchi (1967) calls Eq. (78) a mean specific heat and uses it as C T in Eq. (66). Its coefficients are those of the true specific heat: their
integral is what his own Eq. (91) uses for the flame temperature. The part that grows with temperature is therefore counted twice, and the furnace
gets about 19 % more heat with the tuyere gas than the burning zone gives. Here everything is a heat content above 25 C:

* gas: integral of Eq. (78), with 0.10 x instead of the printed 0.60 x (Eq. (91) has 6.60 for CO, and 6.50 + 0.10 = 6.60);
* burden: every component by itself, Yagi & Muchi (1970) Eqs. (18)-(38); their expressions for pig iron and slag contain the heat of fusion;
* heats of reaction at 25 C from standard heats of formation, because the heat contents start at 25 C;
* gas made or used by a reaction takes its heat content along.

Units: kcal, kmol, kg, hr, K. Assumptions: README list 3l.
"""
from __future__ import annotations

import numpy as np

from .specific_heat import M, cp

T_REF, VM, KCAL = 298.15, 22.4, 4.184
GAS = {  # (a, b, c) of cp = a + b T - c / T^2 [kcal/kmol K], pure gases of Eq. (78)
    "CO": (6.60, 1.20e-3, 0.0), "CO2": (10.50, 2.40e-3, 2.00e5), "H2": (6.62, 0.81e-3, 0.0), "H2O": (7.16, 2.58e-3, 0.0), "N2": (6.50, 1.00e-3, 0.0)}
FORMATION = {"Fe2O3": -824.2, "Fe3O4": -1118.4, "FeO": -272.0, "CO": -110.53, "CO2": -393.52, "H2O": -241.83,       # kJ/mol at 25 C (NIST-JANAF)
             "CaCO3": -1206.9, "CaO": -635.1}
FUSION_FEO = 80.0           # kcal/kg, 24.1 kJ/mol (NIST-JANAF); the 1970 paper has no molten FeO
GANGUE = ("SiO2", "CaO", "MgO", "MnO", "Al2O3")


def reaction_heats() -> dict:
    """Heats of R1-R7 at 25 C [kcal/kmol], keys as in data/kinetics.yaml."""
    f = {**FORMATION, "C": 0.0, "Fe": 0.0, "H2": 0.0}
    r = lambda out, inp: 1e3 / KCAL * (sum(n * f[k] for k, n in out.items()) - sum(n * f[k] for k, n in inp.items()))     # noqa: E731
    out = {}
    for name, red, ox in (("R1", "CO", "CO2"), ("R5", "H2", "H2O")):
        out[f"{name}_hem_to_mag"] = r({"Fe3O4": 2, ox: 1}, {"Fe2O3": 3, red: 1})
        out[f"{name}_mag_to_wus"] = r({"FeO": 3, ox: 1}, {"Fe3O4": 1, red: 1})
        out[f"{name}_wus_to_fe"] = r({"Fe": 1, ox: 1}, {"FeO": 1, red: 1})
    out.update(R2=r({"CO": 2}, {"C": 1, "CO2": 1}), R3=r({"Fe": 1, "CO": 1}, {"FeO": 1, "C": 1}), R4=r({"CaO": 1, "CO2": 1}, {"CaCO3": 1}),
               R6=r({"CO": 1, "H2": 1}, {"C": 1, "H2O": 1}), R7=r({"CO2": 1, "H2": 1}, {"CO": 1, "H2O": 1}))
    return out


# ------------------------------------------------------------------ gas
def h_gas(sp: str, T):
    """Heat content above 25 C [kcal/kmol]."""
    a, b, c = GAS[sp]
    return a * (T - T_REF) + 0.5 * b * (T * T - T_REF ** 2) + c * (1.0 / T - 1.0 / T_REF)


def gas_mix(T, x, y, w, v):
    """(heat content above 25 C [kcal/Nm3], specific heat [kcal/Nm3 K]) of CO x, CO2 y, H2 w, H2O v, rest N2."""
    h = c = 0.0
    for sp, n in zip(("CO", "CO2", "H2", "H2O", "N2"), (x, y, w, v, 1.0 - x - y - w - v)):
        a, b, e = GAS[sp]
        h, c = h + n * h_gas(sp, T), c + n * (a + b * T - e / T ** 2)
    return h / VM, c / VM


def reaction_gas_heat(R: dict, T, t):
    """Heat content that gas made by the reactions (at burden temperature t) carries out of the burden, less that of the gas used
    (at gas temperature T) [kcal/m3 hr]. The shift reaction stays within the gas."""
    H, h = (lambda s: h_gas(s, T)), (lambda s: h_gas(s, t))
    return (R["R1"] * (h("CO2") - H("CO")) + R["R2"] * (2 * h("CO") - H("CO2")) + R["R3"] * h("CO") + R["R4"] * h("CO2")
            + R["R5"] * (h("H2O") - H("H2")) + R["R6"] * (h("CO") + h("H2") - H("H2O")) + R["R7"] * (H("CO2") + H("H2") - H("CO") - H("H2O")))


# ------------------------------------------------------------------ burden
_GRID = np.arange(0.0, 3001.0, 50.0)            # C; heat contents linear in between, which spreads the steps between the printed ranges over 50 K
_RAW = {k: np.array([cp(k, max(t, 1e-6))[0] * t for t in _GRID])
        for k in ("C", "Fe", "FeO", "Fe3O4", "Fe2O3", "CaCO3", *GANGUE, "pig", "slag")}
_TAB = {k: v - np.interp(T_REF - 273.15, _GRID, v) for k, v in _RAW.items() if k not in ("pig", "slag")}
_TAB["Fe_l"], _TAB["slag_l"] = _RAW["pig"] - 25.0 * 0.107, _RAW["slag"] - 25.0 * 0.20      # above solid iron and slag of 25 C
_TAB["FeO_l"] = _TAB["FeO"] + FUSION_FEO


def h_solid(name: str, t):
    """(heat content above 25 C [kcal/kg], specific heat [kcal/kg K]) at t [K]; *_l: molten."""
    tc = np.clip(np.asarray(t, float) - 273.15, 0.0, _GRID[-1] - 1e-6)
    i = (tc // 50.0).astype(int)
    tab = _TAB[name]
    slope = (tab[i + 1] - tab[i]) / 50.0
    return tab[i] + slope * (tc - _GRID[i]), slope


def coke_bulk(case: dict) -> float:
    """Bulk density of the coke layer [kg/m3], from the charge table (Muchi 1967, Table 1), unless the case gives its own."""
    if case["burden"].get("coke_bulk"):
        return case["burden"]["coke_bulk"]
    q = case["charge"]["materials"]["coke"]
    return 1e3 * q["mass"] / q["vol"]


def gangue_shares(case: dict) -> dict:
    """Mass shares of the oxides in the gangue of the ore (Muchi 1967, Table 5)."""
    ore = case["mass_balance"]["compositions"]["ore"]
    s = {k: ore.get(k, 0.0) for k in GANGUE}
    return {k: v / sum(s.values()) for k, v in s.items()}


class Burden:
    """Heat flow of the burden. fe2, lime: Fe2O3 and CaCO3 charged [kmol/hr per column]; carbon and gangue [kg/hr per column]."""

    def __init__(self, fe2, lime, carbon, gangue, shares: dict, t_range):
        self.fe2, self.lime, self.carbon, self.gangue = fe2, lime, carbon, gangue
        self.shares, self.t_range = shares, t_range

    def iron(self, fs) -> dict:
        """kg/hr of the iron phases at the degree of reduction fs."""
        a = np.clip(9.0 * fs, 0, 1)
        b = np.clip((fs - 1 / 9) / (2 / 9), 0, 1)
        c = np.clip((fs - 1 / 3) / (2 / 3), 0, 1)
        return {"Fe2O3": self.fe2 * (1 - a) * M["Fe2O3"], "Fe3O4": self.fe2 * 2 / 3 * (a - b) * M["Fe3O4"],
                "FeO": self.fe2 * 2 * (b - c) * M["FeO"], "Fe": self.fe2 * 2 * c * M["Fe"]}

    def heat(self, t, fs, fl, carbon, parts: bool = False, molten: float | None = None):
        """(heat flow above 25 C [kcal/hr], its slope with t [kcal/hr K]); fs: array or list of (share, fs) for several ores.
        carbon: kg/hr left. parts: return the heat of fusion alone instead.
        molten: share of iron, FeO and slag that is liquid; None: it follows t over t_range (burden.py keeps solid and liquid apart: 0 and 1)."""
        lo, hi = self.t_range
        if molten is None:
            g, dg = np.clip((t - lo) / (hi - lo), 0.0, 1.0), np.where((t > lo) & (t < hi), 1.0 / (hi - lo), 0.0)
        else:
            g, dg = molten, 0.0
        ores = fs if isinstance(fs, list) else [(1.0, fs)]
        m = {k: sum(s * self.iron(f)[k] for s, f in ores) for k in ("Fe2O3", "Fe3O4", "FeO", "Fe")}
        E, K, fusion = 0.0, 0.0, 0.0

        def solid(name, mass):
            h, c = h_solid(name, t)
            return mass * h, mass * c
        for name, mass in (("Fe2O3", m["Fe2O3"]), ("Fe3O4", m["Fe3O4"]), ("CaCO3", self.lime * (1 - fl) * M["CaCO3"]), ("C", carbon)):
            e, k = solid(name, mass)
            E, K = E + e, K + k
        slag = {k: self.gangue * s for k, s in self.shares.items()}
        slag["CaO"] = slag["CaO"] + self.lime * fl * M["CaO"]
        gs = [solid(k, q) for k, q in slag.items()]
        groups = [(solid("Fe", m["Fe"]), solid("Fe_l", m["Fe"])), (solid("FeO", m["FeO"]), solid("FeO_l", m["FeO"])),
                  ((sum(q[0] for q in gs), sum(q[1] for q in gs)), solid("slag_l", sum(slag.values())))]
        for (es, ks), (el, kl) in groups:
            E = E + es + g * (el - es)
            K = K + (1 - g) * ks + g * kl + dg * (el - es)
            fusion = fusion + g * (el - es)
        return fusion if parts else (E, K)
