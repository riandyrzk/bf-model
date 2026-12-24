"""Hot metal (C, Si, Mn, P, S) and slag composition from the inputs.

The element balances of massbalance.py need the hot metal analysis. Here it follows from the inputs instead
of being fixed. For each element a published relation gives the *change* from the furnace file's own
operating point, so the file's inputs return exactly the analysis of its table:

  Si  SiO gas from the silica of the coke and coal ash at the tuyeres (Taguchi et al., Tetsu-to-Hagane 68 (1982) 2311):
      Si ~ ash silica per t hot metal x k8 at the flame temperature, k8 of Yagi & Muchi (1970), Eq. (4)
  C   carbon saturation: Gao et al., Processes 14 (2026) 1754, Eq. (6)
  S   slag/metal partition: Andersson et al., ISIJ Int. 39 (1999) 1140, Eq. (13), with the sulphide capacity of
      Zhang, Chou & Pal, ISIJ Int. 53 (2013) 761, Eq. (10), and the oxygen of the metal set by its carbon
  Mn  constant share of the charged Mn;  P  all of it

The slag is what remains of the oxides. The hot metal temperature is the measured one plus the change of the
mean gas temperature at the tuyeres (raceway.py), or a value given by the user.
Assumptions: README list 3g.
"""
from __future__ import annotations

import csv
import math
from dataclasses import dataclass

from .config import DATA_DIR, deep_merge, load_yaml
from .kinetics import k8_silica
from .massbalance import FORMULA, M, MassBalance, basicity, compute, mw
from .operating import ORES, balance_case, default_inputs, model_overrides
from .raceway import reference_eta
from .raceway import summary as raceway_summary

BASICITY_OPT = {"CaO": 1.00, "MgO": 0.78, "Al2O3": 0.61, "SiO2": 0.48, "MnO": 1.43, "TiO2": 0.61}   # Zhang et al. (2013), Table 2
E_S = {"C": 0.113, "Si": 0.063, "Mn": -0.026}   # interaction coefficients on S: Slovic et al., Mater. Tehnol. 46 (2012) 683
E_C = {"C": 0.14, "Si": 0.08, "Mn": -0.012, "P": 0.051, "S": 0.046}   # on C: Xie et al., Metals 12 (2022) 1608, Table 5
LOG_EFFICIENCY = -0.138     # log10(measured L_S / equilibrium), mean of five furnaces: partition_test()
T_MIN = 1573.0              # K, lowest hot metal temperature accepted (the coldest furnace of the tests has 1650 K)
SOLUTES = ("C", "Si", "Mn", "P", "S")


@dataclass
class Composition:
    T: float                # hot metal temperature [K]
    hot_metal: dict         # mass fractions
    slag: dict              # mass fractions of the whole slag; the rest is not analysed
    LS: float               # (%S) in slag / [%S] in hot metal
    f_Si: float             # share of the charged silica reduced to Si
    T_flame: float          # flame temperature used for Si [K]
    balance: MassBalance    # closed balance with this analysis

    @property
    def basicity(self) -> dict:
        return basicity(self.slag)

    @property
    def slag_analysed(self) -> dict:
        """Slag scaled to the analysed oxides and S = 100 %, comparable with a plant analysis."""
        tot = sum(self.slag.values())
        return {k: v / tot for k, v in self.slag.items()}


# --------------------------------------------------------------------- published relations
def carbon_saturation(T: float, hm: dict) -> float:
    """C at saturation [mass fraction]; T in K, hm in mass fractions."""
    p = {e: 100 * hm.get(e, 0.0) for e in SOLUTES}
    return (1.34 + 2.54e-3 * (T - 273.0) - 0.30 * p["Si"] + 0.04 * p["Mn"] - 0.35 * p["P"] - 0.54 * p["S"]) / 100


def optical_basicity(slag: dict) -> float:
    n = {k: slag.get(k, 0.0) / mw(k) * FORMULA[k]["O"] for k in BASICITY_OPT}
    return sum(n[k] * BASICITY_OPT[k] for k in n) / sum(n.values())


def log_sulphide_capacity(slag: dict, T: float) -> float:
    lam = optical_basicity(slag)
    return -6.08 + 4.49 / lam + (15893.0 - 15864.0 / lam) / T


def log_oxygen(hm: dict, T: float) -> float:
    """log a_O of the metal [1 mass %] in equilibrium with its carbon and CO of 1 atm.

    C(gr) + 1/2 O2 = CO, -114391 - 85.77 T J/mol: Kim et al., ISIJ Int. 58 (2018) 408, Eq. (7); C(gr) = [C],
    22590 - 42.26 T: Xie et al. (2022), Eq. (3); 1/2 O2 = [O], log K = 6126/T + 0.151: Condo, thesis KTH (2018), Eq. (27)."""
    C = 100 * hm["C"]
    return -2.122 - 1029.0 / T - math.log10(C) - sum(e * 100 * hm.get(k, 0.0) for k, e in E_C.items())


def log_partition(slag: dict, hm: dict, T: float) -> float:
    """log L_S at equilibrium: Andersson et al. (1999), Eq. (13)."""
    return (log_sulphide_capacity(slag, T) - 935.0 / T + 1.375 + sum(e * 100 * hm.get(k, 0.0) for k, e in E_S.items())
            - log_oxygen(hm, T))


# --------------------------------------------------------------------- balance
def _charge(case: dict, inputs: dict, coke_S: float, ore_P: float, coal_S: float | None) -> dict:
    """Balance case with the coke and coal ash completed and S, P in the charge."""
    c = balance_case(case, inputs)
    comp, h = c["mass_balance"]["compositions"], case["hearth"]
    comp["coke"] = {**comp["coke"], "Al2O3": h["coke_ash_Al2O3"] * comp["coke"]["SiO2"], "S": coke_S}
    for k in ("ore", *(k for k in ORES if k in comp)):
        comp[k] = {**comp[k], "P": ore_P}
    ash = case["raceway"]["coal"]["ash"]
    comp["pci"] = {**comp["pci"], **{k: ash * v for k, v in h["coal_ash"].items()}, "S": coke_S if coal_S is None else coal_S}
    return c


def _ash_silica(c: dict, hot_metal: float) -> float:
    """SiO2 brought by coke and coal [kg per kg hot metal]."""
    mb = c["mass_balance"]
    return sum(mb["inputs"].get(k, 0.0) * mb["compositions"][k].get("SiO2", 0.0) for k in ("coke", "pci")) / hot_metal


def _flame(case: dict, inputs: dict) -> float:
    return raceway_summary(deep_merge(case, model_overrides(case, inputs)))["T_flame"]


def _available(b: MassBalance, e: str) -> float:
    """Element charged minus dust [kg/hr]."""
    return sum(s.elements.get(e, 0.0) * (1 if s.kind == "in" else -1) for s in b.streams if s.kind == "in" or s.name == "Dust")


def _mass(b: MassBalance, name: str) -> float:
    return next(s.mass for s in b.streams if s.name == name)


def _metal(b: MassBalance, hm: dict) -> float:
    """Rate the mass fractions of ``hm`` refer to [kg/hr] (the printed analysis adds up to slightly more than 1)."""
    return _mass(b, "Hot metal") / sum(hm.values())


def charge_impurities(case: dict) -> dict:
    """S of the coke and P of the ore [mass fractions] that give the S and P of the measured hot metal and slag.

    The paper analyses neither in the charge. All S is assigned to the coke, all P to the ore."""
    mb = case["mass_balance"]
    b = compute(balance_case(case, default_inputs(case)), predicted=True)
    comp = mb["compositions"]
    hm, slag = _metal(b, comp["hot_metal"]), _mass(b, "Slag")
    return dict(coke_S=(hm * comp["hot_metal"]["S"] + slag * comp["slag"]["S"]) / mb["inputs"]["coke"],
                ore_P=hm * comp["hot_metal"]["P"] / mb["inputs"]["ore"])


def reference(case: dict) -> dict:
    """The file's own operating point: what the relations are anchored to."""
    imp, h0 = charge_impurities(case), case["mass_balance"]["compositions"]["hot_metal"]
    c = _charge(case, default_inputs(case), imp["coke_S"], imp["ore_P"], None)
    b = compute(c, predicted=True)
    hm, T = _metal(b, h0), case["hearth"]["T_hot_metal"]
    return dict(imp, T=T, hm=h0, ash=_ash_silica(c, hm), T_flame=_flame(case, default_inputs(case)),
                r_Mn=h0["Mn"] * hm / _available(b, "Mn"),
                log_LS=math.log10(b.slag_comp["S"] / h0["S"]), log_eq=log_partition(b.slag_comp, h0, T),
                C_sat=carbon_saturation(T, h0))


def hot_metal_temperature(case: dict, inputs: dict) -> float:
    """Tapping temperature of the file + change of the mean gas temperature at the tuyeres [K]."""
    T0 = case["operation"]["T_tuyere_gas"]
    return case["hearth"]["T_hot_metal"] + model_overrides(case, inputs).get("operation", {}).get("T_tuyere_gas", T0) - T0


def composition(case: dict, inputs: dict, T_hot_metal: float | None = None, coke_S: float | None = None,
                coal_S: float | None = None, ore_P: float | None = None, ref: dict | None = None) -> Composition:
    """Hot metal and slag for the inputs (t/h, see operating.py). Optional: measured temperature [K], analyses.

    ref: operating point to anchor to (default: the case itself)."""
    ref = ref or reference(case)
    kin = load_yaml(DATA_DIR / "kinetics.yaml")
    T_calc = hot_metal_temperature(case, inputs)
    T = T_calc if T_hot_metal is None else T_hot_metal
    own = charge_impurities(case)
    coal_S = case["hearth"]["coal_S"] if coal_S is None else coal_S
    c = _charge(case, inputs, own["coke_S"] if coke_S is None else coke_S, own["ore_P"] if ore_P is None else ore_P, coal_S)
    if T < T_MIN:
        raise ValueError(f"hot metal below {T_MIN - 273:.0f} °C: too cold for the ore to melt")
    # a measured temperature stands for a hotter or colder burning zone: Eq. (92) solved for the flame temperature
    T_flame = _flame(case, inputs) + (T - T_calc) / (1.0 - reference_eta(case))
    k_ratio = k8_silica(T_flame, kin) / k8_silica(ref["T_flame"], kin)
    offset = sum(ref["hm"].values()) - 1.0                      # the printed analysis does not add up to exactly 1

    hm = dict(ref["hm"])
    for _ in range(100):
        c["mass_balance"]["compositions"]["hot_metal"] = hm
        b = compute(c, predicted=True)
        m, slag_rate = _metal(b, hm), _mass(b, "Slag")
        Si = ref["hm"]["Si"] * k_ratio * _ash_silica(c, m) / ref["ash"]
        f_Si = Si * m / _available(b, "Si")
        if f_Si > 0.5:
            raise ValueError("these inputs give more silicon than the relation can describe: the flame is too hot")
        LS = 10 ** (ref["log_LS"] + log_partition(b.slag_comp, hm, T) - ref["log_eq"])
        new = dict(Si=Si, Mn=ref["r_Mn"] * _available(b, "Mn") / m,
                   P=_available(b, "P") / m, S=_available(b, "S") / (m + LS * slag_rate))
        new["C"] = ref["hm"]["C"] + carbon_saturation(T, new) - ref["C_sat"]
        new = {"Fe": 1.0 + offset - sum(new.values()), **{e: new[e] for e in SOLUTES}}
        done = max(abs(new[e] - hm[e]) for e in new) < 1e-9
        hm = new
        if done:
            break
    else:
        raise ValueError("no consistent hot metal analysis for these inputs")
    return Composition(T=T, hot_metal=hm, slag=b.slag_comp, LS=LS, f_Si=f_Si, T_flame=T_flame, balance=b)


def limestone_for_basicity(case: dict, inputs: dict, target: float, **kw) -> float:
    """Limestone [t/h] that gives the slag the CaO/SiO2 ``target``; 0 if the charge is already more basic. ``kw``: as for ``composition``."""
    from scipy.optimize import brentq
    g = lambda q: composition(case, {**inputs, "limestone": q}, **kw).basicity["B2"] - target       # noqa: E731
    hi = 0.25 * sum(inputs[k] for k in ORES)
    if g(0.0) >= 0:
        return 0.0
    if g(hi) < 0:
        raise ValueError(f"slag CaO/SiO2 = {target:.2f} needs more than {hi:.0f} t/h of limestone")
    return brentq(g, 0.0, hi, xtol=0.01)


def modern_data() -> dict:
    return load_yaml(DATA_DIR / "modern_assumed.yaml")


def assumed_point(case: dict) -> tuple[dict, dict, dict]:
    """Typical data of a modern furnace in place of the 1967 measurements: (case, reference, S and P of the charge).

    Use as ``composition(case2, inputs, ref=ref, **charge)``. The hot metal is then not that of the journal, also with
    the file's own inputs, because the relations start from the modern point."""
    d = modern_data()
    c = deep_merge(case, {"hearth": d["hearth"]})
    hm = {"Fe": 1.0 - sum(d["hot_metal"].values()), **d["hot_metal"]}
    T, own = c["hearth"]["T_hot_metal"], reference(case)
    # the file's inputs are taken as the modern operating point: Si follows changes of ash and flame from there. S needs no start value
    ref = dict(T=T, hm=hm, ash=own["ash"], T_flame=own["T_flame"], r_Mn=d["Mn_to_metal"], log_LS=LOG_EFFICIENCY, log_eq=0.0,
               C_sat=carbon_saturation(T, hm))
    return c, ref, dict(d["charge"])


# --------------------------------------------------------------------- tests against published furnaces
def furnaces() -> dict:
    """{name: dict(T [K], hm, slag [mass fractions], slag_rate [t/t] or None)} of validation/hot_metal_furnaces.csv."""
    out = {}
    with open(DATA_DIR.parent / "validation" / "hot_metal_furnaces.csv", encoding="utf-8") as fh:
        for q in csv.DictReader(x for x in fh if not x.startswith("#")):
            out[q["furnace"]] = dict(T=float(q["T"]) + 273.15, hm={e: float(q[e]) / 100 for e in SOLUTES},
                                     slag={**{k: float(q[k]) / 100 for k in ("CaO", "MgO", "SiO2", "Al2O3")}, "S": float(q["S_slag"]) / 100},
                                     slag_rate=float(q["slag_rate"]) if q["slag_rate"] else None)
    return out


def partition_test() -> list[dict]:
    """L_S and S of each furnace from its temperature, slag and total sulphur; the efficiency comes from the other furnaces."""
    f = furnaces()
    d = {n: math.log10(q["slag"]["S"] / q["hm"]["S"]) - log_partition(q["slag"], q["hm"], q["T"]) for n, q in f.items()}
    rows = []
    for n, q in f.items():
        eta = sum(v for k, v in d.items() if k != n) / (len(d) - 1)
        LS, w, S = 10 ** (eta + log_partition(q["slag"], q["hm"], q["T"])), q["slag_rate"], q["hm"]["S"]
        rows.append(dict(furnace=n, log_ratio=d[n], LS=LS, LS_measured=q["slag"]["S"] / S, S_measured=100 * S,
                         S=100 * (S + w * q["slag"]["S"]) / (1 + LS * w) if w else None))
    return rows


def cross_check(source: str = "A", target: str = "D") -> dict:
    """Analysis of one furnace predicted from the other one's reference, next to its own measured analysis.

    Of the target only its inputs, its temperature and the S and P it brings in are used."""
    from .config import load_case
    a, d = load_case(source)[0], load_case(target)[0]
    r = composition(d, default_inputs(d), ref=reference(a))
    return dict(predicted=r, measured=d["mass_balance"]["compositions"])
