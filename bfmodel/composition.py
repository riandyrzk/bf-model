"""Hot metal (C, Si, Mn, P, S) and slag composition from the inputs.

The element balances of massbalance.py need the hot metal analysis. Here it follows from the inputs instead
of being fixed. For each element a published relation gives the *change* from the furnace file's own
operating point, so the file's inputs return exactly the analysis of its table:

  Si  silica in the slag reduced by coke, first order: Yagi & Muchi (1970), Eqs. (3)-(4)
  C   carbon saturation: Gao et al., Processes 14 (2026) 1754, Eq. (6)
  S   slag/metal partition: Andersson et al., ISIJ Int. 39 (1999) 1140, Eq. (13), with the sulphide capacity of
      Zhang, Chou & Pal, ISIJ Int. 53 (2013) 761, Eq. (10)
  Mn  constant share of the charged Mn;  P  all of it

The slag is what remains of the oxides. The hot metal temperature is the measured one plus the change of the
mean gas temperature at the tuyeres (raceway.py), or a value given by the user.
Assumptions: README list 3g.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from .config import DATA_DIR, deep_merge, load_yaml
from .kinetics import k8_silica
from .massbalance import FORMULA, M, MassBalance, basicity, compute, mw
from .operating import ORES, balance_case, coal_of, default_inputs, model_overrides

BASICITY_OPT = {"CaO": 1.00, "MgO": 0.78, "Al2O3": 0.61, "SiO2": 0.48, "MnO": 1.43, "TiO2": 0.61}   # Zhang et al. (2013), Table 2
E_S = {"C": 0.113, "Si": 0.063, "Mn": -0.026}   # interaction coefficients on S: Slovic et al., Mater. Tehnol. 46 (2012) 683
SOLUTES = ("C", "Si", "Mn", "P", "S")


@dataclass
class Composition:
    T: float                # hot metal temperature [K]
    hot_metal: dict         # mass fractions
    slag: dict              # mass fractions of the whole slag; the rest is not analysed
    LS: float               # (%S) in slag / [%S] in hot metal
    f_Si: float             # share of the charged silica reduced to Si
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


def log_partition(slag: dict, hm: dict, T: float) -> float:
    """log L_S without the oxygen term. The metal is saturated with carbon, which fixes its oxygen; that term
    changes by less than 0.01 per 100 K and cancels against the reference."""
    return log_sulphide_capacity(slag, T) - 935.0 / T + 1.375 + sum(e * 100 * hm.get(k, 0.0) for k, e in E_S.items())


def silica_integral(t_tuyere: float, t_melt: float, kin: dict, n: int = 60) -> float:
    """Mean of k8 between the melting level and the tuyeres, melt temperature linear with depth (as in the paper)."""
    k = [k8_silica(t_melt + (t_tuyere - t_melt) * i / n, kin) for i in range(n + 1)]
    return (sum(k) - 0.5 * (k[0] + k[-1])) / n


# --------------------------------------------------------------------- balance
def _charge(case: dict, inputs: dict, coke_S: float, ore_P: float, coal_S: float | None) -> dict:
    """Balance case with the coke and coal ash completed and S, P in the charge."""
    c = balance_case(case, inputs)
    comp, h = c["mass_balance"]["compositions"], case["hearth"]
    coal_ash = inputs.get("materials", {}).get("coal_ash") or h["coal_ash"]
    comp["coke"] = {**comp["coke"], "Al2O3": h["coke_ash_Al2O3"] * comp["coke"]["SiO2"], "S": coke_S}
    for k in ("ore", *(k for k in ORES if k in comp)):
        comp[k] = {**comp[k], "P": ore_P}
    ash = coal_of(case, inputs)["ash"]
    comp["pci"] = {**comp["pci"], **{k: ash * v for k, v in coal_ash.items()}, "S": coke_S if coal_S is None else coal_S}
    return c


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
    b = compute(_charge(case, default_inputs(case), imp["coke_S"], imp["ore_P"], None), predicted=True)
    hm, T = _metal(b, h0), case["hearth"]["T_hot_metal"]
    share = {e: h0[e] * hm / _available(b, e) for e in ("Si", "Mn")}
    return dict(imp, T=T, hm=h0, slag_rate=_mass(b, "Slag"), f_Si=share["Si"], r_Mn=share["Mn"],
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
    T = hot_metal_temperature(case, inputs) if T_hot_metal is None else T_hot_metal
    own = charge_impurities(case)
    coal_S = case["hearth"]["coal_S"] if coal_S is None else coal_S
    c = _charge(case, inputs, own["coke_S"] if coke_S is None else coke_S, own["ore_P"] if ore_P is None else ore_P, coal_S)
    t_melt, dT = case["options"]["t_melt"], case["hearth"]["dT_tuyere"]
    if T + dT <= t_melt:
        raise ValueError(f"hot metal below {t_melt - dT - 273.15:.0f} °C: too cold for the ore to melt")
    k_ratio = silica_integral(T + dT, t_melt, kin) / silica_integral(ref["T"] + dT, t_melt, kin)
    order0 = -math.log(1.0 - ref["f_Si"])                       # k8 (A/V) x residence time at the reference
    offset = sum(ref["hm"].values()) - 1.0                      # the printed analysis does not add up to exactly 1

    hm, slag_rate = dict(ref["hm"]), ref["slag_rate"]
    for _ in range(100):
        c["mass_balance"]["compositions"]["hot_metal"] = hm
        b = compute(c, predicted=True)
        m, slag_rate = _metal(b, hm), _mass(b, "Slag")
        f_Si = 1.0 - math.exp(-order0 * k_ratio * ref["slag_rate"] / slag_rate)
        LS = 10 ** (ref["log_LS"] + log_partition(b.slag_comp, hm, T) - ref["log_eq"])
        new = dict(Si=f_Si * _available(b, "Si") / m, Mn=ref["r_Mn"] * _available(b, "Mn") / m,
                   P=_available(b, "P") / m, S=_available(b, "S") / (m + LS * slag_rate))
        new["C"] = ref["hm"]["C"] + carbon_saturation(T, new) - ref["C_sat"]
        new = {"Fe": 1.0 + offset - sum(new.values()), **{e: new[e] for e in SOLUTES}}
        done = max(abs(new[e] - hm[e]) for e in new) < 1e-9
        hm = new
        if done:
            break
    else:
        raise ValueError("no consistent hot metal analysis for these inputs")
    return Composition(T=T, hot_metal=hm, slag=b.slag_comp, LS=LS, f_Si=f_Si, balance=b)


def modern_data() -> dict:
    return load_yaml(DATA_DIR / "modern_assumed.yaml")


def assumed_point(case: dict) -> tuple[dict, dict, dict]:
    """Typical data of a modern furnace in place of the 1967 measurements: (case, reference, S and P of the charge).

    Use as ``composition(case2, inputs, ref=ref, **charge)``. The hot metal is then not that of the journal, also with
    the file's own inputs, because the relations start from the modern point."""
    d = modern_data()
    c = deep_merge(case, {"hearth": d["hearth"]})
    hm = {"Fe": 1.0 - sum(d["hot_metal"].values()), **d["hot_metal"]}
    T, q = c["hearth"]["T_hot_metal"], d["silica"]
    si = hm["Si"] * mw("SiO2") / M["Si"]                                 # as SiO2, per kg hot metal
    b = compute(balance_case(case, default_inputs(case)), predicted=True)
    ref = dict(T=T, hm=hm, slag_rate=q["slag_rate"] * _mass(b, "Hot metal"), f_Si=si / (si + q["slag_rate"] * q["slag_SiO2"]),
               r_Mn=d["Mn_to_metal"], log_LS=math.log10(d["slag"]["S"] / hm["S"]), log_eq=log_partition(d["slag"], hm, T),
               C_sat=carbon_saturation(T, hm))
    return c, ref, dict(d["charge"])


def modern_check(source: str = "A") -> dict:
    """C and S of the modern furnace from its temperature, slag and sulphur, starting from the 1967 furnace [mass %].

    Si is not tested: no source gives Si together with the hot metal temperature."""
    from .config import load_case
    d, a = modern_data(), reference(load_case(source)[0])
    hm, slag, T, w = d["hot_metal"], d["slag"], d["hearth"]["T_hot_metal"], d["slag_rate"]
    LS = 10 ** (a["log_LS"] + log_partition(slag, hm, T) - a["log_eq"])
    load = hm["S"] + w * slag["S"]
    return dict(C=(100 * (a["hm"]["C"] + carbon_saturation(T, hm) - a["C_sat"]), 100 * hm["C"]),
                S=(100 * load / (1 + LS * w), 100 * hm["S"]), LS=(LS, slag["S"] / hm["S"]))


def cross_check(source: str = "A", target: str = "D") -> dict:
    """Analysis of one furnace predicted from the other one's reference, next to its own measured analysis.

    The only test of the relations with the data at hand: nothing of the target's hot metal or slag is used except
    the S and P it brings in and its temperature."""
    from .config import load_case
    a, d = load_case(source)[0], load_case(target)[0]
    r = composition(d, default_inputs(d), ref=reference(a))
    return dict(predicted=r, measured=d["mass_balance"]["compositions"])
