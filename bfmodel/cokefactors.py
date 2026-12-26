"""What moves the coke rate: one factor changed at a time, coke and blast solved again by the 2D model (cokerate.py).

Each row is a full solution of carbon and heat balance, compared with the base case. The ore, and so the iron, stays; the coke rate is per t of hot metal.

  Fe of the ore     + 1 point, taken from SiO2 and Al2O3 in their ratio; limestone follows, slag CaO/SiO2 stays
  Slag              + 100 kg/t with the CaO, SiO2, Al2O3 and MgO shares of the slag of the base case, brought in by the ore
  Limestone         + 50 kg/t raw limestone instead of the same CaO in the ore, so the slag stays
  Coke ash          + 1 point instead of carbon; limestone follows, slag CaO/SiO2 stays
  Si of the metal   + 0.1 point, as if the furnace made it with everything else the same

Assumptions and comparison with rules of thumb: README list 3q; literature values in data/coke_factors.yaml.
"""
from __future__ import annotations

import copy

from .cokerate import CokeRate, solve_coke_rate
from .composition import composition, limestone_for_basicity, reference
from .config import DATA_DIR, load_case, load_yaml
from .massbalance import frac
from .operating import CORRECTED_2D, CORRECTED_KINETICS, ORES, corrected_overrides, ore_profile

FACTORS = {  # key: (label, change)
    "T_blast": ("Hot blast temperature", "+100 °C"), "humidity": ("Blast moisture", "+10 g/Nm³"), "O2": ("Added oxygen", "+1 point"),
    "p0": ("Top pressure", "+0.1 kg/cm²"), "Fe": ("Fe of the ore", "+1 point"), "slag": ("Slag", "+100 kg/t"), "limestone": ("Raw limestone", "+50 kg/t"),
    "ash": ("Ash of the coke", "+1 point"), "Si": ("Si of the hot metal", "+0.1 point"), "loss": ("Heat losses", "+10 GJ/h"), "pci": ("Coal (PCI)", "+20 kg/t")}
SLAG = ("CaO", "SiO2", "Al2O3", "MgO")


def literature() -> dict:
    """data/coke_factors.yaml: {factor: {low, high [% of the coke rate per change of FACTORS], source}}."""
    return load_yaml(DATA_DIR / "coke_factors.yaml")


def _analyses(case: dict, inputs: dict) -> dict:
    """The ore analyses in use: one per ore, or the common one."""
    own = (inputs.get("materials") or {}).get("compositions", {})
    common = case["mass_balance"]["compositions"]["ore"]
    names = [k for k in ORES if k in own]
    return {k: dict(own.get(k, common)) for k in (ORES if names else ("ore",))}


def _with(inputs: dict, compositions: dict) -> dict:
    out = copy.deepcopy(inputs)
    out.setdefault("materials", {})
    out["materials"] = {**(out["materials"] or {}), "compositions": {**(out["materials"] or {}).get("compositions", {}), **compositions}}
    return out


def _add_to_ore(case: dict, inputs: dict, oxides: dict) -> dict:
    """The same ore with ``oxides`` [t/h, may be negative] mixed in: more or less mass, the same iron. With separate ores, what is added goes to all
    of them alike and what is taken away comes from each in proportion to what it holds (CaO: mostly from the sinter)."""
    old = _analyses(case, inputs)
    tons = {k: inputs[k] for k in ORES} if set(old) == set(ORES) else {"ore": sum(inputs[k] for k in ORES)}
    held = {q: sum(tons[k] * old[k].get(q, 0.0) for k in tons) for q in oxides}
    if any(held[q] + m < 0 for q, m in oxides.items()):
        raise ValueError("the ore does not hold enough of this oxide")
    new, r = {}, {}
    for k, t in tons.items():
        add = {q: m * (t / sum(tons.values()) if m > 0 else t * old[k].get(q, 0.0) / max(held[q], 1e-30)) for q, m in oxides.items()}
        r[k] = 1.0 + sum(add.values()) / t if t > 0 else 1.0
        new[k] = {q: (old[k].get(q, 0.0) + (add.get(q, 0.0) / t if t > 0 else 0.0)) / r[k] for q in {**old[k], **oxides}}
    return {**_with(inputs, new), **{k: inputs[k] * r.get(k, r.get("ore", 1.0)) for k in ORES}}


def changed_inputs(case: dict, key: str, inputs: dict, hot_metal: float, slag: dict) -> dict:
    """Inputs with one factor of FACTORS changed. hot_metal: t/h; slag: analysis of the base case. p0, Si and loss are no inputs."""
    i = copy.deepcopy(inputs)
    if key == "T_blast":
        i["T_blast"] += 100.0
    elif key == "humidity":
        i["humidity"] += 10.0
    elif key == "O2":
        i["O2_enrichment"] += 1.0
    elif key == "pci":
        i["pci"] += 0.020 * hot_metal
    elif key == "Fe":
        d, new = 0.01 / frac("Fe2O3", "Fe"), _analyses(case, i)
        for a in new.values():
            acid = a["SiO2"] + a.get("Al2O3", 0.0)
            if acid <= d:
                raise ValueError("the ore has too little SiO2 and Al2O3 for 1 point more Fe")
            a.update(TFe=a["TFe"] + 0.01, **{k: a.get(k, 0.0) * (1.0 - d / acid) for k in ("SiO2", "Al2O3")})
        i = _with(i, new)
    elif key == "slag":
        tot = sum(slag[k] for k in SLAG)
        i = _add_to_ore(case, i, {k: 0.100 * hot_metal * slag[k] / tot for k in SLAG})
    elif key == "limestone":
        more = 0.050 * hot_metal
        stone = {**case["mass_balance"]["compositions"], **(i.get("materials") or {}).get("compositions", {})}["limestone"]
        i = _add_to_ore(case, i, {k: -more * stone.get(k, 0.0) for k in ("CaO", "SiO2")})
        i["limestone"] += more
    elif key == "ash":
        c = {**case["mass_balance"]["compositions"], **(i.get("materials") or {}).get("compositions", {})}["coke"]
        al = case["hearth"]["coke_ash_Al2O3"]                                       # Al2O3 follows SiO2 in composition()
        i = _with(i, {"coke": {**c, "C": c["C"] - 0.01, "SiO2": c["SiO2"] + 0.01 / (1.0 + al)}})
    return i


def solve_factor(furnace: str, key: str, base: CokeRate, case_hm: dict | None = None, kw: dict | None = None, build=None, prepare=None) -> dict:
    """Coke rate with one factor changed. base: solution to compare with (solve_coke_rate).

    case_hm, kw   case and keywords of ``composition`` for metal and slag; default: the furnace file
    build         as for solve_coke_rate; prepare: limestone rule of the base case, if any"""
    case, _ = load_case(furnace)
    case_hm, kw = case_hm or case, dict(kw or {})
    ref = kw.pop("ref", None) or reference(case_hm)
    build = build or (lambda i: (corrected_overrides(case, i), CORRECTED_KINETICS, {**ore_profile(), **CORRECTED_2D}))
    B2, asked = base.comp.basicity["B2"], base.inputs
    inputs = changed_inputs(case, key, asked, base.hot_metal / 1e3, base.comp.slag)
    if key == "Si":
        hm = ref["hm"]
        # the relation multiplies the start value, so scale it to give 0.1 point more at the inputs of the base case
        f = 1.0 + 0.001 / base.comp.hot_metal["Si"]
        ref = {**ref, "hm": {**hm, "Si": hm["Si"] * f, "Fe": hm["Fe"] - hm["Si"] * (f - 1.0)}}
    follow = key in ("Fe", "ash")
    lime = (lambda i: {**i, "limestone": limestone_for_basicity(case_hm, i, B2, ref=ref, **kw)}) if follow else (None if key in ("slag", "limestone") else prepare)

    def own_build(i):
        over, kin, sets = build(i)
        if key == "p0":
            p = (over.get("top") or {}).get("p0_gauge", case["top"]["p0_gauge"])
            over = {**over, "top": {**(over.get("top") or {}), "p0_gauge": p + 0.1}}
        return over, kin, sets
    q = solve_coke_rate(furnace, inputs, loss=base.loss + (10.0 if key == "loss" else 0.0), build=own_build, metal=lambda i: composition(case_hm, i, ref=ref, **kw),
                        prepare=lime, init=base.field)
    slag = lambda c: 1e3 * next(s.mass for s in c.balance.streams if s.name == "Slag") / next(s.mass for s in c.balance.streams if s.name == "Hot metal")     # noqa: E731
    return dict(factor=key, coke=q.coke_rate, change=q.coke_rate - base.coke_rate, percent=100.0 * (q.coke_rate / base.coke_rate - 1.0),
                blast=100.0 * (q.blast_rate / base.blast_rate - 1.0), slag=slag(q.comp), limestone=1e6 * q.inputs["limestone"] / q.hot_metal,
                B2=q.comp.basicity["B2"], Si=100 * q.comp.hot_metal["Si"], top_gas=q.field.meta["top_gas"]["T"] - 273.15, converged=q.converged, runs=len(q.history))
