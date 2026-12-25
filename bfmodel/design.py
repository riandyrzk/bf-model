"""Design of a furnace from the hot metal it should make (page Design): burden, flux, blast, gas, slag and coke rate per t of hot metal.

The page Model goes from the charge to the hot metal; this goes the other way. Only element and heat balances, no 2D model, so it takes a moment.
Given: analysis of the hot metal, the materials and their analyses, slag CaO/SiO2, blast, coal and oil, and from experience the direct reduction
r_d, the hydrogen use, the temperatures of top gas and hot metal and the heat losses.

  ore        iron of the hot metal, the slag (FeO) and the dust, less the scrap (given, counted as pure iron)
  limestone  slag CaO/SiO2
  blast      carbon that burns at the tuyeres = coke + coal + oil - hot metal - dust - direct reduction of FeO, Si, Mn and P
  gas, slag  what remains of the elements (massbalance.py). Each element is split between hot metal and slag by given shares (to_metal); the S of
             the hot metal is given, and a share of the S goes to the gas. The part of the charge without an analysis is not counted as slag
  coke       the coke rate at which the heat balance (production.py) leaves exactly the given heat losses. With a coke rate typed in, the heat
             losses that remain are the check of coke rate and r_d

r_d: share of the iron (without the scrap) whose last oxygen goes to carbon, hearth included (as directreduction.py).
Assumptions: README list 3r.
"""
from __future__ import annotations

import copy
import math
from dataclasses import dataclass

from . import raceway as rw
from .composition import _charge, modern_data, reference
from .config import DATA_DIR, load_case, load_yaml
from .heatbalance import SIDE, SIDE_CO
from .kinetics import K1
from .massbalance import M, MassBalance, basicity, compute, frac
from .operating import ORES
from .ores import ore_data
from .production import heat_use

T_RESERVE = 1223.0          # K, thermal reserve zone, 950 C (Rist's limit)  # ASSUMED

TRACE = ("Mn", "P", "V", "Ti", "Nb")     # split between hot metal and slag by the given shares, as Fe


def start_values() -> tuple[dict, dict]:
    """(case, spec) with the start values of the page: data/design.yaml, ores of data/ores.yaml, coke, limestone, coal and dust of furnace A."""
    case, _ = load_case("A")
    spec, q, charge = load_yaml(DATA_DIR / "design.yaml"), case["mass_balance"]["compositions"], modern_data()["charge"]
    spec["analyses"] = {**{k: dict(ore_data()[k]["composition"]) for k in ORES}, "coke": dict(q["coke"]), "limestone": dict(q["limestone"])}
    for k in ORES:
        spec["analyses"][k].update(P=charge["ore_P"], S=0.0, V2O5=0.0, Nb2O5=0.0)
    spec["analyses"]["coke"]["S"], spec["coal_S"] = charge["coke_S"], charge["coal_S"]
    return case, spec


def journal_values(name: str) -> tuple[dict, dict, dict]:
    """(case, spec, measured) for furnace A or D of Muchi (1967), to test the design against. r_d and hydrogen use are not measured: start values.
    The journal analyses no FeO and TiO2 in the slag and no Ti in the metal: all Fe to the metal, all Ti to the slag.
    Manganese ore and silica are mixed into the ore, because a design has none of them."""
    case, _ = load_case(name)
    mb, r = case["mass_balance"], reference(case)
    i, o, q = mb["inputs"], mb["outputs"], mb["compositions"]
    t = 1e3 / o["hot_metal_observed"]                                   # t/h -> kg/t
    w = {"ore": i["ore"], "mn_ore": i.get("mn_ore", 0.0), "silica": i.get("silica", 0.0)}
    comp, total = {"ore": q["ore"], "mn_ore": q.get("mn_ore", {}), "silica": {"SiO2": 1.0}}, sum(w.values())
    ore = {e: sum(w[m] * comp[m].get(e, 0.0) for m in w) / total for e in set().union(*comp.values())}
    ore["P"] = r["ore_P"]
    g = case["geometry"]
    spec = load_yaml(DATA_DIR / "design.yaml")
    spec.update(analyses={**{k: ore for k in ORES}, "coke": {**q["coke"], "S": r["coke_S"]}, "limestone": dict(q["limestone"])},
                coal_S=r["coke_S"], scrap=i.get("scrap", 0.0) * t, to_metal={**spec["to_metal"], "Fe": 1.0, "Mn": r["r_Mn"], "Ti": 0.0}, hot_metal={k: q["hot_metal"][k] for k in ("C", "Si", "S")},
                blast=dict(T=case["raceway"]["T_blast"], humidity=case["operation"]["humidity"], O2_enrichment=0.0, pci=0.0, oil=i.get("oil", 0.0) * t))
    spec["process"].update(basicity=q["slag"]["CaO"] / q["slag"]["SiO2"], S_to_gas=0.0, dust=o["dust"] * t, T_top=482.15,
                           T_hot_metal=case["hearth"]["T_hot_metal"], T_charge=case["top"]["t0"],
                           heat_loss=(400.0 * g["Db"] + 1000.0 * g["D1"] + 100.0) * 4.1868 * t)       # Muchi (1967), Eq. (106)
    return case, spec, dict(coke=i["coke"] * t, blast=i["Fb"] * 60.0 * t, limestone=i["limestone"] * t, ore=total * t, slag=o["slag_observed"] * t)


@dataclass
class Design:
    spec: dict
    rates: dict                 # kg per t hot metal: ores, scrap, limestone, coke, pci, oil, water
    blast: float                # Nm3 dry per t
    balance: MassBalance        # for 1000 kg/h of hot metal, so kg/h = kg/t
    hot_metal: dict             # mass fractions
    gas: dict                   # top gas [kmol/h] for heat_use
    heat: dict                  # production.heat_use, in GJ/h = GJ/t
    T_flame: float              # K
    carbon: dict                # kg/t: where the carbon goes
    eta_w: float                # gas use that the indirect reduction of FeO needs in the reserve zone
    eta_eq: float               # largest possible one there
    lime_free: bool             # the burden is more basic than asked without any limestone

    @property
    def slag(self) -> float:
        return _mass(self.balance, "Slag")

    def distribution(self) -> list[dict]:
        """kg/t of each element in the charge, hot metal, slag, top gas and dust."""
        b = self.balance
        return [dict(element=e, charge=sum(s.elements.get(e, 0.0) for s in b.streams if s.kind == "in"),
                     **{k: _el(b, n, e) for k, n in (("metal", "Hot metal"), ("slag", "Slag"), ("gas", "Top gas"), ("dust", "Dust"))})
                for e in ("Fe", "Mn", "V", "Ti", "Nb", "S", "P")]

    @property
    def losses(self) -> float:
        """MJ/t"""
        return 1e3 * self.heat["losses"]


def _mass(b, name):
    return next((s.mass for s in b.streams if s.name == name), 0.0)


def _el(b, name, e):
    return next((s.elements.get(e, 0.0) for s in b.streams if s.name == name), 0.0)


def material_balance(case: dict, spec: dict, coke: float) -> Design:
    """Everything but the coke rate; coke [kg dry coke per t]. spec: as data/design.yaml."""
    case = copy.deepcopy(case)
    mb, t, scrap = case["mass_balance"], spec["process"], float(spec.get("scrap", 0.0))
    if not 0.0 <= scrap <= 500.0:
        raise ValueError("scrap must be 0 to 500 kg/t")
    mb["inputs"].update(mn_ore=0.0, silica=0.0, scrap=scrap, Vb=float(case["operation"]["humidity"]))
    mb["outputs"]["dust"] = float(t["dust"])
    mb["compositions"].update({k: dict(spec["analyses"][k]) for k in (*ORES, "coke", "limestone")})
    share = {k: spec["mix"][k] / sum(spec["mix"][q] for q in ORES) for k in ORES}
    given, blast_in = spec["hot_metal"], spec["blast"]
    o2 = 0.21 + blast_in["O2_enrichment"] / 100.0
    coal, oil_c = case["raceway"]["coal"], case["raceway"]["oil_analysis"]

    mb["outputs"].update(slag_analysed_only=True, S_to_gas=t["S_to_gas"])
    share_hm, feo = spec["to_metal"], 0.0
    if not 0.9 <= share_hm["Fe"] <= 1.0:
        raise ValueError("90 to 100 % of the iron must go to the hot metal")

    x = dict(ore=1600.0, limestone=50.0, blast=1300.0)              # kg/t, kg/t, Nm3/t
    hm = {"Fe": 1.0 - given["C"] - given["Si"] - given["S"] - 0.005, "C": given["C"], "Si": given["Si"], "S": given["S"], **{e: 0.0 for e in TRACE}}
    for _ in range(200):
        i = {k: x["ore"] * share[k] / 1e3 for k in ORES}
        i.update(coke=coke / 1e3, limestone=x["limestone"] / 1e3, pci=blast_in["pci"] / 1e3, oil=blast_in["oil"] / 1e3, Fb=x["blast"] / 60.0,
                 humidity=blast_in["humidity"], T_blast=blast_in["T"], O2_enrichment=blast_in["O2_enrichment"], slag_FeO=feo,
                 moisture=spec.get("moisture") or {})
        c = _charge(case, i, spec["analyses"]["coke"].get("S", 0.0), 0.0, spec["coal_S"])
        for k in ORES:
            if k in c["mass_balance"]["compositions"]:
                c["mass_balance"]["compositions"][k]["P"] = spec["analyses"][k].get("P", 0.0)
        c["mass_balance"]["compositions"]["hot_metal"] = hm
        b = compute(c, predicted=True, eta_H2=t["eta_H2"])
        made = _mass(b, "Hot metal")
        charged = lambda e: sum(s.elements.get(e, 0.0) * (1 if s.kind == "in" else -1) for s in b.streams if s.kind == "in" or s.name == "Dust")      # noqa: E731
        new_hm = {"C": given["C"], "Si": given["Si"], "S": given["S"], **{e: share_hm[e] * charged(e) / made for e in TRACE}}
        new_hm["Fe"] = 1.0 - sum(new_hm.values())
        new_feo = (1.0 - share_hm["Fe"]) * charged("Fe") / frac("FeO", "Fe") / _mass(b, "Slag")
        # limestone: CaO/SiO2 of the slag
        slag = _mass(b, "Slag")
        CaO, SiO2, B, stone = slag * b.slag_comp.get("CaO", 0.0), slag * b.slag_comp.get("SiO2", 0.0), t["basicity"], spec["analyses"]["limestone"]
        lime = max(x["limestone"] + (B * SiO2 - CaO) / (stone["CaO"] - B * stone.get("SiO2", 0.0)), 0.0)
        # carbon that is left for the tuyeres
        reduced = (_el(b, "Hot metal", "Fe") - scrap) / M["Fe"]                 # kmol; the iron of the scrap is metal already
        direct = t["r_d"] * reduced + sum(_el(b, "Hot metal", e) / SIDE[e][0] * SIDE_CO[e] for e in SIDE)     # kmol
        fuel = _el(b, "Coke", "C") + _el(b, "PCI (coal)", "C") + _el(b, "Injected oil", "C")
        burnt = (fuel - _el(b, "Hot metal", "C") - _el(b, "Dust", "C")) / M["C"] - direct
        n_coal_O = blast_in["pci"] * coal["O"] / M["O"]
        blast = (burnt - n_coal_O) * rw.VM / (2.0 * o2 + blast_in["humidity"] / 1e3 / 18.015 * rw.VM)
        if blast <= 0:
            raise ValueError("no carbon is left to burn at the tuyeres: raise the coke rate or lower r_d")
        new = dict(ore=x["ore"] * (1000.0 - scrap) / (made - scrap), limestone=lime, blast=blast)
        done = max(abs(new[k] - x[k]) for k in x) < 1e-6 and max(abs(new_hm[e] - hm[e]) for e in hm) < 1e-10 and abs(new_feo - feo) < 1e-9
        x, feo, hm = new, new_feo, {k: new_hm[k] for k in ("Fe", "C", "Si", "S", *TRACE)}
        if done:
            break
        if not all(math.isfinite(v) and v < 1e5 for v in x.values()):
            raise ValueError("these analyses cannot make this hot metal and slag")
    else:
        raise ValueError("no balance found for these inputs")

    if charged("S") * (1.0 - t["S_to_gas"]) < _el(b, "Hot metal", "S"):
        raise ValueError("less sulphur is charged than the hot metal should hold")
    if b.meta["warnings"]:
        raise ValueError(b.meta["warnings"][0])
    n = {k: b.top_gas[k] * b.meta["F0"] / rw.VM for k in ("CO", "CO2", "H2", "N2")}
    H2 = n["H2"] / (1.0 - t["eta_H2"]) if t["eta_H2"] < 1 else 0.0
    gas = {**n, "H2O": H2 - n["H2"], "T": t["T_top"], "blast": 1.0, "H2_in": H2, "H2_fits": True}
    race = {**case["raceway"], "T_blast": blast_in["T"], "pci": blast_in["pci"], "oil": blast_in["oil"]}
    heat = heat_use({**case, "raceway": race}, b, gas, t["T_hot_metal"], t["T_charge"])
    f = rw.feed(dict(Fb=x["blast"] / 60.0, humidity=blast_in["humidity"], O2_blast=o2), race)

    # reserve zone: all CO and H2 made below it meets FeO, and takes what carbon does not
    stone_C = _el(b, "Limestone", "C") / M["C"]
    eta_w = (1.0 - t["r_d"]) * reduced / (n["CO"] + n["CO2"] - stone_C + H2)
    K = K1(T_RESERVE, 0.9, load_yaml(DATA_DIR / "kinetics.yaml"))
    water = _mass(b, "Moisture of the charge")
    return Design(spec=spec, rates={**{k: x["ore"] * share[k] for k in ORES}, "scrap": scrap, "limestone": x["limestone"], "coke": coke, "pci": blast_in["pci"], "oil": blast_in["oil"], "water": water},
                  blast=x["blast"], balance=b, hot_metal=hm, gas=gas, heat=heat, T_flame=rw.flame_temperature(f, race),
                  carbon={"Burnt at the tuyeres": burnt * M["C"], "Direct reduction of FeO": t["r_d"] * reduced * M["C"],
                          "Si, Mn, P and others": (direct - t["r_d"] * reduced) * M["C"], "Hot metal": _el(b, "Hot metal", "C"), "Dust": _el(b, "Dust", "C")},
                  eta_w=eta_w, eta_eq=K / (1.0 + K), lime_free=x["limestone"] == 0.0 and basicity(b.slag_comp)["B2"] > t["basicity"] + 1e-6)


def design(case: dict, spec: dict, coke: float | None = None) -> Design:
    """coke [kg/t]; None: the coke rate at which the heat losses are spec["process"]["heat_loss"] [MJ/t]."""
    if coke is not None:
        return material_balance(case, spec, coke)
    from scipy.optimize import brentq
    want = spec["process"]["heat_loss"]

    def gap(k):
        return material_balance(case, spec, k).losses - want
    lo = hi = None
    for k in range(150, 1251, 50):
        try:
            g = gap(k)
        except ValueError as exc:
            last = exc
            continue
        if g < 0:
            lo = k
        else:
            hi = k
            break
    if hi is None:
        raise last if lo is None else ValueError("even 1250 kg/t of coke does not cover the heat")
    if lo is None:
        raise ValueError("the heat balance needs less coke than the carbon balance: raise r_d, or lower coal and oil")
    return material_balance(case, spec, brentq(gap, lo, hi, xtol=0.01))


def gas_limit(case: dict, spec: dict) -> float:
    """Smallest coke rate [kg/t] with enough gas for the indirect reduction: FeO/Fe equilibrium at 950 C (hydrogen counted as CO)."""
    from scipy.optimize import brentq

    def gap(k):
        try:
            d = material_balance(case, spec, k)
        except ValueError:
            return 1.0                      # no gas at all
        return d.eta_w / d.eta_eq - 1.0
    return brentq(gap, 100.0, 1500.0, xtol=0.1)


def with_process(spec: dict, **changes) -> dict:
    return {**spec, "process": {**spec["process"], **changes}}
