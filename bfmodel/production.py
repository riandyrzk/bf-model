"""Figures of a running furnace from its inputs and its top gas: elements, blast that really enters, use of heat and carbon (page Model, tab *Production*).

A plant weighs its charge, measures its blast and analyses its top gas. These balances turn that into numbers nobody measures. The 2D model is not
needed for them; its top gas can be put in the place of the measured one, to compare the two.

  elements   share of every element that leaves with hot metal, slag, dust and top gas (streams of massbalance.py)
  gas        carbon balance: carbon charged - hot metal - dust = CO + CO2 of the top gas, so the analysis gives the volume
  blast      nitrogen balance: N2 of that volume - N2 of the coal = N2 of the blast that entered; what the blower gives on top of it has leaked
  hydrogen   hydrogen balance: what is not H2 in the dry top gas has become H2O; its share is the use of hydrogen
  heat       balance above 25 C over the first and last state of every material. In: carbon to CO and CO2, hydrogen to H2O, hot blast, charge.
             Out: splitting the oxides, carbonates, steam and coal; hot metal; slag; drying; top gas; what is left are the heat losses
  K_heat     heat in that is neither in the top gas nor lost / heat in; None if the heat in does not cover the needs
  K_carbon   heat the oxidised carbon gave / heat it would give if all of it became CO2

Assumptions: README list 3p.
"""
from __future__ import annotations

from . import enthalpy as en
from . import raceway as rw
from .compounds import GANGUE, compound_balance, streams
from .heatbalance import DISSOLVE_C, KCAL_TO_GJ, SIDE
from .massbalance import M, WATER, MassBalance, mw
from .moisture import LATENT

VM = rw.VM
OUT = ("Hot metal", "Slag", "Dust", "Top gas")
BLAST = ("Blast air", "Blast moisture")
CARBONATE = 178.3                                       # MJ/kmol, CaCO3 -> CaO + CO2 at 25 C (R4, enthalpy.py)
F = en.FORMATION                                        # MJ/kmol


def distribution(b: MassBalance) -> dict:
    """{element: {output stream: share of all that leaves}} for the elements that leave with metal, slag or dust."""
    mass = {s.name: s.elements for s in b.streams if s.kind == "out"}
    rows = {}
    for e in ("Fe", "C", "Si", "Mn", "P", "S", "Ca", "Mg", "Al", "Ti"):
        q = {n: mass[n].get(e, 0.0) for n in OUT}
        if sum(q.values()) > 0:
            rows[e] = {n: v / sum(q.values()) for n, v in q.items()}
    return rows


def iron_loss(b: MassBalance) -> dict:
    """Iron that does not end in the hot metal: ``slag`` and ``dust`` [kg Fe per t hot metal]; ``recovery``: share of the iron in the hot metal."""
    s = {q.name: q for q in b.streams if q.kind == "out"}
    per_t = 1e3 / s["Hot metal"].mass
    return dict(slag=per_t * s["Slag"].elements.get("Fe", 0.0), dust=per_t * s["Dust"].elements.get("Fe", 0.0),
                recovery=distribution(b)["Fe"]["Hot metal"])


def gas_carbon(b: MassBalance) -> float:
    """Carbon that leaves as CO and CO2 [kmol/h]."""
    c = {s.name: s.elements.get("C", 0.0) * (1 if s.kind == "in" else -1) for s in b.streams if s.name != "Top gas"}
    return sum(c.values()) / M["C"]


def blast_from_gas(b: MassBalance, gas: dict, Fb: float, O2_blast: float = 0.21) -> dict:
    """Blast that entered, from a dry top gas analysis. gas: CO, CO2, H2 [volume fractions]; N2 is the rest. Fb: blast of the blower, dry [Nm3/min].

    ``leak``: share of the blower's blast that did not enter. Negative: the gas holds more nitrogen than the blower gives, so the data do not fit."""
    n2 = 1.0 - gas["CO"] - gas["CO2"] - gas["H2"]
    if gas["CO"] <= 0 or gas["CO2"] <= 0 or gas["H2"] < 0 or n2 <= 0:
        raise ValueError("CO and CO2 of the top gas must be above zero, and CO, CO2 and H2 together below 100 %")
    V = gas_carbon(b) * VM / (gas["CO"] + gas["CO2"])
    other = sum(s.elements.get("N", 0.0) for s in b.streams if s.kind == "in" and s.name not in BLAST) / (2 * M["N"]) * VM
    blast = (V * n2 - other) / (1.0 - O2_blast) / 60.0
    return dict(gas=V, N2=n2, blast=blast, leak=1.0 - blast / Fb)


def measured_state(b: MassBalance, gas: dict, T: float, Fb: float, O2_blast: float = 0.21) -> dict:
    """Top gas [kmol/h] behind a measured dry analysis, for ``heat_use``; T [K]."""
    q = blast_from_gas(b, gas, Fb, O2_blast)
    n = {k: q["gas"] * v / VM for k, v in (("CO", gas["CO"]), ("CO2", gas["CO2"]), ("H2", gas["H2"]), ("N2", q["N2"]))}
    k = q["blast"] / Fb
    H2 = _hydrogen(b, k)
    return {**n, "H2O": max(H2 - n["H2"], 0.0), "T": T, "blast": k, "H2_in": H2, "H2_fits": n["H2"] <= H2}


def model_state(b: MassBalance, top_gas: dict) -> dict:
    """The same from the top gas of the 2D model: its temperature and its CO2 and H2O shares, on the carbon and hydrogen of the inputs."""
    C, H2 = gas_carbon(b), _hydrogen(b, 1.0)
    eta = top_gas["y"] / (top_gas["x"] + top_gas["y"])
    h = top_gas["v"] / (top_gas["v"] + top_gas["w"]) if top_gas["v"] + top_gas["w"] > 0 else 0.0
    N2 = sum(s.elements.get("N", 0.0) for s in b.streams if s.kind == "in") / (2 * M["N"])
    return dict(CO=C * (1 - eta), CO2=C * eta, H2=H2 * (1 - h), H2O=H2 * h, N2=N2, T=top_gas["T"], blast=1.0, H2_in=H2, H2_fits=True)


def _hydrogen(b: MassBalance, k: float) -> float:
    """Hydrogen of blast moisture, oil and coal [kmol H2/h]; k: share of the blast that entered. The free water of the charge only evaporates."""
    return sum(s.elements.get("H", 0.0) * (k if s.name in BLAST else 1.0) for s in b.streams if s.kind == "in" and s.name != WATER) / (2 * M["H"])


def charge_heat(b: MassBalance, t0: float) -> float:
    """Heat content of the charge above 25 C [GJ/h]; t0 [K]."""
    h = lambda k: float(en.h_solid(k, t0)[0])      # noqa: E731
    total = 0.0
    for name, c in streams(b, "in").items():
        if name not in ("Limestone", "Dolomite"):
            total += sum(c[k] * h(k) for k in ("Fe2O3", "Fe3O4", "FeO", "Fe", *GANGUE))
    for s in b.streams:
        if s.name == "Coke":
            total += s.elements["C"] * h("C")
        elif s.name in ("Limestone", "Dolomite"):
            total += s.mass * h("CaCO3")
    return total * KCAL_TO_GJ


def heat_use(case: dict, b: MassBalance, gas: dict, T_metal: float, t0: float) -> dict:
    """Heat balance over first and last states [GJ/h] and the two coefficients. case: furnace with the inputs merged in (raceway block);
    gas: ``measured_state`` or ``model_state``; T_metal, t0 [K]."""
    s = {q.name: q for q in b.streams}
    el = lambda name, e: s[name].elements.get(e, 0.0) if name in s else 0.0      # noqa: E731
    r, hm, blast = case["raceway"], s["Hot metal"], gas["blast"]
    MJ = 1e-3

    # carbon of the limestone comes in as CO2 already; the rest was oxidised in the furnace
    stone = (el("Limestone", "C") + el("Dolomite", "C")) / M["C"]
    CO2 = gas["CO2"] - stone
    if CO2 < 0:
        raise ValueError("the top gas holds less CO2 than the limestone gives")
    carbon = -(gas["CO"] * F["CO"] + CO2 * F["CO2"]) * MJ
    steam = el("Blast moisture", "H") / (2 * M["H"]) * blast
    air = {"O2": el("Blast air", "O") / mw("O2"), "N2": el("Blast air", "N") / mw("N2")}
    hot = (sum(n * blast * rw._h(k, r["T_blast"]) for k, n in air.items()) + steam * rw._h("H2O", r["T_blast"])) * KCAL_TO_GJ
    inputs = {"Carbon to CO and CO2": carbon, "Hydrogen to H2O": -gas["H2O"] * F["H2O"] * MJ, "Hot blast": hot, "Charge": charge_heat(b, t0)}

    formed = {q["compound"]: q["converted"] for q in compound_balance(b) if q["converted"] is not None}
    oxides = sum(formed[k] / mw(k) * F[k] for k in ("Fe2O3", "Fe3O4", "FeO")) * MJ              # used up is negative, so is the heat of formation
    side = sum(hm.elements.get(k, 0.0) / a * h for k, (a, h) in SIDE.items()) * MJ + hm.elements.get("C", 0.0) / M["C"] * DISSOLVE_C * MJ
    water = s[WATER].mass / mw("H2O") if WATER in s else 0.0
    sensible = lambda k, n: n * float(en.h_gas(k, gas["T"]))      # noqa: E731
    top = sum(sensible(k, gas[k] + (water if k == "H2O" else 0.0)) for k in ("CO", "CO2", "H2", "H2O", "N2")) * KCAL_TO_GJ
    useful = {"Iron oxides to iron": oxides, "Si, Mn, P and C of the metal": side, "Limestone": stone * CARBONATE * MJ,
              "Blast moisture": -steam * F["H2O"] * MJ,
              "Hot metal": hm.mass * float(en.h_solid("Fe_l", T_metal)[0]) * KCAL_TO_GJ,
              "Slag": s["Slag"].mass * float(en.h_solid("slag_l", T_metal + 30.0)[0]) * KCAL_TO_GJ}      # 30 K hotter: Muchi (1967), Table 5
    if "PCI (coal)" in s:
        useful["Breaking down the coal"] = -s["PCI (coal)"].mass * rw.coal_formation_heat(r["coal"]) * KCAL_TO_GJ
    if water:
        useful["Drying of the charge"] = s[WATER].mass * LATENT * KCAL_TO_GJ
    total = sum(inputs.values())
    lost = total - sum(useful.values()) - top
    n = gas["CO"] + CO2
    return dict(inputs=inputs, useful=useful, top_gas=top, losses=lost, total=total, K_heat=1.0 - (top + lost) / total if lost >= 0 else None,
                K_carbon=carbon / (-n * F["CO2"] * MJ), eta_CO=gas["CO2"] / (gas["CO"] + gas["CO2"]),
                eta_H2=gas["H2O"] / gas["H2_in"] if gas["H2_in"] > 0 else 0.0, H2_fits=gas["H2_fits"])
