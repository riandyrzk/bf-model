"""Material balance table (kg per t of hot metal) and the way of each raw material into the products, for the page Design (README list 3r).

``material_flows`` follows every element of a computed balance (massbalance.py) from its material to the products:
  dust        carbon from the coke, everything else from the ores
  limestone   its carbon goes to the gas as CO2
  hot metal, slag, gas   an element that several materials bring is shared in proportion to what each brings (carbon: the fuels)  # ASSUMED
  iron        the FeO of the slag comes from the ores, all scrap goes to the hot metal
  oxygen      with the oxides of the slag; the rest goes to the gas
"""
from __future__ import annotations

from .massbalance import FORMULA, M, SLAG_OXIDES, WATER, MassBalance

GROUPS = {"Sinter": "Ore", "Lump ore": "Ore", "Pellet": "Ore", "Limestone": "Flux", "Scrap (Fe)": "Scrap", "Coke": "Coke", "PCI (coal)": "Coal (PCI)",
          "Injected oil": "Oil", "Blast air": "Blast", "Blast moisture": "Blast", WATER: "Water in the charge"}
FUELS = ("Coke", "PCI (coal)", "Injected oil")
ORE_NAMES = ("Sinter", "Lump ore", "Pellet")
# kg O per kg of the element in the slag
O_PER = {e: FORMULA[ox]["O"] * M["O"] / (FORMULA[ox][e] * M[e]) for ox, e in {**SLAG_OXIDES, "P2O5": "P", "FeO": "Fe"}.items()}


def material_flows(b: MassBalance) -> dict:
    """{(material group, product): {element: kg}}; "Not analysed" is the part of a material without an analysis."""
    ins = {s.name: s for s in b.streams if s.kind == "in"}
    outs = {s.name: s for s in b.streams if s.kind == "out"}
    left = {n: dict(s.elements) for n, s in ins.items()}
    unknown = {n: s.mass - sum(s.elements.values()) for n, s in ins.items()}
    flows: dict = {}

    def give(material, product, element, kg):
        cell = flows.setdefault((GROUPS.get(material, material), product), {})
        cell[element] = cell.get(element, 0.0) + kg
        if element in left[material]:
            left[material][element] -= kg

    def shared(product, element, kg, among):
        have = {n: max(left[n].get(element, 0.0), 0.0) for n in among if n in left}
        total = sum(have.values())
        if kg > 0 and total > 0:
            for n, v in have.items():
                if v > 0:
                    give(n, product, element, kg * v / total)

    dust = outs["Dust"]
    for e, kg in dust.elements.items():
        shared("Dust", e, kg, ("Coke",) if e == "C" else ORE_NAMES)
    dust_rest, ores = dust.mass - sum(dust.elements.values()), [n for n in ORE_NAMES if n in ins]
    for n in ores:
        part = dust_rest * ins[n].mass / sum(ins[q].mass for q in ores)
        give(n, "Dust", "Not analysed", part)
        unknown[n] -= part

    def slag(e, among):
        before = {n: left[n].get(e, 0.0) for n in ins}
        shared("Slag", e, outs["Slag"].elements[e], among)
        for n in ins:
            if e in O_PER and before[n] != left[n].get(e, 0.0):
                give(n, "Slag", "O", (before[n] - left[n].get(e, 0.0)) * O_PER[e])

    slag("Fe", ORE_NAMES)
    for e, kg in outs["Hot metal"].elements.items():
        shared("Hot metal", e, kg, FUELS if e == "C" else ins)
    for e in outs["Slag"].elements:
        if e not in ("O", "Fe"):
            slag(e, ins)
    for n in ins:                                   # what is left leaves with the gas
        for e, kg in list(left[n].items()):
            if abs(kg) > 1e-9:
                give(n, "Top gas", e, kg)
        if abs(unknown[n]) > 1e-9:
            give(n, "Not analysed", "Not analysed", unknown[n])
    return flows


def balance_table(b: MassBalance, steam: float) -> dict:
    """Input and output items [kg], as the USTB lecture table; steam: water vapour in the top gas made in the furnace [kg], without that of the charge."""
    m = {s.name: s.mass for s in b.streams}
    inputs = {g: sum(v for n, v in m.items() if GROUPS.get(n) == g) for g in dict.fromkeys(GROUPS.values())}
    water = steam + m.get(WATER, 0.0)
    outputs = {"Hot metal": m["Hot metal"], "Slag": m["Slag"], "Top gas (dry)": m["Top gas"] - water, "Moisture in the gas": water, "Dust": m["Dust"],
               "Not analysed": m.get("Not analysed", 0.0)}
    total_in, total_out = sum(inputs.values()), sum(outputs.values())
    return dict(inputs=inputs, outputs=outputs, total_in=total_in, total_out=total_out, error=total_out - total_in, relative=(total_out - total_in) / total_in)
