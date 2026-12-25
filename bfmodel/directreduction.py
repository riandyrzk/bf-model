"""Iron reduced directly by carbon or indirectly by gas: share of the iron, heat and carbon of each route (page Model, tab *Heat balance*).

Each kmol of iron gives up its last oxygen as FeO by one of these routes:

  indirect  FeO + CO = Fe + CO2,  FeO + H2 = Fe + H2O       (R1, R5; the CO2 or H2O leaves with the gas)
  direct    FeO + C = Fe + CO                               as R1 or R5 whose CO2 or H2O coke gasifies again (R2, R6), as molten FeO on coke (R3),
                                                            or in the hearth, for the FeO that is left at tuyere level

``share`` is the direct part on the iron basis, hearth included. ``rd`` of zones2d.py is another number: the direct part of all ore oxygen removed
above the tuyeres; the oxygen of Fe2O3 and Fe3O4, always taken by gas first, makes it lower. Heats at 25 C from the standard heats of formation in
enthalpy.py, in both settings of the heat data. Nothing here changes a result of the model. Assumptions: README list 3o.
"""
from __future__ import annotations

import numpy as np

from .enthalpy import FORMATION
from .model2d import Field2D, Furnace2D
from .zones2d import reduction_split

M_C, M_FE = 12.011, 55.845
HEAT = {  # MJ per kmol Fe, positive = absorbed
    "direct": FORMATION["CO"] - FORMATION["FeO"],
    "CO": FORMATION["CO2"] - FORMATION["CO"] - FORMATION["FeO"],
    "H2": FORMATION["H2O"] - FORMATION["FeO"]}
WUSTITE = 1.0 / 3.0         # degree of reduction at which the ore is FeO
ROUTES = {"gasified": "Direct: CO2, H2O gasified by coke", "melt": "Direct: molten FeO on coke", "hearth": "Direct: FeO left, in hearth",
          "CO": "Indirect: by CO", "H2": "Indirect: by H2"}


def iron_reduction(case: dict, kin: dict, field: Field2D, hot_metal: float) -> dict:
    """hot_metal: kg/h. ``share`` and ``oxygen_share``: direct part of the iron and of all ore oxygen, hearth included. ``routes``: key -> iron
    [share of all], heat [GJ/h, positive = absorbed], carbon used by the reaction [kg/h]. ``per_10``: heat [GJ per t hot metal] for 10 % of the iron
    changed from CO to carbon."""
    m = Furnace2D(case, kin, field.meta["settings"])
    V = field["V"]
    iron = 2.0 * float(np.sum(m.Fs_j * m.cH0_j))                            # kmol Fe/h of the ore
    indirect, direct = reduction_split(field)
    above = float(np.sum(V * (indirect + direct)))
    oxygen = 1.5 * iron * (1.0 - m.fs0)                                     # ore oxygen as charged [kmol/h]
    melt, hearth = float(np.sum(V * field["R3"])), max(oxygen - above, 0.0)
    direct_o = float(np.sum(V * direct)) + hearth
    # carbon works where the ore is FeO already, so one direct O is one Fe                                                    # ASSUMED
    n = {"gasified": direct_o - hearth - melt, "melt": melt, "hearth": hearth}
    gas = field["R1"] + field["R5"]
    late = V * indirect * (field["fs"] > WUSTITE) / np.maximum(gas, 1e-30)  # indirect reduction of FeO, by CO and by H2
    co, h2 = float(np.sum(late * field["R1"])), float(np.sum(late * field["R5"]))
    rest = max(iron - direct_o, 0.0)
    n["CO"], n["H2"] = (rest * q / max(co + h2, 1e-30) for q in (co, h2))
    routes = {k: dict(iron=v / iron, heat=v * HEAT.get(k, HEAT["direct"]) * 1e-3, carbon=0.0 if k in ("CO", "H2") else v * M_C) for k, v in n.items()}
    return dict(share=direct_o / iron, oxygen_share=direct_o / (above + hearth), iron=iron * M_FE, routes=routes,
                heat=direct_o * HEAT["direct"] * 1e-3, carbon=direct_o * M_C, per_10=0.1 * iron * (HEAT["direct"] - HEAT["CO"]) / hot_metal)
