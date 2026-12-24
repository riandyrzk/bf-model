"""Separate ores against two published cases (README list 3i). Furnace A, 2D model.

    python scripts/check_ores_literature.py   -> results/ores_literature.csv

1. Deng, Zhang & Cang, Metalurgija 60 (2021) 185: industrial test, 450 m3 furnace, pellet share raised in five phases. Their sinter and
   pellet analyses and rates are used; lump ore is left out (its rate and analysis are not printed). Iron input, coke, blast, RI, porosity
   and size stay as in furnace A / data/ores.yaml. The slag basicity is not printed: 1.24 of the base case is ASSUMED.
2. Heikkilae et al., Steel Res. Int. (2020) 2000047: order in which pellet, sinter and lump ore reduce. Only their particle sizes are used.
"""
import copy
from concurrent.futures import ProcessPoolExecutor

import pandas as pd
from compare_ores import BASE, ORES, ROOT, row, separate, with_pellet

KEYS = ("TFe", "FeO", "SiO2", "CaO", "MgO", "Al2O3", "TiO2")
DENG = {"sinter 1": (55.81, 9.13, 5.26, 10.70, 2.10, 1.56, 0.18), "sinter 2": (55.49, 9.25, 5.14, 11.28, 2.12, 1.54, 0.15),
        "pellet 1": (63.10, 0.40, 5.80, 1.80, 1.40, 0.53, 0.50), "pellet 2": (62.20, 0.60, 6.30, 2.10, 1.60, 0.63, 0.16),
        "pellet 3": (61.00, 1.00, 4.50, 4.40, 1.80, 0.79, 0.70)}                      # Table 1, wt.%
PHASES = [{"sinter 1": 1287, "pellet 1": 330}, {"sinter 1": 1134, "pellet 1": 50, "pellet 2": 450}, {"sinter 1": 107, "sinter 2": 744, "pellet 3": 853},
          {"sinter 2": 675, "pellet 2": 291, "pellet 3": 690}, {"sinter 2": 430, "pellet 2": 366, "pellet 3": 821}]        # Table 2, kg/t
MEASURED = dict(limestone=(0, 0, 0, 14, 35), coke=(408, 401, 397, 395, 390), coal=(126, 131, 129, 129, 128))               # Table 2, kg/t
SIZES = {"sinter": 0.01425, "lump_ore": 0.0285, "pellet": 0.01125}                       # middle of the size classes of Heikkilae et al.


def blend(phase: dict, ore: str) -> tuple[float, dict]:
    """Mass and mean analysis of all sinters or all pellets of a phase (MnO not printed: Muchi 1967)."""
    parts = {k: m for k, m in phase.items() if k.startswith(ore)}
    m = sum(parts.values())
    return m, {"MnO": 0.0036, **{q: sum(v * DENG[k][i] for k, v in parts.items()) / m / 100 for i, q in enumerate(KEYS)}}


def jobs() -> list:
    mat, out = separate(), []
    iron = sum(BASE[k] * mat["compositions"][k]["TFe"] for k in ORES)
    for i, phase in enumerate(PHASES, 1):
        (ms, cs), (mp, cp) = blend(phase, "sinter"), blend(phase, "pellet")
        m = copy.deepcopy(mat)
        m["compositions"].update(sinter=cs, pellet=cp)
        q = iron / (ms * cs["TFe"] + mp * cp["TFe"])
        out.append((f"Deng phase {i}", mp / (ms + mp), {**BASE, "sinter": ms * q, "pellet": mp * q, "lump_ore": 0.0, "materials": m}, True))
    for k, v in SIZES.items():
        mat["ores"][k]["size"] = v
    out.append(("30 % pellet, sizes of Heikkilae", 0.3, {**with_pellet(0.3, mat), "materials": mat}, True))
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor() as ex:
        d = pd.DataFrame(ex.map(row, jobs()))
    d["limestone_kg_t"] = 1e3 * d.limestone_t_h / d.hot_metal_t_h
    for k, v in MEASURED.items():
        d[f"measured_{k}_kg_t"] = [*v, None]
    d.round(4).to_csv(ROOT / "results" / "ores_literature.csv", index=False)
    print(d.round(2).T.to_string())
