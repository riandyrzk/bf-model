"""How the share of iron reduced directly by carbon changes heat need and coke rate: 2D model with calculated coke rate, furnaces A and D.

The share is a result of the model, not an input. It is moved here by the reducibility of the ore (k1 and k5 together) and, for furnace A, by the
assumed temperature above which coke gasifies all CO2 (t_solution_loss). Writes results/direct_reduction.csv. 2 to 3 minutes on 4 cores."""
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from bfmodel import load_case                              # noqa: E402
from bfmodel.cokerate import solve_coke_rate               # noqa: E402
from bfmodel.directreduction import iron_reduction         # noqa: E402
from bfmodel.operating import corrected_overrides          # noqa: E402
from bfmodel.zones2d import zones                          # noqa: E402


def run(furnace: str, factor: float = 1.0, switch: float = 1273.0) -> dict:
    """factor: on the rate constants of the reduction by CO and H2; switch: t_solution_loss [K]."""
    case0, kin0 = load_case(furnace)
    kin = {"R1": {"k1": {"A": kin0["R1"]["k1"]["A"] * factor}}, "R5": {b: {"k5_A": kin0["R5"][b]["k5_A"] * factor} for b in ("low", "high")}}
    q = solve_coke_rate(furnace, build=lambda i: (corrected_overrides(case0, i), kin, {"heat_data": "corrected", "t_solution_loss": switch}))
    d, t, tg, b = iron_reduction(q.case, q.kin, q.field, q.hot_metal), q.hot_metal / 1e3, q.field.meta["top_gas"], q.balance
    return {"furnace": furnace, "reducibility": factor, "switch_K": switch, "converged": q.converged, "direct_iron_pct": 100 * d["share"],
            "rd_oxygen_above_tuyeres_pct": 100 * zones(q.field)["rd"], "coke_kg_t": q.coke_rate, "direct_heat_GJ_t": d["heat"] / t, "direct_carbon_kg_t": d["carbon"] / t,
            "burning_and_blast_GJ_t": (b["inputs"]["Coke and fuel burnt to CO"] + b["inputs"]["Hot blast"]) / t,
            "metal_and_slag_GJ_t": (b["outputs"]["Hot metal"] + b["outputs"]["Slag"]) / t, "top_gas_GJ_t": b["outputs"]["Top gas"] / t,
            "losses_GJ_t": q.loss / t, "top_gas_C": tg["T"] - 273.15, "eta_CO_pct": 100 * tg["y"] / (tg["x"] + tg["y"])}


def main():
    jobs = [("A", 0.5), ("D", 0.5), ("A", 2.0), ("D", 2.0), ("A",), ("D",), ("A", 1.0, 1173.0), ("A", 1.0, 1373.0)]
    with Pool(4) as pool:
        d = pd.DataFrame(pool.starmap(run, jobs, chunksize=1)).sort_values(["furnace", "switch_K", "direct_iron_pct"])
    d.round(3).to_csv(ROOT / "results" / "direct_reduction.csv", index=False)
    print(d.round(2).T.to_string())
    for name, g in d[d.switch_K == 1273.0].groupby("furnace"):
        slope = lambda k: 10 * np.polyfit(g.direct_iron_pct, g[k], 1)[0]      # noqa: E731
        print(f"{name}: +10 % of the iron: coke {slope('coke_kg_t'):+.0f} kg/t, burning + blast {slope('burning_and_blast_GJ_t'):+.2f} GJ/t, "
              f"of which the reaction {slope('direct_heat_GJ_t'):+.2f}")


if __name__ == "__main__":
    main()
