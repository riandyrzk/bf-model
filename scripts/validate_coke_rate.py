"""Coke rate calculated by the 2D model against the measured one of Muchi (1967), furnaces A and D, and the effect of the inputs (README list 3n).

    python scripts/validate_coke_rate.py       # about 2 min on 4 cores; writes results/coke_rate.csv
"""
from __future__ import annotations

import sys
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))
from bfmodel import load_case  # noqa: E402
from bfmodel.cokerate import solve_coke_rate  # noqa: E402
from bfmodel.moisture import moisture_data  # noqa: E402
from bfmodel.operating import default_inputs, ore_profile  # noqa: E402
from bfmodel.shen2015 import burden_flow_settings  # noqa: E402

START, FLOW = "ore share of the page Model", "ore share of the page Model, burden flow and liquid"


def run(furnace: str, name: str, change: dict, loss: str | float | None = None, even: bool = False) -> dict:
    """loss: "data" = what the operating data of the journal leave (validate_heat.losses_from_data). even: even burden of Muchi (1967)."""
    from validate_heat import losses_from_data
    case, _ = load_case(furnace)
    base = default_inputs(case)
    q = solve_coke_rate(furnace, {**base, **change}, loss=losses_from_data(furnace) if loss == "data" else loss, 
                        settings={} if even else burden_flow_settings(ore_profile()) if name.startswith(FLOW) else ore_profile())
    out, tg = case["mass_balance"]["outputs"], q.field.meta["top_gas"]
    measured, blast = 1e6 * base["coke"] / out["hot_metal_observed"], 6e4 * base["Fb"] / out["hot_metal_observed"]
    return {"furnace": furnace, "case": name, "converged": q.converged, "runs": len(q.history), "coke_kg_t": q.coke_rate, "measured_kg_t": measured,
            "coke_error_pct": 100 * (q.coke_rate / measured - 1), "blast_Nm3_t": q.blast_rate, "blast_error_pct": 100 * (q.blast_rate / blast - 1),
            "coal_kg_t": 1e6 * q.inputs["pci"] / q.hot_metal, "oil_kg_t": 1e6 * q.inputs["oil"] / q.hot_metal, "heat_loss_GJ_h": q.loss,
            "top_gas_C": tg["T"] - 273.15, "eta_CO_pct": 100 * tg["y"] / (tg["x"] + tg["y"]), "ore_reduced_pct": 100 * q.field.mean("fs")[-1]}


def main():
    jobs = [(f, "even burden (1967), loss Eq. (106)", {}, None, True) for f in "AD"] + [(f, "even burden (1967), loss of the operating data", {}, "data", True) for f in "AD"]
    jobs += [(f, n, {}) for n in (START, FLOW) for f in "AD"]
    b = default_inputs(load_case("A")[0])
    jobs += [("A", "typical moisture", {"moisture": moisture_data()}), ("A", "hot blast + 100 K", {"T_blast": b["T_blast"] + 100}),
             ("A", "no oil", {"oil": 0.0}), ("A", "no oil, 15 t/h coal", {"oil": 0.0, "pci": 15.0}), ("A", "blast moisture + 10 g/Nm3", {"humidity": b["humidity"] + 10}),
             ("A", "heat loss + 10 GJ/h", {}, 64.85), ("A", FLOW + ", hot blast + 100 K", {"T_blast": b["T_blast"] + 100})]
    with Pool(4) as pool:
        d = pd.DataFrame(pool.starmap(run, jobs, chunksize=1)).round(2)
    d.to_csv(ROOT / "results" / "coke_rate.csv", index=False)
    print(d.T.to_string())


if __name__ == "__main__":
    main()
