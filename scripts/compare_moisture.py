"""Effect of the free water of the charge on furnace A (2D), README list 3j. Writes results/moisture_comparison.csv.

python scripts/compare_moisture.py
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from bfmodel import load_case, simulate2d  # noqa: E402
from bfmodel.heatbalance import heat_balance  # noqa: E402
from bfmodel.moisture import moisture_data  # noqa: E402
from bfmodel.operating import carbon_check, default_inputs, model_overrides, predicted_balance  # noqa: E402

CASE, _ = load_case("A")
BASE = default_inputs(CASE)


def run(name, t0, moisture, limits=None):
    i = {**BASE, "moisture": moisture}
    o = model_overrides(CASE, i)
    o["top"] = {**o.get("top", {}), "t0": t0 + 273.15 if t0 != 178 else CASE["top"]["t0"]}
    if limits:
        o["options"] = {"drying_range": limits}
    f = simulate2d("A", o)
    case, kin = load_case("A", o)
    hb, tg = heat_balance(case, kin, f), f.meta["top_gas"]
    hm = next(s.mass for s in predicted_balance(CASE, i).streams if s.name == "Hot metal") / 1e3
    water = f.meta.get("water", {}).get("charged", 0.0)
    left = f.mean("water_left") if water else np.zeros(len(f.z))
    return {"case": name, "charge_C": t0, "water_t_h": water / 1e3, "water_kg_t": water / hm, "top_gas_C": tg["T"] - 273.15,
            "H2O_top_gas_pct": 100 * (tg["v"] + tg.get("s", 0.0)), "eta_CO_pct": 100 * tg["y"] / (tg["x"] + tg["y"]),
            "drying_GJ_h": hb["outputs"].get("Drying of the charge", 0.0), "top_gas_GJ_h": hb["outputs"]["Top gas"], "heat_in_GJ_h": hb["total_in"],
            "dry_below_m": float(f.z[np.nonzero(left > 0.01)[0][-1]] + f.meta["dz"] / 2) if left.max() > 0.01 else 0.0,
            "burden_at_1m_C": float(np.interp(1.0, f.z, f.mean("t"))) - 273.15, "burden_at_5m_C": float(np.interp(5.0, f.z, f.mean("t"))) - 273.15,
            "ore_reduced_tuyeres_pct": 100 * f.mean("fs")[-1], "pressure_drop_kg_cm2": f.meta["p_bottom"] / 1e4 - 1.0332 - CASE["top"]["p0_gauge"],
            "carbon_t_h": carbon_check(CASE, i, f)["used"] / 1e3, "heat_closure": hb["closure"], "converged": f.meta["converged"]}


def main():
    m = moisture_data()
    jobs = [("dry", 178, {}), ("typical moisture", 178, m), ("dry, cold charge", 25, {}), ("typical moisture, cold charge", 25, m)]
    jobs += [(f"only {k}", 178, {k: v}) for k, v in m.items()]
    jobs += [("typical, cold charge, drying at 90-110 C", 25, m, [363.0, 383.0]), ("1.5 x typical, cold charge", 25, {k: 1.5 * v for k, v in m.items()})]
    jobs += [("2 x typical, cold charge", 25, {k: 2 * v for k, v in m.items()})]
    with Pool(4) as pool:
        rows = pool.starmap(run, jobs, chunksize=1)
    d = pd.DataFrame(rows).round(3)
    d.to_csv(ROOT / "results" / "moisture_comparison.csv", index=False)
    print(d.T.to_string())


if __name__ == "__main__":
    main()
