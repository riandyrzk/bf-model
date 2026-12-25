"""Corrected heat data against those of Muchi (1967): furnaces A and D, compared with measured values.

    python scripts/validate_heat.py            # about 1 min; writes results/heat_comparison.csv

Also a heat balance of the whole furnace from the operating data of the journal alone (no model): what it leaves for heat losses.
"""
from __future__ import annotations

import sys
from multiprocessing import Pool
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from bfmodel import enthalpy as en, load_case, raceway as rw, simulate2d  # noqa: E402
from bfmodel.heatbalance import DISSOLVE_C, KCAL_TO_GJ, SIDE, furnace_balance, heat_balance  # noqa: E402
from bfmodel.moisture import moisture_data  # noqa: E402
from bfmodel.operating import corrected_base, corrected_overrides, default_inputs, model_overrides  # noqa: E402
from bfmodel.validation import compare  # noqa: E402

T_TOP_MEASURED = 209.0          # C, Muchi (1967) Table 1, both furnaces


def run(name: str, furnace: str):
    case0, _ = load_case(furnace)
    inp, s = default_inputs(case0), {}
    if "typical moisture" in name:
        inp["moisture"] = moisture_data()
    if name.startswith("corrected"):
        o, s = corrected_overrides(case0, inp), {"heat_data": "corrected"}
        if "ore as 1967" in name:                # heat data alone, with the ore particles fitted to the heat data of 1967
            o["burden"].update({k: case0["burden"][k] for k in ("d_ore", "N_ore")})
    else:
        o = model_overrides(case0, inp)
        if "ore corrected" in name:
            o = {**o, **corrected_base(case0)}
    f = simulate2d(furnace, o, settings=s)
    case, kin = load_case(furnace, o)
    h, tg = heat_balance(case, kin, f), f.meta["top_gas"]
    dry = 1.0 - tg["v"] - tg.get("s", 0.0)
    mae = {r["variable"]: r["mae"] for r in compare(f.mean_profile(), furnace)}
    row = {"furnace": furnace, "case": name, "converged": f.meta["converged"], "tuyere_gas_GJ_h": h["inputs"]["Hot gas at tuyeres"],
           "top_gas_C": tg["T"] - 273.15, "CO_dry_pct": 100 * tg["x"] / dry, "CO2_dry_pct": 100 * tg["y"] / dry,
           "eta_CO_pct": 100 * tg["y"] / (tg["x"] + tg["y"]), "burden_at_tuyeres_C": f.mean("t")[-1] - 273.15,
           "ore_reduced_pct": 100 * f.mean("fs")[-1], "gas_T_vs_journal_K": mae["T"], "shaft_closure": h["closure"]}
    if s:
        b = furnace_balance(case, kin, f)
        row.update(left_below_tuyeres_GJ_h=b["remainder"], all_losses_GJ_h=b["remainder"] + b["outputs"]["Wall loss above the tuyeres"],
                   Eq106_GJ_h=b["loss_journal"])
    return row


def losses_from_data(furnace: str) -> float:
    """Heat left for all losses [GJ/h] from the operating data alone: top gas of Table 4 at the measured temperature, cold dry charge."""
    case, _ = load_case(furnace)
    mb = case["mass_balance"]
    i, o, c = mb["inputs"], mb["outputs"], mb["compositions"]
    H, n, g = en.FORMATION, o["F0"] / en.VM, o["top_gas"]
    f, lime = rw.feed(case["operation"], case["raceway"]), i["limestone"] / 100.09
    h_in = 1e-3 * n * (-g["CO"] * H["CO"]) - 1e-3 * (n * g["CO2"] - lime) * H["CO2"]
    h_in += sum(f[k] * float(rw._h(k, case["raceway"]["T_blast"])) for k in ("O2", "N2", "H2O")) * KCAL_TO_GJ
    feo = i["ore"] * c["ore"]["FeO"] / 71.844
    fe2 = 0.5 * (i["ore"] * c["ore"]["TFe"] / 55.845 - feo)
    hm, T = c["hot_metal"], case["hearth"]["T_hot_metal"]
    out = -1e-3 * (fe2 * H["Fe2O3"] + feo * H["FeO"] + f["H2O"] * H["H2O"]) + 1e-3 * lime * 178.3
    out += 1e-3 * o["hot_metal"] * (sum(hm.get(k, 0.0) / a * h for k, (a, h) in SIDE.items()) + hm["C"] / 12.011 * DISSOLVE_C)
    out += (o["hot_metal"] * float(en.h_solid("Fe_l", T)[0]) + o["slag_observed"] * float(en.h_solid("slag_l", T + 30.0)[0])) * KCAL_TO_GJ
    out += o["F0"] * float(en.gas_mix(T_TOP_MEASURED + 273.15, g["CO"], g["CO2"], g["H2"], 0.0)[0]) * KCAL_TO_GJ
    return h_in - out


def main():
    names = ["1967", "1967, ore corrected", "corrected, ore as 1967", "corrected", "corrected, typical moisture"]
    with Pool(4) as pool:
        d = pd.DataFrame(pool.starmap(run, [(n, f) for f in "AD" for n in names], chunksize=1)).round(3)
    d.to_csv(ROOT / "results" / "heat_comparison.csv", index=False)
    print(d.T.to_string())
    for f in "AD":
        o = load_case(f)[0]["mass_balance"]["outputs"]["top_gas_observed"]
        print(f"{f}: measured top gas {T_TOP_MEASURED:.0f} C, CO {100 * o['CO']:.1f} %, CO2 {100 * o['CO2']:.1f} %, "
              f"gas use {100 * o['CO2'] / (o['CO'] + o['CO2']):.1f} %; heat losses from the operating data {losses_from_data(f):.0f} GJ/h")


if __name__ == "__main__":
    main()
