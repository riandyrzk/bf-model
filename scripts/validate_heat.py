"""Corrected heat data against those of Muchi (1967): furnaces A and D, compared with measured values.

    python scripts/validate_heat.py            # about 1 min; writes results/heat_comparison.csv
    python scripts/validate_heat.py --shen     # against Shen et al. (2015), about 1.5 min; writes results/heat_comparison_shen2015.csv
    python scripts/validate_heat.py --audit    # heat that the furnaces calculated with the data of 1967 lack with the corrected data, about 1 min

"flow": burden flow and liquid with the ore share of the page Model, the start setting there; the others: mixed bed, even burden.
"rate equation": coke gasifies CO2 at the speed of its rate equation; the others: all at once above 1273 K. "hearth gas": also the CO made below the tuyeres in
the gas; "slow shift": also the water-gas shift at the speed measured without ore (Yagi & Muchi 1970); "page": and at its speed on iron and iron oxides, as on
the page Model with the corrected data.

Also a heat balance of the whole furnace from the operating data of the journal alone (no model): what it leaves for heat losses.
"""
from __future__ import annotations

import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from bfmodel import enthalpy as en, load_case, raceway as rw, shen2015 as sh, simulate2d  # noqa: E402
from bfmodel.heatbalance import DISSOLVE_C, KCAL_TO_GJ, SIDE, furnace_balance, heat_balance  # noqa: E402
from bfmodel.model2d import Furnace2D  # noqa: E402
from bfmodel.moisture import moisture_data  # noqa: E402
from bfmodel.operating import CORRECTED_2D, CORRECTED_KINETICS, corrected_base, corrected_overrides, default_inputs, model_overrides, ore_profile  # noqa: E402
from bfmodel.validation import compare, load_paper_points  # noqa: E402
from bfmodel.zones2d import boundary_depth  # noqa: E402

T_TOP_MEASURED = 209.0          # C, Muchi (1967) Table 1, both furnaces


def depth_of(z, t, limit: float) -> float:
    """Depth [m] where the mean burden temperature of a level passes ``limit``; nan if it never does."""
    t = np.maximum.accumulate(t)
    return float(np.interp(limit, t, z)) if t[-1] >= limit else float("nan")


def run(name: str, furnace: str):
    case0, _ = load_case(furnace)
    flow = name.startswith("flow, ")
    kinetics = CORRECTED_KINETICS if any(k in name for k in ("rate equation", "hearth gas", "slow shift", "page")) else {}
    sets = {**CORRECTED_2D, "hearth_gas": "rate equation" not in name, "shift": "ore" if "page" in name else "kinetic" if "slow shift" in name else "equilibrium"}
    inp, s = default_inputs(case0), sh.burden_flow_settings(ore_profile()) if flow else {}
    true = "corrected" in name.split(", ")
    if "typical moisture" in name:
        inp["moisture"] = moisture_data()
    if true:
        o, s = corrected_overrides(case0, inp, raceway=flow and "2200 K" not in name), {**s, **(sets if kinetics else {"heat_data": "corrected"})}
        if "ore as 1967" in name:                # heat data alone, with the ore particles fitted to the heat data of 1967
            o["burden"].update({k: case0["burden"][k] for k in ("d_ore", "N_ore")})
    else:
        o = model_overrides(case0, inp)
        if "ore corrected" in name:
            o = {**o, **corrected_base(case0)}
    f = simulate2d(furnace, o, kinetics, s)
    case, kin = load_case(furnace, o, kinetics)
    h, tg = heat_balance(case, kin, f), f.meta["top_gas"]
    dry = 1.0 - tg["v"] - tg.get("s", 0.0)
    mae = {r["variable"]: r["mae"] for r in compare(f.mean_profile(), furnace)}
    up, low = boundary_depth(f, 1473.0), boundary_depth(f, 1673.0)
    row = {"furnace": furnace, "case": name, "converged": f.meta["converged"], "tuyere_gas_GJ_h": h["inputs"]["Hot gas at tuyeres"],
           "top_gas_C": tg["T"] - 273.15, "CO_dry_pct": 100 * tg["x"] / dry, "CO2_dry_pct": 100 * tg["y"] / dry, "H2_dry_pct": 100 * tg["w"] / dry,
           "eta_CO_pct": 100 * tg["y"] / (tg["x"] + tg["y"]), "burden_at_tuyeres_C": f.mean("t")[-1] - 273.15,
           "ore_reduced_pct": 100 * f.mean("fs")[-1], "gas_T_vs_journal_K": mae["T"], "shaft_closure": h["closure"],
           "melting_axis_from_m": up[0], "melting_axis_to_m": low[0], "melting_wall_from_m": up[-1], "melting_wall_to_m": low[-1],
           "melting_mean_from_m": depth_of(f.z, f.mean("t"), 1473.0), "melting_mean_to_m": depth_of(f.z, f.mean("t"), 1673.0)}
    if true:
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


def run_shen(name: str):
    """The furnace of Shen et al. (2015): errors against its maps [% of the journal's range]."""
    setting, heat = name.split(", ")
    over = {"model2d": {"heat_data": heat}}
    f = sh.run(over, setting=setting)
    case, kin, _ = sh.build(sh.config(sh.deep_merge(sh.config()["settings"][setting], over)))
    e, h, tg = {r["variable"]: r for r in sh.errors(f)}, heat_balance(case, kin, f), f.meta["top_gas"]
    names = ("Ts", "wCO", "eta", "fs", "MFcoke", "MFore")
    up, low = boundary_depth(f, 1473.0), boundary_depth(f, 1673.0)
    return {"case": name, "converged": f.meta["converged"], "gas_in_GJ_h": h["inputs"]["Hot gas at tuyeres"], "shaft_closure": h["closure"],
            **{k: e[k]["pct_range"] for k in names}, "mean": np.mean([e[k]["pct_range"] for k in names]), "T_rmse_K": e["Ts"]["rmse"], "T_bias_K": e["Ts"]["bias"],
            "top_gas_C": tg["T"] - 273.15, "melting_axis_from_m": up[0], "melting_axis_to_m": low[0]}


def audit(which: str):
    """Heat balance [GJ/h] of a furnace state that was calculated with the heat data of 1967, now with the corrected heat contents.
    ``missing``: what this state needs more than gas and charge bring. Burden flow and liquid; Shen: the setting fitted to the maps of that journal."""
    if which == "Shen 2015":
        f = sh.run(setting="flow")
        case, kin, s = sh.build(sh.config(sh.config()["settings"]["flow"]))
    else:
        s = sh.burden_flow_settings(ore_profile())
        f, (case, kin) = simulate2d(which, settings=s), load_case(which)
    m = Furnace2D(case, kin, {**s, "heat_data": "corrected"})
    b, one = m.burden, np.ones(m.nr)
    b.deadman, b.n = f["deadman"] > 0, 10 ** 6                 # the deadman as calculated, not looked for again
    R = {k: f[k] for k in ("R1", "R2", "R3", "R4", "R5", "R6")}
    b.flow()
    for _ in range(400):                                       # until the volume that disappears has settled
        b.state = b.march({k: v.copy() for k, v in R.items()}, f["t"], sink=True)
        b.flow()
    q = b.heat_contents(f["t"], np.where(np.isnan(f["tl"]), f["t"], f["tl"]))
    q1, q4, _ = m._heat_sources({**R, "R7": f["R7"]}, dict(fs=f["fs_solid"], fs_in=f["fs_in"], t=f["t"]))
    gas = lambda d: d["F"] * float(en.gas_mix(d["T"], d["x"], d["y"], d["w"], d["v"])[0]) * KCAL_TO_GJ     # noqa: E731
    r = {"gas in": gas(f.meta["gas_in"]), "charge": float(np.sum(m.stock.heat(one * m.t0, one * m.fs0, 0 * one, m.stock.carbon)[0])) * KCAL_TO_GJ,
         "reactions": -float(np.sum(m.V * (q1 + q4))) * KCAL_TO_GJ, "solids out": float(np.sum(q["solid"][0][-1] * b.leave)) * KCAL_TO_GJ,
         "liquid out": float(np.sum(q["liquid"][0][-1])) * KCAL_TO_GJ, "top gas": gas(f.meta["top_gas"]),
         "wall": float(np.sum(m.U * m.Awall * (f["T"][:, -1] - m.Twe))) * KCAL_TO_GJ}
    r["missing"] = r["reactions"] + r["solids out"] + r["liquid out"] + r["top gas"] + r["wall"] - r["gas in"] - r["charge"]
    return {"furnace": which, **r}


def main():
    if "--shen" in sys.argv or "--audit" in sys.argv:
        with Pool(4) as pool:
            if "--shen" in sys.argv:
                d = pd.DataFrame(pool.map(run_shen, [f"{s}, {h}" for s in ("flow", "journal", "simulator") for h in ("1967", "corrected")], chunksize=1)).round(3)
                d.to_csv(ROOT / "results" / "heat_comparison_shen2015.csv", index=False)
                print(d.T.to_string())
            if "--audit" in sys.argv:
                print(pd.DataFrame(pool.map(audit, ["A", "D", "Shen 2015"], chunksize=1)).round(1).to_string(index=False))
        return
    names = ["1967", "1967, ore corrected", "corrected, ore as 1967", "corrected", "corrected, typical moisture",
             "corrected, rate equation", "corrected, slow shift", "corrected, page", "flow, 1967", "flow, corrected, 2200 K", "flow, corrected", "flow, corrected, rate equation", "flow, corrected, hearth gas",
             "flow, corrected, slow shift", "flow, corrected, page", "flow, corrected, page, typical moisture"]
    with Pool(4) as pool:
        d = pd.DataFrame(pool.starmap(run, [(n, f) for f in "AD" for n in names], chunksize=1)).round(3)
    d.to_csv(ROOT / "results" / "heat_comparison.csv", index=False)
    print(d.T.to_string())
    for f in "AD":
        o = load_case(f)[0]["mass_balance"]["outputs"]["top_gas_observed"]
        q = load_paper_points(f)["t"]
        print(f"{f}: burden of the journal's curve passes 1473 K at {depth_of(*q, 1473.0):.1f} m and 1673 K at {depth_of(*q, 1673.0):.1f} m")
        print(f"{f}: measured top gas {T_TOP_MEASURED:.0f} C, CO {100 * o['CO']:.1f} %, CO2 {100 * o['CO2']:.1f} %, H2 {100 * o['H2']:.1f} %, "
              f"gas use {100 * o['CO2'] / (o['CO'] + o['CO2']):.1f} %; heat losses from the operating data {losses_from_data(f):.0f} GJ/h")


if __name__ == "__main__":
    main()
