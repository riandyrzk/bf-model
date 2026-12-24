"""Does it matter that sinter, lump ore and pellet are separate? Furnace A, 2D model (README list 3i).

    python scripts/compare_ores.py            -> results/ores_comparison.csv and .png

Cases: one ore as in Muchi (1967); three ores with the same t/h; then sinter replaced by pellet at constant iron. Coke, blast and lump
ore stay the same. With three ores the limestone is set so that the slag keeps the CaO/SiO2 of the 1967 case.
The cases "only ..." change one property of the pellet at a time and leave the others as in the sinter.
"""
import copy
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from bfmodel import load_case, simulate2d                                                   # noqa: E402
from bfmodel.composition import composition, limestone_for_basicity                         # noqa: E402
from bfmodel.operating import ORES, carbon_check, default_inputs, model_overrides           # noqa: E402
from bfmodel.ores import separate                                                           # noqa: E402
from bfmodel.zones2d import boundary_depth, zones                                           # noqa: E402

CASE = load_case("A")[0]
BASE = default_inputs(CASE)
SHARES = (0, 10, 20, 30, 40, 50, 60)        # pellet, % of the ore mass
NAMES = {"sinter": "sinter", "lump_ore": "lump ore", "pellet": "pellet"}


def with_pellet(share: float, mat: dict) -> dict:
    """Pellet = share of the ore mass, sinter takes the rest of the iron, lump ore constant."""
    fe = {k: mat["compositions"][k]["TFe"] for k in ORES}
    iron = BASE["sinter"] * fe["sinter"] + BASE["pellet"] * fe["pellet"]
    lump = BASE["lump_ore"]
    # pellet p, sinter s: p = share (p + s + lump), p Fe_p + s Fe_s = iron
    a = share / (1 - share)
    s = (iron - a * lump * fe["pellet"]) / (a * fe["pellet"] + fe["sinter"])
    return {**BASE, "sinter": s, "pellet": a * (s + lump)}


def row(job) -> dict:
    name, share, inputs, fixed_slag = job
    if fixed_slag:
        inputs = {**inputs, "limestone": limestone_for_basicity(CASE, inputs, composition(CASE, BASE).basicity["B2"])}
    f = simulate2d("A", model_overrides(CASE, inputs))
    q, t = composition(CASE, inputs), f.meta["top_gas"]
    mass = {s.name: s.mass for s in q.balance.streams}
    hm, tm = mass["Hot metal"], f.mean("t")
    c = carbon_check(CASE, inputs, f)
    out = {"case": name, "pellet_pct": 100 * share, **{f"{k}_t_h": inputs[k] for k in (*ORES, "limestone")},
           "hot_metal_t_h": hm / 1e3, "slag_kg_t": 1e3 * mass["Slag"] / hm, "CaO_SiO2": q.basicity["B2"], "Al2O3_slag_pct": 100 * q.slag_analysed["Al2O3"],
           "Si_pct": 100 * q.hot_metal["Si"], "S_pct": 100 * q.hot_metal["S"],
           "eta_CO_pct": 100 * t["y"] / (t["x"] + t["y"]), "top_gas_C": t["T"] - 273.15, "pressure_drop_kg_cm2": f.meta["p_bottom"] / 1e4 - 1.0332 - CASE["top"]["p0_gauge"],
           "direct_reduction_pct": 100 * zones(f)["rd"], "reduced_at_1000C_pct": 100 * float(np.interp(1273.15, tm, f.mean("fs"))),
           "reduced_at_tuyeres_pct": 100 * float(f.mean("fs")[-1]), "cohesive_top_m": float(boundary_depth(f, 1473.0).mean()),
           "carbon_used_kg_t": 1e3 * c["used"] / hm, "converged": f.meta["converged"]}
    for k in f.meta["ores"]:
        out[f"{k}_reduced_at_1000C_pct"] = 100 * float(np.interp(1273.15, tm, f.mean(f"fs_{k}")))
    return out


def jobs() -> list:
    mat = separate()
    out = [("one ore (Muchi 1967)", BASE["pellet"] / sum(BASE[k] for k in ORES), BASE, False),
           ("three ores, same t/h, same limestone", BASE["pellet"] / sum(BASE[k] for k in ORES), {**BASE, "materials": mat}, False),
           ("three ores, same t/h", BASE["pellet"] / sum(BASE[k] for k in ORES), {**BASE, "materials": mat}, True)]
    out += [("three ores", s / 100, {**with_pellet(s / 100, mat), "materials": mat}, True) for s in SHARES]
    out.append(("one ore (Muchi 1967), 30 % pellet", 0.3, with_pellet(0.3, dict(compositions={k: CASE["mass_balance"]["compositions"]["ore"] for k in ORES})), False))
    for label, keys in (("analysis", ()), ("size", ("size",)), ("porosity and reducibility", ("porosity", "RI"))):
        m = copy.deepcopy(mat)
        for k in ("size", "porosity", "RI", "bulk"):
            if k not in keys:
                m["ores"]["pellet"][k] = m["ores"]["sinter"][k]
        m["ores"]["pellet"]["bulk"] = m["ores"]["sinter"]["bulk"] or CASE["charge"]["materials"]["sinter"]["mass"] / CASE["charge"]["materials"]["sinter"]["vol"]
        if label != "analysis":
            m["compositions"]["pellet"] = m["compositions"]["sinter"]
        out.append((f"30 % pellet, only {label}", 0.3, {**with_pellet(0.3, m), "materials": m}, True))
    return out


def figure(d: pd.DataFrame, path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    s, one = d[d.case == "three ores"], d[d.case == "one ore (Muchi 1967)"].iloc[0]
    panels = [("reduced_at_1000C_pct", "Ore reduced at 1000 °C [%]"), ("eta_CO_pct", "Gas utilisation ηCO [%]"), ("carbon_used_kg_t", "Carbon used [kg/t hot metal]"),
              ("slag_kg_t", "Slag [kg/t hot metal]"), ("pressure_drop_kg_cm2", "Pressure drop [kg/cm²]"), ("limestone_t_h", "Limestone needed [t/h]")]
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.6), layout="constrained")
    for ax, (k, lab) in zip(axes.flat, panels):
        if k == "reduced_at_1000C_pct":
            for o, c in (("sinter", "#c2571a"), ("lump_ore", "#7a5230"), ("pellet", "#2a78d6")):
                y = s[f"{o}_{k}"]
                ax.plot(s.pellet_pct, y, color=c, lw=1.5)
                i = -1 if o != "pellet" else 1
                ax.annotate(NAMES[o], (s.pellet_pct.iloc[i], y.iloc[i]), xytext=(0, 5), textcoords="offset points", color=c, ha="right" if i < 0 else "left", fontsize=9)
        ax.plot(s.pellet_pct, s[k], color="#191919", lw=2, marker="o", ms=4, label="three ores (mean)")
        ax.plot(one.pellet_pct, one[k], marker="D", color="#888", ls="none", label="one ore (Muchi 1967)")
        ax.set_title(lab, loc="left", fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", color="#e6e6e6")
        ax.set_axisbelow(True)
    for ax in axes[1]:
        ax.set_xlabel("Pellet [% of the ore mass], replacing sinter")
    axes[0, 1].legend(frameon=False, fontsize=9)
    fig.savefig(path, dpi=170)


if __name__ == "__main__":
    with ProcessPoolExecutor() as ex:
        d = pd.DataFrame(ex.map(row, jobs()))
    d.round(4).to_csv(ROOT / "results" / "ores_comparison.csv", index=False)
    figure(d, ROOT / "results" / "ores_comparison.png")
    print(d.round(2).T.to_string())
