"""Validate the improved 1D model stage by stage against Yagi & Muchi, Trans. ISIJ 10 (1970) 181-187.

    python scripts/validate_yagi1970.py

Prints every comparison and writes results/yagi1970_stages.png, yagi1970_furnace.png and yagi1970_errors.csv.
"""
from __future__ import annotations

import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from bfmodel import yagi1970 as yg  # noqa: E402

C = ["#257de0", "#f47230", "#00b894", "#f2a600"]
INK, GRID = "#666666", "#e6e6e6"


def job(a):
    return a, yg.run_case(a[0], closure=a[1])


def style(ax, title, xl, yl="z below stock line [m]", invert=True):
    ax.set_title(title, fontsize=10, loc="left")
    ax.set_xlabel(xl, fontsize=9, color=INK)
    ax.set_ylabel(yl, fontsize=9, color=INK)
    ax.grid(color=GRID, lw=0.7)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if invert:
        ax.invert_yaxis()


def pair(ax, prof, key, var, color, label, scale=1.0):
    ax.plot(yg.series(prof, var) * scale, prof.z, color=color, lw=2, label=label)
    if key in yg.points():
        z, v = yg.points()[key]
        ax.plot(v * scale, z, "o", ms=6, mfc="white", mec=color, mew=1.4)


def stages_figure(runs, out):
    fig, ax = plt.subplots(2, 3, figsize=(14, 9), constrained_layout=True)
    P = yg.points()
    a = ax[0, 0]
    for t1, col in zip((1822, 1872, 1922), C):
        s = yg.silica(t1)
        a.plot(s["fSi"], s["z"], color=col, lw=2, label=f"t1 = {t1} K")
        z, v = P[("1", f"t{t1}", "fSi")]
        a.plot(v, z, "o", ms=6, mfc="white", mec=col, mew=1.4)
    style(a, "Stage 1 (Fig. 1): silica reduction", "f_Si [-]")
    a = ax[0, 1]
    for case, col, lab in (("eta20_eq12", C[0], "0.20"), ("eta30_eq12", C[1], "0.30"), ("eta42_eq12", C[2], "0.42")):
        pair(a, runs[(case, "melt")], ("2", case, "w"), "w", col, f"utilisation {lab}", 100)
    style(a, "Stages 2-3 (Fig. 2): H2 in the gas", "H2 [mol %]")
    a.set_xlim(0, 7.5)
    a = ax[0, 2]
    t = yg.table1()
    x = np.arange(len(t))
    a.bar(x - 0.19, [r["paper"] for r in t], 0.34, color="#c3c2b7", label="paper, Table 1")
    a.bar(x + 0.19, [r["hp"] for r in t], 0.34, color=C[0], label="model")
    a.set_xticks(x, [f"Eq. {r['eq']}" for r in t])
    style(a, "Stage 4 (Table 1): heat transfer coefficient", "", "h_p [kcal/m2 hr C]", False)
    a = ax[1, 0]
    for case, col, lab in (("eta42_eq12", C[0], "Eq. 12 (single particle)"), ("eta42_eq13", C[1], "Eq. 13 (packed bed)")):
        pair(a, runs[(case, "melt")], ("4", case, "hp"), "hp", col, lab)
    style(a, "Stage 4 (Fig. 4): h_p along the furnace", "h_p [kcal/m2 hr C]")
    a.set_xlim(0, 200)
    a = ax[1, 1]
    from bfmodel import load_case
    from bfmodel import specific_heat as sh
    case, _ = load_case("A", yg.overrides_A("eta42_eq12"))
    ch, T = case["burden"]["charge"], np.linspace(400, 1650, 120)
    for (fs, fl, lab), col in zip(((0.05, 0, "as charged"), (1 / 3, 0, "all iron as FeO"), (1.0, 1.0, "all iron as Fe")), C):
        tot = ch["total"] - 3 * ch["FmH"] * (fs - 0.05) * 16
        a.plot(T, [sh.burden_cp(ch, k, fs, fl, tot, False)[0] for k in T], color=col, lw=2, label=lab)
    ab = load_case("A")[0]["burden"]["Cs"]
    a.plot(T, ab["a"] + ab["b"] * T, "--", color=INK, lw=1.6, label="1967 paper, Eq. 79")
    style(a, "Stage 5 (Eqs. 18-38): mean specific heat of the burden", "t [K]", "C_s [kcal/kg C]", False)
    a = ax[1, 2]
    r = yg.r1_on_paper_profiles(True)
    a.plot(r["model"], r["z"], color=C[0], lw=2, label="actual pressure (used)")
    r0 = yg.r1_on_paper_profiles(False)
    a.plot(r0["model"], r0["z"], color=C[1], lw=2, label="1 atm (1967 form)")
    a.plot(r["paper"], r["z"], "o", ms=6, mfc="white", mec=INK, mew=1.4, label="paper, Fig. 5")
    style(a, "Stage 6: R1 rate equation on the paper's own profiles", "R1 [kgmol/m3 hr]")
    for q in ax.flat:
        q.legend(fontsize=8, frameon=False)
    fig.suptitle("Yagi & Muchi (1970), stage by stage. Lines/blue bars: model. Open circles/grey bars: paper.", fontsize=11)
    fig.savefig(out, dpi=150)


def furnace_figure(runs, out):
    fig, ax = plt.subplots(2, 3, figsize=(14, 10), constrained_layout=True)
    e, p = "eta42_eq12", runs[("eta42_eq12", "melt")]
    a = ax[0, 0]
    q = runs[(e, "tuyere")]
    pair(a, p, ("4", e, "T"), "T", C[0], "gas T, melting level matched")
    a.plot(q["T"], q.z, color=C[1], lw=2, label="gas T, tuyere T matched")
    style(a, "Fig. 4: gas temperature (A, Eq. 12)", "K")
    a.set_xlim(400, 3000)
    a = ax[0, 1]
    pair(a, p, ("4", e, "x"), "x", C[0], "CO")
    pair(a, p, ("4", e, "y"), "y", C[1], "CO2")
    style(a, "Fig. 4: CO and CO2 (A, Eq. 12)", "mole fraction")
    a = ax[0, 2]
    pair(a, p, ("4", e, "fs"), "fs", C[0], "ore reduction f_s")
    pair(a, p, ("4", e, "fl"), "fl", C[1], "limestone f_l")
    style(a, "Fig. 4: conversion (A, Eq. 12)", "fraction")
    for a, f, c, t in ((ax[1, 0], "5", "eta30_eq12", "Fig. 5: reaction rates, B.F. (A)"),
                       (ax[1, 1], "6", "D", "Fig. 6: reaction rates, B.F. (D)")):
        r = runs[(c, "melt")]
        for (v, lab, k), col in zip((("R1", "R1 ore + CO", 1), ("R2", "R2 solution loss (kgmol CO)", 1),
                                     ("R4", "R4 limestone x 10", 10), ("R5", "R5 ore + H2", 1)), C):
            pair(a, r, (f, c, v), v, col, lab, k)
        style(a, t, "kgmol/m3 hr")
        a.set_xlim(0, 12)
    a = ax[1, 2]
    pair(a, runs[("eta30_eq12", "melt")], ("2", "eta30_eq12", "fs"), "fs", C[0], "A (Fig. 2)")
    pair(a, runs[("D", "melt")], ("6", "D", "fs"), "fs", C[1], "D (Fig. 6)")
    style(a, "Figs. 2 and 6: ore reduction f_s", "fraction")
    for q in ax.flat:
        q.legend(fontsize=8, frameon=False)
    fig.suptitle("Whole-furnace runs against Yagi & Muchi (1970). Lines: model. Open circles: paper.", fontsize=11)
    fig.savefig(out, dpi=150)


def main():
    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    with ProcessPoolExecutor(4) as ex:
        runs = dict(ex.map(job, [(n, c) for n in (*yg.A_CASES, "D") for c in ("melt", "tuyere")]))

    print("Stage 1  silica at the tuyeres (paper f_Si 0.049 / 0.065 / 0.087, Si 0.25 / 0.33 / 0.43 %)")
    for t1 in (1822, 1872, 1922):
        s = yg.silica(t1)
        print(f"   t1 {t1} K: f_Si {s['fSi'][-1]:.3f}  Si {s['Si'][-1]:.2f} %")
    print("Stage 3  Fig. 3: pig iron and carbon ratio from the top gas (N2, O, C balances)")
    for n in yg.A_CASES:
        b = yg.overall_balance(n)
        print(f"   {n}: Wp {b['Wp'] / 1e3:.1f} ({b['Wp_paper'] / 1e3:.1f}) t/hr  Cr {b['Cr']:.1f} ({b['Cr_paper']:.1f}) kg/t")
    print("Stage 4  Table 1:", ", ".join(f"Eq. {r['eq']} {r['hp']:.0f} ({r['paper']})" for r in yg.table1()))
    for pr_, lab in ((True, "actual pressure"), (False, "1 atm")):
        print(f"Stage 6  R1 on the paper's profiles, {lab}: mean |error| {yg.r1_on_paper_profiles(pr_)['mae']:.2f} kgmol/m3 hr")
    print("Furnace runs")
    for (n, c), p in runs.items():
        t = p.meta
        print(f"   {n:11s} {c:7s} T0 {t['T0_used']:.0f} K, melting {t['z_melt'] or float('nan'):.1f} m, "
              f"gas at {p.z[-1]:.1f} m {p['T'][-1]:.0f} K, {t['status']}")
    rows = yg.summary(runs)
    with open(out / "yagi1970_errors.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, rows[0].keys())
        w.writeheader()
        w.writerows({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()} for r in rows)
    for r in rows:
        print(f"   {r['case']:11s} {r['closure']:7s} {r['figure']} {r['variable']:3s} mean |error| {r['mae']:.3g}"
              f"  (z <= 18 m: {r['mae_shaft']:.3g})  range {r['range']:.3g}")
    stages_figure(runs, out / "yagi1970_stages.png")
    furnace_figure(runs, out / "yagi1970_furnace.png")


if __name__ == "__main__":
    main()
