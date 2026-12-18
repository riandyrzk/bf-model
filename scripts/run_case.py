"""Run one furnace case from the command line, save CSV + PNG and print the validation.

    python scripts/run_case.py A
    python scripts/run_case.py D --closure fixed_T0 --dz 0.02
    python scripts/run_case.py A --geo Lt=1.5 Ls=20 Db=10.5     # other geometry
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from bfmodel import simulate  # noqa: E402
from bfmodel.validation import compare, load_paper_points  # noqa: E402


def plot(prof, furnace, path, ncols=6):
    paper = load_paper_points(furnace)
    panels = [
        ("Temperature [K]", [("T", "gas T"), ("t", "solid t")], 1.0),
        ("Conversion [-]", [("fs", "f_s"), ("fl", "f_l")], 1.0),
        ("CO, CO2 [-]", [("x", "CO x"), ("y", "CO2 y")], 1.0),
        ("H2, H2O [-]", [("w", "H2 w"), ("v", "H2O v")], 1.0),
        ("Pressure [kg/cm2]", [("p", "p")], 1e-4),
        ("Rates [kgmol/m3 hr]", [("R1", "R1"), ("R2", "R2"), ("R3", "R3"), ("R4", "R4"), ("R5", "R5"),
                                 ("R6", "R6")], 1.0),
    ]
    nr = (len(panels) + ncols - 1) // ncols
    fig, axes = plt.subplots(nr, ncols, figsize=(3.7 * ncols, 6.5 * nr), sharey=True, squeeze=False)
    axes = axes.flat
    for ax, (title, series, s) in zip(axes, panels):
        for i, (k, lab) in enumerate(series):
            ln, = ax.plot(prof[k] * s, prof.z, label=lab)
            if k in paper:
                zp, vp = paper[k]
                ax.plot(vp * s, zp, "o", mfc="none", color=ln.get_color(), label=f"{lab} paper")
        ax.set_title(title)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=8)
    axes[0].invert_yaxis()
    for i in range(0, len(panels), ncols):
        axes[i].set_ylabel("z below stock line [m]")
    fig.suptitle(f"{prof.meta['name']}  |  closure={prof.meta['closure']}  T0={prof.meta['T0_used']:.1f} K")
    fig.tight_layout()
    fig.savefig(path, dpi=110)


def geometry_overrides(items):
    """--geo D0=7.0 Lt=1.5 ...  or  --geo profile=0:6.7,1.5:6.7,20:10.6,22.5:10.6,26:9.2  (z:D pairs)"""
    out = {}
    for it in items or []:
        k, v = it.split("=", 1)
        if k == "profile":
            pts = [p.split(":") for p in v.split(",")]
            out["profile"] = {"z": [float(a) for a, _ in pts], "D": [float(b) for _, b in pts]}
        else:
            out[k] = float(v)
    if out and "profile" not in out:
        out["profile"] = None
    return {"geometry": out} if out else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("furnace", nargs="?", default="A")
    ap.add_argument("--closure", default=None, choices=["shoot_T0", "fixed_T0"])
    ap.add_argument("--dz", type=float, default=None)
    ap.add_argument("--out", default=str(ROOT / "results"))
    ap.add_argument("--geo", nargs="*", metavar="KEY=VALUE",
                    help="change the geometry: D0 Lt Ls Db Lb Lbosh D1 Lh Lt_above [m], or profile=z:D,z:D,...")
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    prof = simulate(a.furnace, geometry_overrides(a.geo), closure=a.closure, dz=a.dz)
    tag = f"{a.furnace}_{prof.meta['closure']}"
    prof.to_csv(out / f"profile_{tag}.csv")
    plot(prof, a.furnace, out / f"profile_{tag}.png")
    print(f"{prof.meta['name']}: status={prof.meta['status']}, T0={prof.meta['T0_used']:.1f} K, "
          f"T(tuyere)={prof['T'][-1]:.0f} K, fs={prof['fs'][-1]:.3f}, melting at z={prof.meta['z_melt']}")
    for r in compare(prof, a.furnace):
        print(f"  {r['variable']:>3}: n={r['n']:2d}  MAE={r['mae']:.4g}  max={r['max_abs']:.4g}")
    print(f"written to {out}")


if __name__ == "__main__":
    main()
