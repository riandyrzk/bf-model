"""Run the 2D model for one furnace: CSV (one row per cell), PNG maps and profiles, validation.

    python scripts/run_case_2d.py A
    python scripts/run_case_2d.py D --nr 12 --dz 0.1
    python scripts/run_case_2d.py A --ore-profile 0,0.25,0.5,1 0.3,0.8,1.1,1.1   # less ore in the centre
    python scripts/run_case_2d.py A --geo Lt=1.5 Ls=20 Db=10.5     # other geometry
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import matplotlib  # noqa: E402

matplotlib.use("Agg")

from bfmodel import simulate, simulate2d  # noqa: E402
from bfmodel.plot2d import plot_maps, plot_profiles, plot_zones  # noqa: E402
from bfmodel.zones2d import zones  # noqa: E402
from bfmodel.validation import compare  # noqa: E402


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
    ap.add_argument("--nr", type=int, default=None, help="radial columns")
    ap.add_argument("--dz", type=float, default=None, help="row height [m]")
    ap.add_argument("--ore-profile", nargs=2, metavar=("R", "REL"), default=None,
                    help="r/R points and relative ore share, comma separated")
    ap.add_argument("--out", default=str(ROOT / "results"))
    ap.add_argument("--quiet", action="store_true")
    ap.add_argument("--geo", nargs="*", metavar="KEY=VALUE",
                    help="change the geometry: D0 Lt Ls Db Lb Lbosh D1 Lh Lt_above [m], or profile=z:D,z:D,...")
    a = ap.parse_args()
    settings = {}
    if a.nr:
        settings["nr"] = a.nr
    if a.dz:
        settings["dz"] = a.dz
    if a.ore_profile:
        settings["ore_profile"] = {"r": [float(v) for v in a.ore_profile[0].split(",")],
                                   "rel": [float(v) for v in a.ore_profile[1].split(",")]}
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ov = geometry_overrides(a.geo)
    f = simulate2d(a.furnace, ov, settings=settings, verbose=not a.quiet)
    p1 = simulate(a.furnace, ov, dz=0.02, tol=1e-5)
    tag = f"{a.furnace}_2d"
    f.to_csv(out / f"field_{tag}.csv")
    plot_maps(f, out / f"maps_{tag}.png")
    plot_profiles(f, a.furnace, p1, out / f"profiles_{tag}.png")
    plot_zones(f, out / f"zones_{tag}.png")
    m, tg = f.meta, f.meta["top_gas"]
    print(f"{m['name']}: {'converged' if m['converged'] else 'NOT converged'} in {m['iterations']} iterations "
          f"({m['seconds']:.0f} s), {m['nz']} x {m['nr']} cells")
    print(f"  top gas: T0 {tg['T']:.0f} K, CO {tg['x']:.3f}, CO2 {tg['y']:.3f}, H2 {tg['w']:.3f}, "
          f"F0 {tg['F']:.0f} Nm3/hr;  pressure at tuyeres {m['p_bottom'] * 1e-4:.2f} kg/cm2 abs")
    zz = zones(f)
    print(f"  degree of direct reduction rd {zz['rd']:.2f}; volume shares: "
          + ", ".join(f"{k} {100 * v:.0f}%" for k, v in zz["volume_share"].items()))
    print("  cross-section mean vs paper (1D in brackets):")
    e1 = {r["variable"]: r["mae"] for r in compare(p1, a.furnace)}
    for r in compare(f.mean_profile(), a.furnace):
        print(f"    {r['variable']:>3}: MAE {r['mae']:.4g}  ({e1.get(r['variable'], float('nan')):.4g})")
    print(f"written to {out}")


if __name__ == "__main__":
    main()
