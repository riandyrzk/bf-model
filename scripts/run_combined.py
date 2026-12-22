"""Combined multi-panel figure (layout of Spirin, Yaroshenko & Lavrov 2016, Fig. 5) from the 1D model.

    python scripts/run_combined.py            # furnaces A and D: PNG + CSV in results/
    python scripts/run_combined.py A
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import pandas as pd  # noqa: E402

from bfmodel import simulate  # noqa: E402
from bfmodel.combined import derive, plot, thermal_boundary  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("furnaces", nargs="*", default=["A", "D"])
    ap.add_argument("--dz", type=float, default=None)
    ap.add_argument("--out", default=str(ROOT / "results"))
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    for f in a.furnaces:
        prof = simulate(f, dz=a.dz)
        d = derive(prof)
        plot(prof, out / f"combined_{f}.png")
        pd.DataFrame(d).round(5).to_csv(out / f"combined_{f}.csv", index=False)
        zb = thermal_boundary(prof)
        print(f"{prof.meta['name']}: thermal-zone boundary {'not reached' if zb is None else f'{zb:.2f} m'}, "
              f"m {d['m'].min():.2f}-{d['m'].max():.2f}, max solid - gas "
              f"{(d['tm'] - d['tg']).max():.1f} K, coke carbon gasified {d['qg'][-1]:.2f} kg/s")
    print(f"written to {out}")


if __name__ == "__main__":
    main()
