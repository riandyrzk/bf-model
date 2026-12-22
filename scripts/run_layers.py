"""Layer view (ore: sinter, lump ore, pellet; coke) as a self-contained HTML page.

    python scripts/run_layers.py A                         # Table 1 materials, 1D temperatures
    python scripts/run_layers.py A --mix 70,0,30           # sinter, lump ore, pellet in the ore volume (drawing only)
    python scripts/run_layers.py A --2d --ore-profile 0,0.5,1 0.4,1.1,1.1
Open results/layers_<furnace>.html in a browser. Display only: the model equations do not use layers.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from bfmodel import load_case, simulate, simulate2d  # noqa: E402
from bfmodel.layers import ORES, build_html, payload  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("furnace", nargs="?", default="A")
    ap.add_argument("--mix", default=None, help="shares sinter,lump ore,pellet, e.g. 70,0,30")
    ap.add_argument("--2d", dest="two_d", action="store_true", help="temperatures from the 2D model")
    ap.add_argument("--ore-profile", nargs=2, metavar=("R", "REL"), default=None, help="with --2d: radial ore share")
    ap.add_argument("--out", default=None, help="HTML file (default results/layers_<furnace>.html)")
    a = ap.parse_args()
    floats = lambda s: [float(v) for v in s.split(",")]  # noqa: E731
    mix = None
    if a.mix:
        v = floats(a.mix)
        if len(v) != len(ORES):
            ap.error("--mix needs three numbers: sinter,lump ore,pellet")
        mix = dict(zip(ORES, v))
    if a.ore_profile and not a.two_d:
        ap.error("--ore-profile needs --2d")
    if a.two_d:
        s = {"ore_profile": {"r": floats(a.ore_profile[0]), "rel": floats(a.ore_profile[1])}} if a.ore_profile else None
        res = simulate2d(a.furnace, settings=s)
    else:
        res = simulate(a.furnace, dz=0.02, tol=1e-5)
    data = payload(load_case(a.furnace)[0], res, mix)
    out = Path(a.out) if a.out else ROOT / "results" / f"layers_{a.furnace}.html"
    out.write_text(build_html(data), encoding="utf-8")
    c = data["charge"]
    print(f"{data['name']}: one charge {c['v_charge']:.2f} m3; at the stock line coke {100 * c['h_coke']:.0f} cm, "
          f"ore {100 * c['h_ore']:.0f} cm; written to {out}")


if __name__ == "__main__":
    main()
