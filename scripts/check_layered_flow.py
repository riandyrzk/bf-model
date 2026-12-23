"""Check the layered gas flow of the 2D simulator (gas_flow = "layers") against the finite element model of Yagi et al. (1982).

The simulator treats the sloping layers as one bed that is easier to pass along the layers than across them; the finite element
model (bfmodel/yagi1982.py, validated against the paper) follows every layer. Same furnace, layers, gas and temperature, no
cohesive zone, no reactions.   python scripts/check_layered_flow.py [--refine 3]
"""
from __future__ import annotations

import argparse
import copy
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bfmodel import load_case, yagi1982                              # noqa: E402
from bfmodel import properties as pr                                 # noqa: E402
from bfmodel.model2d import Furnace2D                                # noqa: E402

LEVELS = (28.0, 25.0, 21.0, 16.0, 12.0)      # height above the hearth bottom [m]
RINGS = 5


def simulator_flow(cfg: dict, ore: float, coke: float):
    """Gas flow of the simulator in the furnace of the paper: (furnace, level of the bed top, upward flux [kg/m2 s], pressure [Pa])."""
    o, lay, prof = cfg["operation"], cfg["layers"], np.array(cfg["furnace"]["profile"], float)
    top = cfg["furnace"]["z_centre"] + 2 / 3 * prof[-1, 1] * math.tan(math.radians(ore))        # mean level of the sloping surface
    zz = np.r_[top, [z for z in prof[::-1, 0] if 5.88 < z < top], 5.88]                          # 5.88 m: top of the raceway
    case, kin = load_case("A")
    case = copy.deepcopy(case)
    case["geometry"] = {"profile": {"z": (top - zz).tolist(), "D": (2 * np.interp(zz, *prof.T)).tolist()}}
    m = cfg["meshes"]["fig2"]
    case["charge"] = {"materials": {"ore": {"vol": m["V_ore"]}, "coke": {"vol": m["V_coke"]}}}
    a = cfg["angles"]
    f = Furnace2D(case, kin, dict(nr=2 * RINGS, gas_flow="layers", raceway_depth=1.35))
    f.s["layer_angles"] = {"ore": ore, "coke": coke}
    share = m["V_ore"] / (m["V_ore"] + m["V_coke"])
    f._lay = {**f._lay, "relax": 1.0, "void_ore": lay["ore"]["void"], "void_coke": lay["coke"]["void"],      # as in the paper
              "phi_ore": lay["ore"]["phi"], "phi_coke": lay["coke"]["phi"], "f_equal": (top - a["z_equal"]) / f.geo.H, "f_flat": (top - a["z_flat"]) / f.geo.H}
    f._lay_d = (lay["ore"]["d"], lay["coke"]["d"], share * f._ore_share_from_angles(share))
    shape = (f.nz, f.nr)
    st = {k: np.zeros(shape) for k in ("y", "w", "v", "t", "Nr")}
    z_in = np.mean(m["raceway"]["z"])
    st["T"] = np.repeat((o["T_top"] + (o["T_gas_in"] - o["T_top"]) * np.clip(f.zc / (top - z_in), 0, 1))[:, None], f.nr, 1)
    st["p"] = np.full(shape, 1.2 * o["P_top"] / 9.80665)
    f.p_top = o["P_top"] / 9.80665
    rho = float(pr.gas_density_std(0.0, 0.0, 0.0))
    f.gas_in["F"] = cfg["gas"]["W"] * 3600 / rho
    st["Nz"] = np.repeat((f.gas_in["F"] / (math.pi * f.Rc ** 2))[:, None], f.nr, 1)
    for _ in range(60):
        p, _, flows = f._flow(st, np.zeros(shape))
        for k, v in zip(("p", "Nz", "Nr"), (p, *f._cell_flux(flows))):
            st[k] = 0.5 * (st[k] + v)
    return f, top, rho * st["Nz"] / 3600, st["p"] * 9.80665


def compare(ore: float = 35.0, coke: float = 30.0, refine: int = 1) -> list[dict]:
    """Ring means at each level: gas flow [kg/m2 s] and pressure [kPa] of both models."""
    cfg = yagi1982.config()
    fem = yagi1982.solve("3", refine, {"angles": {**cfg["angles"], "ore": ore, "coke": coke}})
    f, top, G, P = simulator_flow(cfg, ore, coke)
    m, rows = fem.mesh, []
    Pe = fem.P[m.tri].mean(1)
    for z in LEVELS:
        e, i = np.abs(m.zc - z) < 1.2, np.abs(top - f.zc - z) < 1.2
        ring = np.minimum((m.rc[e] / np.interp(m.zc[e], *np.array(cfg["furnace"]["profile"]).T) * RINGS).astype(int), RINGS - 1)
        mean = lambda q: np.array([np.average(q[e][ring == k], weights=m.vol[e][ring == k]) for k in range(RINGS)])    # noqa: E731
        own = lambda q: q[i].mean(0).reshape(RINGS, 2).mean(1)                                                         # noqa: E731
        rows.append(dict(z=z, G_fem=mean(fem.G[:, 1]), G=own(G), P_fem=mean(Pe) / 1e3, P=own(P) / 1e3))
    return rows


def errors(rows: list[dict]) -> dict[str, float]:
    """RMSE / mean [%]; pressure: RMSE / mean drop from the top."""
    a = {k: np.concatenate([r[k] for r in rows]) for k in ("G_fem", "G", "P_fem", "P")}
    rms = lambda x: float(np.sqrt(np.mean(x ** 2)))                                                                    # noqa: E731
    return {"gas flow": 100 * rms(a["G"] - a["G_fem"]) / a["G_fem"].mean(),
            "pressure": 100 * rms(a["P"] - a["P_fem"]) / (a["P_fem"] - 167.0).mean()}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--refine", type=int, default=3)
    n = ap.parse_args().refine
    for angles in ((35.0, 30.0), (30.0, 30.0), (0.01, 0.01)):
        rows = compare(*angles, refine=n)
        print(f"ore {angles[0]:.0f} deg, coke {angles[1]:.0f} deg: " + ", ".join(f"{k} {v:.1f} %" for k, v in errors(rows).items()))
        for r in rows:
            print(f"  z {r['z']:4.0f} m  gas flow, axis to wall: every layer {np.round(r['G_fem'], 2)}  simulator {np.round(r['G'], 2)}")
