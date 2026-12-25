"""Gas flow of a 2D result: velocity, streamlines, raceway and deadman, for the drawings and for the check against Shen et al. (2015).

Nothing here changes the calculation; it only reads the flow field the 2D model has solved (Ergun equation and conservation of the gas).

* Velocity: Nz, Nr [Nm3/m2 h] at the local temperature and pressure give the velocity over the empty cross-section; divided by the void of the bed
  it is the velocity between the particles. Shen et al. (2015) show the second one in Fig. 9(b): their colours carry their own gas volume at a void
  of about 0.43 (`shen2015.gas_speed_error`).
* Streamlines: each line keeps the same share of the gas on its inner side at every height. They are drawn at equal distances along the radius at
  the stock line (chosen by yann, Dec 26, 2026), so their spacing there says nothing about the amount of gas: the ring near the wall is larger and
  carries more. Gas set free on the way (coke gasification, direct reduction, limestone) counts in the shares of its height.
* Raceway: the ring through which the model lets the gas in (`raceway_depth`). Deadman: calculated with burden_flow = "potential" only.
"""
from __future__ import annotations

import numpy as np

from . import properties as pr


def velocity(f, between_particles: bool = True) -> tuple[np.ndarray, np.ndarray]:
    """(upward, outward) gas velocity [m/s] in every cell."""
    k = f["T"] / pr.T_STD * pr.P_STD / f["p"] / 3600.0
    if between_particles:
        k = k / f["void"]
    return f["Nz"] * k, f["Nr"] * k


def speed(f, between_particles: bool = True) -> np.ndarray:
    return np.hypot(*velocity(f, between_particles))


def raceway_edge(f) -> float | None:
    """r/R at the inner end of the raceway at the tuyeres; None where the gas enters over the whole section."""
    depth = f.meta["settings"].get("raceway_depth")
    return None if not depth else max(0.0, 1.0 - float(depth) / float(f.R[-1]))


def streamlines(f, n: int = 8) -> tuple[np.ndarray, np.ndarray]:
    """(depths z, r/R of the n lines at these depths (len(z), n)) between the axis and the wall, from the stock line to the tuyeres."""
    edge = np.linspace(0.0, 1.0, len(f.xi) + 1)
    flow = np.maximum(f["Nz"], 0.0) * f.area_frac
    share = np.c_[np.zeros(len(f.z)), np.cumsum(flow, axis=1)]
    share /= share[:, -1:]
    level = np.interp(((np.arange(n) + 0.5) / n) ** 2, edge ** 2, share[0])         # lines evenly over the radius at the top
    # between the cell edges the gas is even over the area, so r^2 is linear in the share
    q = np.array([np.sqrt(np.interp(level, s, edge ** 2)) for s in share])
    inner = raceway_edge(f)
    bottom = q[-1] if inner is None else np.sqrt(inner ** 2 + level * (1.0 - inner ** 2))
    return np.r_[0.0, f.z, float(f.meta["H"])], np.vstack([q[:1], q, bottom])


def deadman_top(f) -> np.ndarray | None:
    """Depth of the top of the deadman in each column [m] (NaN: none there); None where it is not calculated."""
    if "deadman" not in f.data or not np.any(f["deadman"] > 0):
        return None
    d = f["deadman"] > 0
    return np.where(d.any(axis=0), f.z[np.argmax(d, axis=0)] - 0.5 * float(f.meta["dz"]), np.nan)


def slices(f, z) -> np.ndarray:
    """Speed between the particles [m/s] at depths z and the column centres: (len(z), nr)."""
    v = speed(f)
    return np.array([np.interp(z, f.z, v[:, j]) for j in range(v.shape[1])]).T
