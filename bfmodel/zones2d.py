"""Zones of the blast furnace from a 2D solution: indirect / direct reduction, cohesive zone.

Classification by the local solid temperature t (each cell):
  lumpy zone, indirect reduction   t <  t_solution_loss   (CO2 survives: R1, R5 by gas)
  lumpy zone, direct reduction     t_solution_loss <= t < t_soft  (coke gasifies CO2/H2O: R2, R6)
  cohesive zone                    t_soft <= t < t_melt   (ore softens and melts)
  dripping zone                    t >= t_melt            (molten FeO + coke: R3)

t_soft = 1473 K and t_melt = 1673 K: Yu, Li, Xu, Shen, Powder Technol. 407 (2022) 117646 label the
cohesive zone by the solid temperatures 1473-1673 K; 1673 K is also Muchi's (1967) melting point.

Local split of the oxygen removed from the ore, R1 + R3 + R5 [kgmol O/m3 hr]:
  direct  = R3 + min(R1 + R5, max(R2 + R6 - R4, 0))   (CO2/H2O from reduction regasified by coke:
            FeO + C -> Fe + CO overall; CO2 from limestone (R4) is not ore oxygen)
  indirect = R1 + R5 - that share.
Furnace-wide degree of direct reduction rd = sum(V direct) / sum(V (R1 + R3 + R5)).
"""
from __future__ import annotations

import numpy as np

T_SOFT = 1473.0   # K, Yu et al. (2022)
T_MELT = 1673.0   # K, Yu et al. (2022); Muchi (1967) melting point

ZONE_NAMES = ["Lumpy zone: indirect reduction", "Lumpy zone: direct reduction (solution loss)",
              "Cohesive zone", "Dripping zone (melt)"]


def reduction_split(f) -> tuple[np.ndarray, np.ndarray]:
    """(indirect, direct) oxygen removal rate per cell [kgmol O / m3 hr]."""
    ind_gas = f["R1"] + f["R5"]
    regas = np.minimum(ind_gas, np.maximum(f["R2"] + f["R6"] - f["R4"], 0.0))
    return ind_gas - regas, f["R3"] + regas


def zones(f, t_soft: float = T_SOFT, t_melt: float | None = None, t_sl: float | None = None) -> dict:
    t_melt = T_MELT if t_melt is None else t_melt
    t_sl = float(f.meta.get("settings", {}).get("t_solution_loss", 1273.0)) if t_sl is None else t_sl
    t = f["t"]
    code = np.select([t < t_sl, t < t_soft, t < t_melt], [0, 1, 2], 3).astype(float)
    ind, dr = reduction_split(f)
    V = f.data.get("V")
    out = dict(code=code, indirect=ind, direct=dr, t_soft=t_soft, t_melt=t_melt, t_sl=t_sl)
    if V is not None:
        tot = float(np.sum(V * (ind + dr)))
        out["rd"] = float(np.sum(V * dr)) / tot if tot > 0 else float("nan")
        out["volume_share"] = {ZONE_NAMES[k]: float(np.sum(V[code == k]) / np.sum(V)) for k in range(4)}
    return out


def boundary_depth(f, temp: float) -> np.ndarray:
    """Depth z [m] where the solid temperature first reaches temp, for each radial column (NaN if never)."""
    t = f["t"]
    z = np.full(t.shape[1], np.nan)
    for j in range(t.shape[1]):
        col = t[:, j]
        k = np.nonzero(col >= temp)[0]
        if len(k) == 0:
            continue
        i = k[0]
        if i == 0:
            z[j] = f.z[0]
        else:
            z[j] = np.interp(temp, [col[i - 1], col[i]], [f.z[i - 1], f.z[i]])
    return z
