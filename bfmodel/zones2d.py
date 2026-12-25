"""Zones of the blast furnace from a 2D solution: indirect / direct reduction, cohesive zone.

Classification by the local solid temperature t (each cell):
  lumpy zone, indirect reduction   t <  t_solution_loss   (CO2 survives: R1, R5 by gas)
  lumpy zone, direct reduction     t_solution_loss <= t < t_soft  (coke gasifies CO2/H2O: R2, R6)
  cohesive zone                    t_soft <= t < t_melt   (ore softens and melts; 3 sub-zones, below)
  dripping zone                    t >= t_melt            (molten FeO + coke: R3)

Cohesive zone (CZ), after Dong, Yu, Chew et al., "Modeling of blast furnace with layered cohesive
zone", Metall. Mater. Trans. B 41 (2010) 330-349: "the CZ was defined to start and finish within the
temperature range 1473-1673 K"; the same window is used by Yu, Li, Xu, Shen, Powder Technol. 407
(2022) 117646. 1673 K is also Muchi's (1967) melting point. Inside the CZ, Dong et al. use the
normalised shrinkage ratio Sh* (linear in temperature, their Fig. 9a; here ASSUMED to run from 0 at
1473 K to 1 at 1673 K, since the paper gives no equation), Sh* = (t - 1473)/(1673 - 1473):
  softening              0   < Sh* <= 0.5
  softening and melting  0.5 < Sh* <= 0.7
  molten                 0.7 < Sh* <= 1.0

Local split of the oxygen removed from the ore, R1 + R3 + R5 [kgmol O/m3 hr]:
  direct  = R3 + min(R1 + R5, max(R2 + R6 - R4, 0))   (CO2/H2O from reduction regasified by coke:
            FeO + C -> Fe + CO overall; CO2 from limestone (R4) is not ore oxygen)
  indirect = R1 + R5 - that share.
Furnace-wide degree of direct reduction rd = sum(V direct) / sum(V (R1 + R3 + R5)).
"""
from __future__ import annotations

import numpy as np

T_SOFT = 1473.0   # K, start of the CZ: Dong et al. (2010); Yu et al. (2022)
T_MELT = 1673.0   # K, end of the CZ: Dong et al. (2010); Yu et al. (2022); Muchi (1967) melting point
T_SOLUTION_LOSS = 1273.0   # K, boundary of the two lumpy zones when the model has no switch: the value of the simulator   # ASSUMED

SH_LIMITS = (0.5, 0.7)   # Sh* limits softening / softening+melting / molten, Dong et al. (2010)

ZONE_NAMES = ["Lumpy zone: indirect reduction", "Lumpy zone: direct reduction (solution loss)",
              "Cohesive zone: softening", "Cohesive zone: softening + melting", "Cohesive zone: molten",
              "Dripping zone (melt)"]
ZONE_COLORS = ["#9ecae1", "#c7e9c0", "#fdae61", "#e34a33", "#b30000", "#4d0000"]
COHESIVE = (2, 3, 4)


def solution_loss_start(f) -> float:
    """Solid temperature [K] that separates the two lumpy zones in the drawings.

    It is the model's own switch `t_solution_loss`. With the equations of Shen et al. (2015) there is no switch (coke gasification
    follows its rate equation; the setting is then far above any temperature): the zones are drawn with T_SOLUTION_LOSS."""
    t_sl = float(f.meta.get("settings", {}).get("t_solution_loss", T_SOLUTION_LOSS))
    return t_sl if t_sl < T_SOFT else T_SOLUTION_LOSS


def classify(t, t_sl: float, t_soft: float = None, t_melt: float = None):
    """Zone code (index into ZONE_NAMES) from the solid temperature; NaN stays NaN."""
    t_soft = T_SOFT if t_soft is None else t_soft
    t_melt = T_MELT if t_melt is None else t_melt
    t = np.asarray(t, dtype=float)
    sh = (t - t_soft) / max(t_melt - t_soft, 1e-9)
    code = np.select([t < t_sl, t < t_soft, sh <= SH_LIMITS[0], sh <= SH_LIMITS[1], t < t_melt],
                     [0, 1, 2, 3, 4], 5).astype(float)
    return np.where(np.isnan(t), np.nan, code)


def reduction_split(f) -> tuple[np.ndarray, np.ndarray]:
    """(indirect, direct) oxygen removal rate per cell [kgmol O / m3 hr]."""
    ind_gas = f["R1"] + f["R5"]
    regas = np.minimum(ind_gas, np.maximum(f["R2"] + f["R6"] - f["R4"], 0.0))
    return ind_gas - regas, f["R3"] + regas


def zones(f, t_soft: float = T_SOFT, t_melt: float | None = None, t_sl: float | None = None) -> dict:
    t_melt = T_MELT if t_melt is None else t_melt
    t_sl = solution_loss_start(f) if t_sl is None else t_sl
    t = f["t"]
    code = classify(t, t_sl, t_soft, t_melt)
    ind, dr = reduction_split(f)
    V = f.data.get("V")
    out = dict(code=code, indirect=ind, direct=dr, t_soft=t_soft, t_melt=t_melt, t_sl=t_sl)
    if V is not None:
        tot = float(np.sum(V * (ind + dr)))
        out["rd"] = float(np.sum(V * dr)) / tot if tot > 0 else float("nan")
        out["volume_share"] = {ZONE_NAMES[k]: float(np.sum(V[code == k]) / np.sum(V)) for k in range(len(ZONE_NAMES))}
        out["volume_share_cohesive"] = sum(out["volume_share"][ZONE_NAMES[k]] for k in COHESIVE)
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
