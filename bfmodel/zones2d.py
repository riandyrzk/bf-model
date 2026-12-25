"""Zones of the blast furnace from a 2D solution: indirect / direct reduction, cohesive zone.

Classification by the local solid temperature t (each cell):
  lumpy zone, indirect reduction   t < t_mix               (R1, R5 by gas)
  lumpy zone, mixed                t_mix <= t < t_direct   (gas and carbon side by side: coke gasifies part of the CO2/H2O, R2, R6)
  lumpy zone, direct reduction     t_direct <= t < t_soft  (coke gasifies nearly all CO2/H2O)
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
t_mix and t_direct are not set but calculated (`reduction_limits`): the solid temperatures where the direct share of the oxygen removal
passes 10 % and 90 %. The two shares are ours   # ASSUMED. Check of the start: coke gasification begins at about 950 C in the blast
furnace and above it "the reduction is achieved in part or entirely directly by carbon", Nicolle, Metall. Res. Technol. 120 (2023) 108.
The mixing can go on inside the cohesive zone; there the map shows the cohesive zone.
Furnace-wide degree of direct reduction rd = sum(V direct) / sum(V (R1 + R3 + R5)).
"""
from __future__ import annotations

import numpy as np

T_SOFT = 1473.0   # K, start of the CZ: Dong et al. (2010); Yu et al. (2022)
T_MELT = 1673.0   # K, end of the CZ: Dong et al. (2010); Yu et al. (2022); Muchi (1967) melting point
MIXED = (0.1, 0.9)   # share of direct reduction at the start and at the end of the mixed zone   # ASSUMED

SH_LIMITS = (0.5, 0.7)   # Sh* limits softening / softening+melting / molten, Dong et al. (2010)

ZONE_NAMES = ["Lumpy zone: indirect reduction", "Lumpy zone: mixed (indirect + direct)", "Lumpy zone: direct reduction (solution loss)",
              "Cohesive zone: softening", "Cohesive zone: softening + melting", "Cohesive zone: molten",
              "Dripping zone (melt)"]
ZONE_COLORS = ["#9ecae1", "#c7e9c0", "#74c476", "#fdae61", "#e34a33", "#b30000", "#4d0000"]
COHESIVE = (3, 4, 5)


def reduction_limits(f) -> tuple[float, float]:
    """(start of the mixed zone, start of direct reduction): solid temperatures [K], calculated from the result.

    The oxygen removed from the ore is added up over the whole furnace in steps of 25 K of the solid temperature. The mixed zone starts
    where carbon takes MIXED[0] of it and ends where carbon takes MIXED[1], for good (a later fall below the share does not count).
    inf: never reached."""
    ind, dr = reduction_split(f)
    V, edges, w = f["V"], np.arange(700.0, 2000.0, 25.0), 25.0
    k = np.digitize(f["t"].ravel(), edges)
    total = np.bincount(k, (V * (ind + dr)).ravel(), len(edges) + 1)
    direct = np.bincount(k, (V * dr).ravel(), len(edges) + 1)
    ok = total > 1e-3 * total.sum()                       # steps where almost nothing is reduced say nothing about the kind
    if not ok.any():
        return float("inf"), float("inf")
    mid = np.r_[edges - w / 2, edges[-1] + w / 2][ok]
    share = np.minimum.accumulate((direct[ok] / total[ok])[::-1])[::-1]

    def start(level):
        n = np.nonzero(share >= level)[0]
        if len(n) == 0:
            return float("inf")
        n = n[0]
        return float(mid[0] if n == 0 else np.interp(level, share[n - 1:n + 1], mid[n - 1:n + 1]))
    return start(MIXED[0]), start(MIXED[1])


def classify(t, t_mix: float, t_direct: float, t_soft: float = None, t_melt: float = None):
    """Zone code (index into ZONE_NAMES) from the solid temperature; NaN stays NaN."""
    t_soft = T_SOFT if t_soft is None else t_soft
    t_melt = T_MELT if t_melt is None else t_melt
    t = np.asarray(t, dtype=float)
    sh = (t - t_soft) / max(t_melt - t_soft, 1e-9)
    code = np.select([(t < t_mix) & (t < t_soft), (t < t_direct) & (t < t_soft), t < t_soft, sh <= SH_LIMITS[0], sh <= SH_LIMITS[1], t < t_melt],
                     [0, 1, 2, 3, 4, 5], 6).astype(float)
    return np.where(np.isnan(t), np.nan, code)


def reduction_split(f) -> tuple[np.ndarray, np.ndarray]:
    """(indirect, direct) oxygen removal rate per cell [kgmol O / m3 hr]."""
    ind_gas = f["R1"] + f["R5"]
    regas = np.minimum(ind_gas, np.maximum(f["R2"] + f["R6"] - f["R4"], 0.0))
    return ind_gas - regas, f["R3"] + regas


def zones(f, t_soft: float = T_SOFT, t_melt: float | None = None) -> dict:
    t_melt = T_MELT if t_melt is None else t_melt
    t_mix, t_direct = reduction_limits(f)
    t = f["t"]
    code = classify(t, t_mix, t_direct, t_soft, t_melt)
    ind, dr = reduction_split(f)
    V = f.data.get("V")
    out = dict(code=code, indirect=ind, direct=dr, t_soft=t_soft, t_melt=t_melt, t_mix=t_mix, t_direct=t_direct)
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
