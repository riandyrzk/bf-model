"""Sinter, lump ore and pellet as separate ores with their own analysis, size, porosity and reducibility.

Muchi (1967) has one ore: one analysis, one size, one rate. Here each ore keeps its own degree of reduction on the way down,
with Eqs. (6) and (48) and its own size, porosity and rate constant. The gas, the temperatures and the melting point are shared.

How fast an ore reacts follows from its reducibility index RI: a single particle is calculated with Eq. (6) under the conditions of the
laboratory test, and one factor on k1 is chosen so that the calculated reduction after the test equals the RI (``rate_factor``).
The same factor is used for H2 (k5). Data and sources: data/ores.yaml; assumptions: README list 3i.
"""
from __future__ import annotations

import math
from functools import lru_cache

from . import kinetics as kn
from . import properties as pr
from .config import DATA_DIR, deep_merge, load_yaml
from .massbalance import frac

ORES = ("sinter", "lump_ore", "pellet")
RHO_HEMATITE = 5240.0       # kg/m3, as in reaction_checks.py
FACTOR_RANGE = (0.02, 50.0)


def ore_data() -> dict:
    """data/ores.yaml: {ore: composition, RI, porosity, size, bulk} and the conditions of the test."""
    return load_yaml(DATA_DIR / "ores.yaml")


def initial_reduction(comp: dict) -> float:
    """Reduction degree that corresponds to the FeO in the ore (all Fe as Fe2O3 = 0)."""
    return comp.get("FeO", 0.0) * frac("FeO", "Fe") / comp["TFe"] / 3.0


@lru_cache(maxsize=256)
def _reducibility(TFe: float, fs0: float, porosity: float, factor: float, steps: int = 240) -> float:
    kin, q = load_yaml(DATA_DIR / "kinetics.yaml"), ore_data()["test"]
    d = q["size"]
    rho = 1.2507 * (1 - q["CO"]) + 1.2507 * q["CO"]                      # N2 and CO have the same density, Eq. (75)
    G = rho * q["flow"] * 0.06 / (math.pi * q["tube"] ** 2 / 4)
    env = dict(dp=d, N_ore=1.0, phi_ore=1.0, **pore_terms(porosity), k_factor=factor)
    # oxygen of one particle [kgmol]; the gangue dilutes the hematite
    nO = 3.0 * math.pi * d ** 3 / 6 * RHO_HEMATITE * (1 - porosity) * TFe / frac("Fe2O3", "Fe") / 159.7

    def rate(f):
        s = kn.LocalState(T=q["T"], t=q["T"], fs=min(f, 1 - 1e-9), fl=0.0, x=q["CO"], y=0.0, w=0.0, v=0.0, p=pr.P_STD, rho=rho, G=G)
        return kn.rate_R1(s, env, kin, {}) / nO
    f, h = fs0, q["minutes"] / 60.0 / steps
    for _ in range(steps):
        a = rate(f)
        b = rate(min(f + h * a / 2, 1.0))
        f = min(f + h * b, 1.0)
    return f


def reducibility(comp: dict, porosity: float, factor: float = 1.0) -> float:
    """Reduction degree at the end of the laboratory test, calculated with Eq. (6)."""
    return _reducibility(comp["TFe"], initial_reduction(comp), porosity, factor)


@lru_cache(maxsize=256)
def _factor(TFe: float, fs0: float, porosity: float, RI: float) -> float:
    from scipy.optimize import brentq
    g = lambda q: _reducibility(TFe, fs0, porosity, math.exp(q)) - RI        # noqa: E731
    lo, hi = (math.log(v) for v in FACTOR_RANGE)
    if not g(lo) < 0 < g(hi):
        raise ValueError(f"a reducibility of {100 * RI:.0f} % cannot be reached with an ore porosity of {100 * porosity:.0f} %")
    return math.exp(brentq(g, lo, hi, xtol=1e-4))


def rate_factor(comp: dict, porosity: float, RI: float) -> float:
    """Factor on the rate constant k1 that gives the measured reducibility index RI."""
    return _factor(comp["TFe"], initial_reduction(comp), porosity, RI)


def pore_terms(porosity: float) -> dict:
    """Eqs. (10) and (11): porosity and tortuosity of the reduced layer."""
    return dict(eps_v=0.53 + 0.47 * porosity, xi=0.238 * porosity + 0.04)


def separate(mix: dict | None = None) -> dict:
    """``inputs["materials"]`` for operating.py: the ores of data/ores.yaml, with changes from ``mix`` {ore: {key: value}}."""
    d = ore_data()
    out = {k: deep_merge(d[k], (mix or {}).get(k)) for k in ORES}
    return dict(compositions={k: v["composition"] for k, v in out.items()},
                ores={k: {q: v[q] for q in ("RI", "porosity", "size", "bulk")} for k, v in out.items()})


# --------------------------------------------------------------------- bed of several ores, used by model1d and model2d
def ore_environments(case: dict, env: dict) -> list[dict]:
    """One set of rate parameters per ore of ``burden.ores``; empty for the single ore of Muchi (1967).

    burden.ores: {ore: d [m], N per m3 bed, porosity, k_factor, share of the iron}"""
    ores = case["burden"].get("ores") or {}
    return [{**env, "d_ore": q["d"], "N_ore": q["N"], "k_factor": q["k_factor"], **pore_terms(q["porosity"])} for q in ores.values()]
