"""Gas and solid physical properties (paper Sec. III-2 and Eqs. 7, 74-78, 81)."""
from __future__ import annotations

import math

P_STD = 10332.0        # standard pressure [kgf/m2]
T_STD = 273.0          # standard temperature [K]
GC = 1.27e8            # conversion factor g_c [kg m / kgf hr2]


def gas_density_std(y: float, w: float, v: float) -> float:
    """Eq. (75): density of the gas mixture at standard state [kg/Nm3]."""
    return 1.2507 + 0.7261 * y - 1.1614 * w - 0.4471 * v


def gas_flow(Fb: float, x: float, y: float, w: float, v: float) -> float:
    """Eq. (76): gas volume flow [Nm3/hr] from the N2 balance (Fb in Nm3/min)."""
    return 47.4 * Fb / max(1.0 - x - y - w - v, 1e-6)


def gas_cp(T: float, x: float, y: float, w: float, v: float) -> tuple[float, float]:
    """Eq. (78): specific heat C [kcal/kg K] and dC/dT."""
    S1 = 6.50 + 0.60 * x + 4.00 * y + 0.12 * w + 0.66 * v
    S2 = (1.00 + 0.20 * x + 1.40 * y - 0.19 * w + 1.58 * v) * 1e-3
    M = 28.0 + 16.0 * y - 26.0 * w - 10.0 * v
    C = (S1 + S2 * T - 2.00e5 * y / T ** 2) / M
    dC = (S2 + 4.00e5 * y / T ** 3) / M
    return C, dC


def viscosity(T: float) -> float:
    """Viscosity under Eq. (74) [kg/m hr]."""
    return 4.960e-3 * T ** 1.5 / (T + 103.0)


def sherwood(Re: float, Sc: float) -> float:
    """Eq. (7) (and Eq. 81 with Pr for Nusselt)."""
    return 2.0 + 0.55 * math.sqrt(max(Re, 0.0)) * Sc ** (1.0 / 3.0)


def nusselt(Re: float, Pr: float) -> float:
    """Eq. (81) (Ranz)."""
    return 2.0 + 0.60 * math.sqrt(max(Re, 0.0)) * Pr ** (1.0 / 3.0)


def ergun_fk(void: float, Re: float) -> float:
    """Under Eq. (74): f_k = 1.75 + 150 (1-eps)/Re."""
    return 1.75 + 150.0 * (1.0 - void) / max(Re, 1e-9)


def solid_cp(t: float, a: float, b: float) -> tuple[float, float]:
    """Eqs. (79)/(80): Cs = a + b t (t in K as printed), and dCs/dt."""
    return a + b * t, b
