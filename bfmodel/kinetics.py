"""Overall reaction rates R1*..R7* of Muchi (1967), Sec. II.

All rate functions are *local*: they take the local gas/solid state and the
local transport environment and return kgmol / m3(bed) / hr. Nothing here knows
about the 1D integration, so the same functions can be called cell-by-cell in a
future 2D/3D model.

Reactions (paper numbering):
  R1  (1/3)Fe2O3 + CO = (2/3)Fe + CO2     indirect reduction by CO     Eqs. (1)-(18)
  R2  C + CO2 = 2CO                        solution loss                Eqs. (19)-(28)
  R3  FeO(l) + C = Fe(l) + CO              direct reduction (molten)    Eqs. (29)-(35)
  R4  CaCO3 = CaO + CO2                    limestone decomposition      Eqs. (36)-(46)
  R5  (1/3)Fe2O3 + H2 = (2/3)Fe + H2O      indirect reduction by H2     Eqs. (47)-(54)
  R6  C + H2O = CO + H2                    coke + steam                 Eqs. (55)-(61)
  R7  CO + H2O = CO2 + H2                  water-gas shift (equilibrium) Eqs. (62)-(65)
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from . import properties as pr


@dataclass
class LocalState:
    """Local state at one point (one cell in a future 2D/3D mesh)."""
    T: float      # gas temperature [K]
    t: float      # solid temperature [K]
    fs: float     # fractional reduction of iron ore
    fl: float     # fractional decomposition of limestone
    x: float      # CO
    y: float      # CO2
    w: float      # H2
    v: float      # H2O
    p: float      # pressure [kgf/m2]
    rho: float    # gas density at standard state [kg/Nm3]
    G: float      # gas mass velocity [kg/m2 hr]


def _clip01(f: float, eps: float = 1e-9) -> float:
    return min(max(f, 0.0), 1.0 - eps)


def _conc(frac: float, s: LocalState, opts: dict) -> float:
    """Molar concentration [kgmol/m3] = 273 frac / 22.4 t (paper), optional p/p0."""
    c = 273.0 * frac / (22.4 * s.t)
    if opts.get("pressure_in_concentration"):
        c *= s.p / pr.P_STD
    return c


def _pD(s: LocalState, opts: dict) -> float:
    """Diffusivities are printed at 1 atm; at the actual pressure D ~ 1/P' (option pressure_in_diffusivity,
    Yagi & Muchi, Trans. ISIJ 10 (1970) 392, Eqs. 2-12)."""
    return pr.P_STD / s.p if opts.get("pressure_in_diffusivity") else 1.0


def _film_coeff(d: float, D: float, s: LocalState) -> float:
    """Gas-film mass transfer coefficient from Eq. (7) [m/hr]."""
    mu = pr.viscosity(s.T)
    rho_act = s.rho * (pr.T_STD / s.T) * (s.p / pr.P_STD)
    Re = d * s.G / mu
    Sc = mu / (rho_act * D)
    return pr.sherwood(Re, Sc) * D / d


def ore_diameter(env: dict) -> float:
    """Diameter of the ore particles in Eqs. (6) and (48); the mean burden diameter dp (Eq. 82, with coke) if none is given."""
    return env.get("d_ore") or env["dp"]


def _eff_factor(m: float) -> float:
    """Eq. (26): E = 3 (m coth m - 1) / m^2."""
    if m < 1e-4:
        return 1.0
    if m > 50.0:
        return 3.0 * (m - 1.0) / m ** 2
    return 3.0 * (m / math.tanh(m) - 1.0) / m ** 2


def _stage(fs: float, kin: dict) -> int:
    st = kin["stages"]
    if fs < st["hem_mag"]:
        return 0
    if fs < st["mag_wus"]:
        return 1
    return 2


# ------------------------------------------------------------------ diffusivities
def D_CO(T: float, kin: dict) -> float:
    c = kin["R1"]["D_CO"]
    n = c["n_low"] if T < c["T_switch"] else c["n_high"]
    return c["a"] * T ** n


def D_CO2(T: float, kin: dict) -> float:
    c = kin["R2"]["D_CO2"]
    return c["a"] * T ** c["n"]


def D_H2(T: float, kin: dict) -> float:
    c = kin["R5"]["D_H2"]
    return c["a"] * T ** c["n"]


def D_H2O(T: float, kin: dict) -> float:
    c = kin["R6"]["D_H2O"]
    return c["a"] * T ** c["n"]


# ------------------------------------------------------------------ equilibria
def K1(t: float, fs: float, kin: dict) -> float:
    table = kin["R1"]["K1_low"] if t < 848.0 else kin["R1"]["K1_high"]
    for row in table:
        if fs < row["fs_max"]:
            return math.exp(row["a"] + row["b"] / t)
    row = table[-1]
    return math.exp(row["a"] + row["b"] / t)


def K4(t: float, kin: dict) -> float:
    c = kin["R4"]["logK4"]
    return 10.0 ** (c["a"] + c["b"] / t)


def K5_k5(t: float, kin: dict) -> tuple[float, float]:
    c = kin["R5"]
    br = c["low"] if t < c["T_switch"] else c["high"]
    R = kin["gas_constant_kcal"]
    k5 = br["k5_A"] * t * math.exp(-br["k5_Ea"] / (R * t))
    K5 = math.exp(br["K5_a"] + br["K5_b"] / t)
    return K5, k5


def K7(T: float, kin: dict) -> float:
    c = kin["R7"]["K7"]
    return math.exp(c["b"] / T + c["a"])


# ------------------------------------------------------------------ rates
def rate_R1(s: LocalState, env: dict, kin: dict, opts: dict) -> float:
    """Eq. (6): indirect reduction by CO (unreacted-core model)."""
    fs = _clip01(s.fs)
    dp, N, phi = ore_diameter(env), env["N_ore"], env["phi_ore"]
    T_gas_D = s.T
    kf = _film_coeff(dp, D_CO(T_gas_D, kin) * _pD(s, opts), s)
    Ds = D_CO(s.t, kin) * _pD(s, opts) * env["eps_v"] * env["xi"]                 # Eq. (9) with t
    k1 = env.get("k_factor", 1.0) * kin["R1"]["k1"]["A"] * math.exp(-kin["R1"]["k1"]["Ea_over_R"] / s.t)  # Eq. (13)
    K = K1(s.t, fs, kin)
    xe = (s.x + s.y) / (1.0 + K)
    res = (1.0 / kf
           + (dp / 2.0) * ((1.0 - fs) ** (-1.0 / 3.0) - 1.0) / Ds
           + 1.0 / ((1.0 - fs) ** (2.0 / 3.0) * k1 * (1.0 + 1.0 / K)))
    # net reduction only: re-oxidation of the burden is not part of the paper's model
    return max(math.pi * dp ** 2 / phi * N * (_conc(s.x, s, opts) - _conc(xe, s, opts)) / res, 0.0)


def rate_R2(s: LocalState, env: dict, kin: dict, opts: dict) -> float:
    """Eq. (23): solution loss C + CO2 = 2CO on coke, with effectiveness factor."""
    dc, Nc, phi, rc = env["dc"], env["N_coke"], env["phi_coke"], env["rho_coke"]
    c = kin["R2"]
    R = kin["gas_constant_kcal"]
    k2 = c["k2"]["A"] * c["k2"].get("multiplier", 1.0) * math.exp(-c["k2"]["Ea"] / (R * s.t))
    kf = _film_coeff(dc, D_CO2(s.T, kin) * _pD(s, opts), s)
    Ds2 = D_CO2(s.t, kin) * _pD(s, opts) * env["eps_c"] * env["xi_c"]             # Eq. (28)
    m = (dc / 2.0) * math.sqrt(rc * k2 / Ds2)                     # Eq. (27)
    Ef = _eff_factor(m)
    res = 1.0 / kf + 6.0 / (dc * rc * Ef * k2) if k2 > 0 else float("inf")
    return math.pi * dc ** 2 / phi * Nc * _conc(max(s.y, 0.0), s, opts) / res


def rate_R3(s: LocalState, env: dict, kin: dict, opts: dict) -> float:
    """Eqs. (31)-(35): direct reduction of molten wustite by coke (2nd order in c_W)."""
    c = kin["R3"]
    R = kin["gas_constant_kcal"]
    k3 = c["k3"]["A"] * math.exp(-c["k3"]["Ea"] / (R * s.t))
    A_V = c["beta_area"] * 6.0 * (1.0 - env["void"]) / (env["phi_coke"] * env["dc"])
    nW = 3.0 * env["FmH"] * max(1.0 - s.fs, 0.0)                  # kgmol FeO / hr
    cW = nW / (env["Ws"] / env["rho_slag"] + 71.85 * nW / env["rho_wustite"])  # Eq. (33)
    return k3 * A_V * cW ** 2


def rate_R4(s: LocalState, env: dict, kin: dict, opts: dict) -> float:
    """Eq. (41): limestone decomposition (irreversible, no recarbonation)."""
    fl = _clip01(s.fl)
    dL, NL, phi = env["dL"], env["N_lime"], env["phi_lime"]
    Rp = kin["gas_constant_atm"]
    R = kin["gas_constant_kcal"]
    c = kin["R4"]
    TD = s.T if s.T < c["D_CO2_T_switch"] else 0.5 * (s.T + s.t)
    kf = _film_coeff(dL, D_CO2(TD, kin) * _pD(s, opts), s)
    Ds4 = D_CO2(s.t, kin) * _pD(s, opts) * env["eps_vL"] * env["xi_L"]           # Eq. (42)
    k4 = c["k4"]["A"] * math.exp(-c["k4"]["Ea"] / (R * s.T))       # Eq. (45), gas T as printed
    K = K4(s.t, kin)
    ce = K / (Rp * s.t)
    cb = _conc(max(s.y, 0.0), s, opts)
    if ce <= cb:
        return 0.0
    res = (1.0 / kf
           + dL * ((1.0 - fl) ** (-1.0 / 3.0) - 1.0) / (2.0 * Ds4)
           + 1.0 / ((1.0 - fl) ** (2.0 / 3.0) * k4 * Rp * s.t / K))
    return math.pi * dL ** 2 / phi * NL * (ce - cb) / res


def rate_R5(s: LocalState, env: dict, kin: dict, opts: dict) -> float:
    """Eq. (48): indirect reduction by H2."""
    fs = _clip01(s.fs)
    dp, N, phi = ore_diameter(env), env["N_ore"], env["phi_ore"]
    kf = _film_coeff(dp, D_H2(s.T, kin) * _pD(s, opts), s)
    Ds = D_H2(s.t, kin) * _pD(s, opts) * env["eps_v"] * env["xi"]                 # Eq. (50)
    K, k5 = K5_k5(s.t, kin)
    k5 *= env.get("k_factor", 1.0)
    we = (s.w + s.v) / (1.0 + K)
    res = (1.0 / kf
           + (dp / 2.0) * ((1.0 - fs) ** (-1.0 / 3.0) - 1.0) / Ds
           + 1.0 / ((1.0 - fs) ** (2.0 / 3.0) * k5 * (1.0 + 1.0 / K)))
    return max(math.pi * dp ** 2 / phi * N * (_conc(s.w, s, opts) - _conc(we, s, opts)) / res, 0.0)


def rate_R6(s: LocalState, env: dict, kin: dict, opts: dict) -> float:
    """Eq. (56): coke + steam (first order, irreversible)."""
    dc, Nc, phi, rc = env["dc"], env["N_coke"], env["phi_coke"], env["rho_coke"]
    c = kin["R6"]
    k6 = c["k6"]["A"] * s.t * math.exp(-c["k6"]["Ea_over_R"] / s.t)  # Eq. (61)
    kf = _film_coeff(dc, D_H2O(s.T, kin) * _pD(s, opts), s)
    Ds6 = c["Ds6_factor"] * D_H2O(s.t, kin) * _pD(s, opts)                        # Eq. (60)
    m = (dc / 2.0) * math.sqrt(rc * k6 / Ds6)                      # Eq. (58)
    Ef = _eff_factor(m)
    res = 1.0 / kf + 6.0 / (dc * rc * Ef * k6)
    return math.pi * dc ** 2 / phi * Nc * _conc(max(s.v, 0.0), s, opts) / res


def rate_R7(s: LocalState, void: float, kin: dict) -> tuple[float, float]:
    """Water-gas shift kinetics, Yagi & Muchi (1970) Eqs. (6)-(7): (forward, backward).

    Net rate R7 = forward - backward (Eq. 8), positive for CO + H2O -> CO2 + H2.
    """
    R = kin["gas_constant_kcal"]
    f, b = kin["R7"]["forward"], kin["R7"]["backward"]
    x, y, w, v = (max(q, 0.0) for q in (s.x, s.y, s.w, s.v))
    c = s.p / s.T
    fwd = (f["A"] * math.exp(-f["Ea"] / (R * s.T)) * math.sqrt(x) * v * c ** 1.5 * void
           / math.sqrt(1.0 + f["inhibition"] * w * c))
    bwd = (b["A"] * math.exp(-b["Ea"] / (R * s.T)) * y * math.sqrt(w) * c ** 1.5 * void
           / (1.0 + b["inhibition"] * x * c))
    return fwd, bwd


def k8_silica(t: float, kin: dict) -> float:
    """Rate constant of SiO2 + 2C = Si + 2CO, Yagi & Muchi (1970) Eq. (4) [m/hr]."""
    c = kin["R8"]["k8"]
    return c["A"] * math.exp(-c["Ea"] / (kin["gas_constant_kcal"] * t))


def shift_equilibrium(x: float, y: float, w: float, v: float, T: float, kin: dict,
                      mode: str = "consistent") -> tuple[float, float, float, float]:
    """Bring CO + H2O = CO2 + H2 to equilibrium at T (Eqs. 63, 64, 77).

    mode="paper":      Eq. (77), only w (and v = psi/F - w) are changed.
    mode="consistent": the shift extent s is applied to all four species, which
                       also keeps the C and O balances closed.
    Returns the new (x, y, w, v).
    """
    K = K7(T, kin)
    if mode == "paper":
        hv = w + v
        w_new = x * K * hv / (x * K + y) if (x * K + y) > 0 else w
        return x, y, w_new, hv - w_new
    # K (x-s)(v-s) = (y+s)(w+s)  ->  a s^2 + b s + c = 0
    a = K - 1.0
    b = -(K * (x + v) + y + w)
    c = K * x * v - y * w
    lo, hi = -min(y, w), min(x, v)
    if abs(a) < 1e-12:
        sft = -c / b
    else:
        disc = max(b * b - 4 * a * c, 0.0)
        r1 = (-b - math.sqrt(disc)) / (2 * a)
        r2 = (-b + math.sqrt(disc)) / (2 * a)
        sft = r1 if lo - 1e-12 <= r1 <= hi + 1e-12 else r2
    sft = min(max(sft, lo), hi)
    return x - sft, y + sft, w + sft, v - sft
