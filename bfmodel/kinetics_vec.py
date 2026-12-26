"""Vectorised (numpy) versions of the rates in kinetics.py, for many cells at once.

Same equations, constants and branches as kinetics.py (which stays the reference and is
used by the 1D model); only the loops are replaced by array operations. The 2D model uses
these; tests check that both give the same numbers.

All state arguments are arrays of one shape; env values may be scalars or arrays that
broadcast against them (e.g. one value per radial column).
"""
from __future__ import annotations

import numpy as np

from .kinetics import ore_diameter
from . import properties as pr

EPS = 1e-9


def _conc(frac, t, p, opts):
    c = 273.0 * frac / (22.4 * t)
    if opts.get("pressure_in_concentration"):
        c = c * p / pr.P_STD
    return c


def _film(d, D, T, rho, p, G):
    mu = 4.960e-3 * T ** 1.5 / (T + 103.0)
    rho_act = rho * (pr.T_STD / T) * (p / pr.P_STD)
    Re = d * G / mu
    Sc = mu / (rho_act * D)
    Sh = 2.0 + 0.55 * np.sqrt(np.maximum(Re, 0.0)) * Sc ** (1.0 / 3.0)
    return Sh * D / d


def _eff(m):
    m = np.asarray(m, dtype=float)
    out = np.ones_like(m)
    big = m > 50.0
    mid = (m >= 1e-4) & ~big
    out[big] = 3.0 * (m[big] - 1.0) / m[big] ** 2
    mm = m[mid]
    out[mid] = 3.0 * (mm / np.tanh(mm) - 1.0) / mm ** 2
    return out


def D_CO(T, kin):
    c = kin["R1"]["D_CO"]
    n = np.where(T < c["T_switch"], c["n_low"], c["n_high"])
    return c["a"] * T ** n


def _Dpow(T, c):
    return c["a"] * T ** c["n"]


def K1(t, fs, kin):
    out = np.empty_like(t, dtype=float)
    for low, table in ((True, kin["R1"]["K1_low"]), (False, kin["R1"]["K1_high"])):
        sel = (t < 848.0) if low else (t >= 848.0)
        done = np.zeros_like(sel)
        for row in table:
            m = sel & ~done & (fs < row["fs_max"])
            out[m] = np.exp(row["a"] + row["b"] / t[m])
            done |= m
        row = table[-1]
        m = sel & ~done
        out[m] = np.exp(row["a"] + row["b"] / t[m])
    return out


def rate_R3(t, fs, env, kin):
    """Molten FeO + coke, fs: reduction of the melt."""
    c = kin["R3"]
    k3 = c["k3"]["A"] * np.exp(-c["k3"]["Ea"] / (kin["gas_constant_kcal"] * t))
    A_V = c["beta_area"] * 6.0 * (1.0 - env["void"]) / (env["phi_coke"] * env["dc"])
    nW = 3.0 * env["FmH"] * np.maximum(1.0 - fs, 0.0)
    cW = nW / (env["Ws"] / env["rho_slag"] + 71.85 * nW / env["rho_wustite"])
    return k3 * A_V * cW ** 2


def ore_rates(T, t, fs, x, y, w, v, p, rho, G, env, kin, opts):
    """(R1, R5) of one ore. With several ores: called once for each, with its own fs and env."""
    fsc = np.clip(fs, 0.0, 1.0 - EPS)
    Rk = kin["gas_constant_kcal"]
    pD = pr.P_STD / p if opts.get("pressure_in_diffusivity") else 1.0      # D ~ 1/P', see kinetics._pD
    # R1
    dp, N, phi = ore_diameter(env), env["N_ore"], env["phi_ore"]
    kf = _film(dp, pD * D_CO(T, kin), T, rho, p, G)
    Ds = pD * D_CO(t, kin) * env["eps_v"] * env["xi"]
    k_ore = env.get("k_factor", 1.0)
    k1 = k_ore * kin["R1"]["k1"]["A"] * np.exp(-kin["R1"]["k1"]["Ea_over_R"] / t)
    K = K1(t, fsc, kin)
    xe = (x + y) / (1.0 + K)
    res = 1.0 / kf + (dp / 2.0) * ((1.0 - fsc) ** (-1.0 / 3.0) - 1.0) / Ds \
        + 1.0 / ((1.0 - fsc) ** (2.0 / 3.0) * k1 * (1.0 + 1.0 / K))
    R1 = np.maximum(np.pi * dp ** 2 / phi * N * (_conc(x, t, p, opts) - _conc(xe, t, p, opts)) / res, 0.0)
    # R5
    c = kin["R5"]
    kf = _film(dp, pD * _Dpow(T, c["D_H2"]), T, rho, p, G)
    Ds = pD * _Dpow(t, c["D_H2"]) * env["eps_v"] * env["xi"]
    lo = t < c["T_switch"]
    K5 = np.empty_like(t, dtype=float)
    k5 = np.empty_like(t, dtype=float)
    for br, m in ((c["low"], lo), (c["high"], ~lo)):
        k5[m] = br["k5_A"] * t[m] * np.exp(-br["k5_Ea"] / (Rk * t[m]))
        K5[m] = np.exp(br["K5_a"] + br["K5_b"] / t[m])
    k5 = k_ore * k5
    we = (w + v) / (1.0 + K5)
    res = 1.0 / kf + (dp / 2.0) * ((1.0 - fsc) ** (-1.0 / 3.0) - 1.0) / Ds \
        + 1.0 / ((1.0 - fsc) ** (2.0 / 3.0) * k5 * (1.0 + 1.0 / K5))
    R5 = np.maximum(np.pi * dp ** 2 / phi * N * (_conc(w, t, p, opts) - _conc(we, t, p, opts)) / res, 0.0)
    return R1, R5


def rates(T, t, fs, fl, x, y, w, v, p, rho, G, env, kin, opts):
    """Return dict R1..R6 (before the melting split): R1, R3, R5 as in kinetics.py with
    phi = 0 / 1 applied by the caller."""
    flc = np.clip(fl, 0.0, 1.0 - EPS)
    Rk, Ra = kin["gas_constant_kcal"], kin["gas_constant_atm"]
    out = {}
    pD = pr.P_STD / p if opts.get("pressure_in_diffusivity") else 1.0
    out["R1"], out["R5"] = ore_rates(T, t, fs, x, y, w, v, p, rho, G, env, kin, opts)
    # R2
    dc, Nc, phic, rc = env["dc"], env["N_coke"], env["phi_coke"], env["rho_coke"]
    c = kin["R2"]
    k2 = c["k2"]["A"] * c["k2"].get("multiplier", 1.0) * np.exp(-c["k2"]["Ea"] / (Rk * t))
    kf = _film(dc, pD * _Dpow(T, c["D_CO2"]), T, rho, p, G)
    Ds2 = pD * _Dpow(t, c["D_CO2"]) * env["eps_c"] * env["xi_c"]
    Ef = _eff((dc / 2.0) * np.sqrt(rc * k2 / Ds2))
    with np.errstate(divide="ignore"):
        res = np.where(k2 > 0, 1.0 / kf + 6.0 / (dc * rc * Ef * k2), np.inf)
    out["R2"] = np.pi * dc ** 2 / phic * Nc * _conc(np.maximum(y, 0.0), t, p, opts) / res
    out["R3"] = rate_R3(t, fs, env, kin)
    # R4
    dL, NL, phiL = env["dL"], env["N_lime"], env["phi_lime"]
    c = kin["R4"]
    TD = np.where(T < c["D_CO2_T_switch"], T, 0.5 * (T + t))
    kf = _film(dL, pD * _Dpow(TD, kin["R2"]["D_CO2"]), T, rho, p, G)
    Ds4 = pD * _Dpow(t, kin["R2"]["D_CO2"]) * env["eps_vL"] * env["xi_L"]
    k4 = c["k4"]["A"] * np.exp(-c["k4"]["Ea"] / (Rk * T))
    K4 = 10.0 ** (c["logK4"]["a"] + c["logK4"]["b"] / t)
    ce = K4 / (Ra * t)
    cb = _conc(np.maximum(y, 0.0), t, p, opts)
    res = 1.0 / kf + dL * ((1.0 - flc) ** (-1.0 / 3.0) - 1.0) / (2.0 * Ds4) \
        + 1.0 / ((1.0 - flc) ** (2.0 / 3.0) * k4 * Ra * t / K4)
    out["R4"] = np.where(ce <= cb, 0.0, np.pi * dL ** 2 / phiL * NL * (ce - cb) / res)
    # R6
    c = kin["R6"]
    k6 = c["k6"]["A"] * t * np.exp(-c["k6"]["Ea_over_R"] / t)
    kf = _film(dc, pD * _Dpow(T, c["D_H2O"]), T, rho, p, G)
    Ds6 = c["Ds6_factor"] * pD * _Dpow(t, c["D_H2O"])
    Ef = _eff((dc / 2.0) * np.sqrt(rc * k6 / Ds6))
    res = 1.0 / kf + 6.0 / (dc * rc * Ef * k6)
    out["R6"] = np.pi * dc ** 2 / phic * Nc * _conc(np.maximum(v, 0.0), t, p, opts) / res
    return out


def shift_equilibrium(x, y, w, v, T, kin, mode="consistent"):
    """Array version of kinetics.shift_equilibrium (CO + H2O = CO2 + H2 at equilibrium)."""
    c7 = kin["R7"]["K7"]
    K = np.exp(c7["b"] / T + c7["a"])
    if mode == "paper":
        hv = w + v
        den = x * K + y
        with np.errstate(divide="ignore", invalid="ignore"):
            w_new = np.where(den > 0, x * K * hv / den, w)
        return x, y, w_new, hv - w_new
    a = K - 1.0
    b = -(K * (x + v) + y + w)
    c = K * x * v - y * w
    lo, hi = -np.minimum(y, w), np.minimum(x, v)
    small = np.abs(a) < 1e-12
    with np.errstate(divide="ignore", invalid="ignore"):
        sq = np.sqrt(np.maximum(b * b - 4 * a * c, 0.0))
        r1 = (-b - sq) / (2 * a)
        r2 = (-b + sq) / (2 * a)
        sft = np.where(small, -c / b, np.where((lo - 1e-12 <= r1) & (r1 <= hi + 1e-12), r1, r2))
    sft = np.minimum(np.maximum(sft, lo), hi)
    return x - sft, y + sft, w + sft, v - sft


def shift_rate(x, y, w, v, T, p, void, kin: dict):
    """Net rate of the water-gas shift [kgmol/m3 hr], positive for CO + H2O -> CO2 + H2: kinetics.rate_R7 for arrays."""
    R, f, b = kin["gas_constant_kcal"], kin["R7"]["forward"], kin["R7"]["backward"]
    c = p / T
    fwd = f["A"] * np.exp(-f["Ea"] / (R * T)) * np.sqrt(x) * v * c ** 1.5 * void / np.sqrt(1.0 + f["inhibition"] * w * c)
    bwd = b["A"] * np.exp(-b["Ea"] / (R * T)) * y * np.sqrt(w) * c ** 1.5 * void / (1.0 + b["inhibition"] * x * c)
    return fwd - bwd


def shift_on_ore(T, t, p, fs, ore_volume, ore_mass, kin: dict):
    """Water-gas shift on the ore: k [kgmol/m3 hr] in the net rate k (x v - y w / K7).

    fs: share of the oxygen removed, p [kgf/m2], ore_volume: volume of the ore particles per volume of bed, ore_mass [kg/m3 bed]."""
    c, pa = kin["R7"]["ore"], p * 9.80665
    arr = lambda q: q["A"] * np.exp(-q["Ea"] / (8.314 * t))                            # noqa: E731
    wus = kin["stages"]["mag_wus"]
    iron = np.clip((fs - wus) / (1.0 - wus), 0.0, 1.0)                                  # metal appears once all ore is wustite
    K = np.exp(kin["R7"]["K7"]["b"] / T + kin["R7"]["K7"]["a"])
    oxide = np.where(fs < kin["stages"]["hem_mag"], arr(c["hematite"]), arr(c["magnetite"]))
    k = ore_volume * arr(c["iron"]) * K * iron * pa ** 2 + c["oxides"] * ore_mass * oxide * (1.0 - iron) * (pa / 1e5) ** 2
    return 3.6 * k
