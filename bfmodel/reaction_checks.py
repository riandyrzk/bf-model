"""Reaction-by-reaction checks against Muchi (1967).

For each of the 7 reactions this module gathers what the paper allows us to check:

  * lab data (only R1: Figs. 1-2, and R4: Fig. 3 exist in the paper),
  * the rate or equilibrium constant as a function of temperature,
  * the in-furnace profile that the reaction mostly controls, against Figs. 6-7.

Used by ``scripts/validate_reactions.py`` and by the "Reaction validation" tab of the app.
"""
from __future__ import annotations

import csv
import math
from dataclasses import dataclass, field

import numpy as np

from . import kinetics as kn
from . import properties as pr
from .validation import VALID_DIR, load_paper_points

RHO_HEMATITE = 5240.0     # kg/m3, dense Fe2O3 (assumed)
RHO_CALCITE = 2710.0      # kg/m3, dense CaCO3 (assumed)


@dataclass
class Series:
    name: str
    x: np.ndarray
    y: np.ndarray
    kind: str = "line"            # "line" (model) or "points" (paper data)
    group: str | None = None      # series with the same group share a colour
    dash: bool = False            # dashed line (alternative / sensitivity case)

    @property
    def color_key(self) -> str:
        if self.group:
            return self.group
        for suf in (" model", " paper"):
            if self.name.endswith(suf):
                return self.name[: -len(suf)]
        return self.name


@dataclass
class Panel:
    title: str
    xlabel: str
    ylabel: str
    series: list[Series] = field(default_factory=list)
    logy: bool = False
    invert_y: bool = False        # height profiles: z downward


@dataclass
class ReactionCheck:
    key: str
    title: str
    paper_data: str               # what the paper provides for validation
    verdict: str                  # short statement of agreement
    panels: list[Panel] = field(default_factory=list)
    metrics: list[dict] = field(default_factory=list)


def _read(name: str) -> list[dict]:
    with open(VALID_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader(r for r in fh if not r.startswith("#")))


def _rk4(f, y0: float, t_end: float, n: int = 3000):
    t = np.linspace(0.0, t_end, n + 1)
    y = np.zeros_like(t)
    y[0] = y0
    for i in range(n):
        h = t[i + 1] - t[i]
        k1 = f(y[i]); k2 = f(y[i] + h * k1 / 2); k3 = f(y[i] + h * k2 / 2); k4 = f(y[i] + h * k3)
        y[i + 1] = min(y[i] + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6, 1.0)
    return t, y


def _profile_panel(profile, furnace: str, var_labels: list[tuple[str, str]], title: str, xlabel: str):
    pts = load_paper_points(furnace)
    p = Panel(title, xlabel, "z below stock line [m]", invert_y=True)
    metrics = []
    for var, lab in var_labels:
        p.series.append(Series(f"{lab} model", profile[var], profile.z))
        if var in pts:
            zp, vp = pts[var]
            p.series.append(Series(f"{lab} paper", vp, zp, "points"))
            err = np.interp(zp, profile.z, profile[var]) - vp
            metrics.append(dict(check=f"{lab} profile, furnace {furnace} (Fig. {6 if furnace == 'A' else 7})",
                                n=len(zp), mean_abs_error=float(np.mean(np.abs(err)))))
    return p, metrics


# --------------------------------------------------------------------------- R1
def single_particle_R1(dp, T, u, eps_p, theta_end_min, kin, x=1.0, y=0.0):
    env = dict(dp=dp, N_ore=1.0, phi_ore=1.0, eps_v=0.53 + 0.47 * eps_p, xi=0.238 * eps_p + 0.04)
    rho_std = 1.2507 * (1 - y) + 1.9768 * y
    G = rho_std * pr.T_STD / T * u * 3600.0
    nO = math.pi * dp ** 3 / 6 * RHO_HEMATITE * (1 - eps_p) / 159.7 * 3.0

    def f(F):
        s = kn.LocalState(T=T, t=T, fs=min(F, 1 - 1e-9), fl=0.0, x=x, y=y, w=0.0, v=0.0,
                          p=pr.P_STD, rho=rho_std, G=G)
        return kn.rate_R1(s, env, kin, {}) / nO
    t, fs = _rk4(f, 0.0, theta_end_min / 60.0)
    return t * 60.0, fs


def check_R1(kin, profiles) -> ReactionCheck:
    c = ReactionCheck("R1", "R1  (1/3)Fe2O3 + CO = (2/3)Fe + CO2  (indirect reduction by CO)",
                      "Fig. 1 (rate constant k1) and Fig. 2 (single hematite particles in CO), "
                      "plus f_s, CO and CO2 profiles in Figs. 6-7.", "")
    inv = np.linspace(0.5, 2.0, 50)
    k1 = [kin["R1"]["k1"]["A"] * math.exp(-kin["R1"]["k1"]["Ea_over_R"] / (1000 / i)) * 100 / 60 for i in inv]
    c.panels.append(Panel("Fig. 1: rate constant k1 (Eq. 13)", "1/t x 1000 [1/K]", "log10 k1 [cm/min]",
                          [Series("Eq. 13", inv, np.log10(k1))]))
    rows = _read("paper_fig2_R1.csv")
    pan = Panel("Fig. 2: single particles (gas CO fraction from the CSV)", "theta [min]", "f_s")
    for case in sorted({r["case"] for r in rows}, key=int):
        pts = [r for r in rows if r["case"] == case]
        r0 = pts[0]
        xg = float(r0.get("x_CO") or 1.0)
        args = (float(r0["dp_cm"]) / 100, float(r0["T"]), float(r0["u_cm_s"]) / 100, float(r0["eps_p"]), 200.0, kin)
        th, fs = single_particle_R1(*args, x=xg)
        tp = np.array([float(r["theta"]) for r in pts]); fp = np.array([float(r["fs"]) for r in pts])
        lab = f"ref.{case} ({r0['T']} K, dp {r0['dp_cm']} cm, {xg:.0%} CO)"
        pan.series += [Series(f"{lab} model", th, fs, group=case),
                       Series(f"{lab} paper", tp, fp, "points", group=case)]
        if xg < 1.0:
            th1, fs1 = single_particle_R1(*args, x=1.0)
            pan.series.append(Series(f"ref.{case} if gas were pure CO (dashed)", th1, fs1, group=case, dash=True))
            c.metrics.append(dict(check=f"Fig. 2 ref.{case}, pure CO instead", n=len(tp),
                                  mean_abs_error=float(np.mean(np.abs(np.interp(tp, th1, fs1) - fp)))))
        c.metrics.append(dict(check=f"Fig. 2 {lab}", n=len(tp),
                              mean_abs_error=float(np.mean(np.abs(np.interp(tp, th, fs) - fp)))))
    c.panels.append(pan)
    for f, prof in profiles.items():
        p, m = _profile_panel(prof, f, [("fs", "f_s"), ("x", "CO"), ("y", "CO2")],
                              f"Furnace {f}: reduction and CO/CO2", "fraction")
        c.panels.append(p); c.metrics += m
    c.verdict = ("k1 reproduces Fig. 1 (activation energy 6.88 kcal/mol vs 6.9). Fig. 2 agrees at all four "
                 "conditions with the paper's constants unchanged. The paper does not state the test gas; "
                 "refs. 21-22 are taken as pure CO, refs. 23-24 (900 C, 2 cm) as 30% CO / 70% N2 (assumed, "
                 "the usual reducibility-test gas). With pure CO, refs. 23-24 come out 2-3 times too fast.")
    return c


# --------------------------------------------------------------------------- R2
def check_R2(kin, profiles, env_by_furnace) -> ReactionCheck:
    c = ReactionCheck("R2", "R2  C + CO2 = 2CO  (solution loss)",
                      "No lab data in the paper. Only the constants of Eqs. (24)-(28) and the in-furnace "
                      "CO2 profile (Figs. 6-7).", "")
    T = np.linspace(900, 1900, 60)
    R = kin["gas_constant_kcal"]
    k2 = kin["R2"]["k2"]
    kk = k2["A"] * k2.get("multiplier", 1.0) * np.exp(-k2["Ea"] / (R * T))
    c.panels.append(Panel("k2 (Eq. 25), as printed x multiplier", "t [K]", "k2 [m3/kg hr]",
                          [Series("k2", T, kk)], logy=True))
    pan = Panel("Chemical rate vs. closure, at y = 0.05", "t [K]", "R2 [kgmol/m3 hr]", logy=True)
    for f, env in env_by_furnace.items():
        r = [kn.rate_R2(kn.LocalState(T=t, t=t, fs=0.5, fl=1, x=0.35, y=0.05, w=0.03, v=0.001,
                                      p=2e4, rho=1.27, G=1e4), env, kin, {}) for t in T]
        pan.series.append(Series(f"Eq. 23, furnace {f}", T, np.maximum(r, 1e-12)))
    c.panels.append(pan)
    for f, prof in profiles.items():
        p, m = _profile_panel(prof, f, [("y", "CO2"), ("x", "CO")], f"Furnace {f}: CO and CO2", "mole fraction")
        rp = Panel(f"Furnace {f}: R2 along height", "kgmol/m3 hr", "z below stock line [m]",
                   [Series("R2", prof["R2"], prof.z)], invert_y=True)
        c.panels += [p, rp]; c.metrics += m
    c.verdict = ("With the printed k2 the chemical rate is tiny, so almost all solution loss in the model "
                 "comes from the CO2 closure (where CO2 is used up). The CO2 profile and the depth where CO2 "
                 "vanishes (~21-22 m) still match Figs. 6-7. The kinetics of R2 itself cannot be validated "
                 "from this paper.")
    return c


# --------------------------------------------------------------------------- R3
def check_R3(kin, profiles) -> ReactionCheck:
    c = ReactionCheck("R3", "R3  FeO(l) + C = Fe(l) + CO  (direct reduction of molten wustite)",
                      "No lab data in the paper (constants from Shabrin and Philbrook, Eq. 32). In the "
                      "furnace it acts only below the melting level, where the paper's figures show f_s.", "")
    T = np.linspace(1600, 2300, 60)
    R = kin["gas_constant_kcal"]
    k3 = kin["R3"]["k3"]["A"] * np.exp(-kin["R3"]["k3"]["Ea"] / (R * T))
    c.panels.append(Panel("k3 (Eq. 32)", "t [K]", "k3 [m4/kgmol hr]", [Series("k3", T, k3)], logy=True))
    for f, prof in profiles.items():
        p, m = _profile_panel(prof, f, [("fs", "f_s")], f"Furnace {f}: reduction degree", "f_s")
        rp = Panel(f"Furnace {f}: R1 and R3 along height", "kgmol/m3 hr", "z below stock line [m]",
                   [Series("R1", prof["R1"], prof.z), Series("R3", prof["R3"], prof.z)], invert_y=True)
        c.panels += [p, rp]; c.metrics += m
    zm = {f: prof.meta.get("z_melt") for f, prof in profiles.items()}
    c.verdict = ("Not testable against lab data. In the model the ore melts only ~0.5 m above the tuyeres "
                 f"(z_melt = {zm}), so R3 finishes the last few % of reduction; in the paper melting starts "
                 "a little higher (step in t near the bottom of Figs. 6-7).")
    return c


# --------------------------------------------------------------------------- R4
def single_particle_R4(dL, T, eps_pL, theta_end_min, kin):
    eps_vL = 0.702 * eps_pL + 0.298
    env = dict(dL=dL, N_lime=1.0, phi_lime=1.0, eps_vL=eps_vL, xi_L=eps_vL ** 0.41)
    n0 = math.pi * dL ** 3 / 6 * RHO_CALCITE * (1 - eps_pL) / 100.09

    def f(F):
        s = kn.LocalState(T=T, t=T, fs=0, fl=min(F, 1 - 1e-9), x=0, y=0, w=0, v=0,
                          p=pr.P_STD, rho=1.2507, G=0.0)
        return kn.rate_R4(s, env, kin, {}) / n0
    t, fl = _rk4(f, 0.0, theta_end_min / 60.0)
    return t * 60.0, fl


def check_R4(kin, profiles) -> ReactionCheck:
    c = ReactionCheck("R4", "R4  CaCO3 = CaO + CO2  (limestone decomposition)",
                      "Fig. 3 (single limestone particles at ~1200 K, no CO2 in the gas assumed) and the "
                      "f_l profiles in Figs. 6-7.", "")
    rows = _read("paper_fig3_R4.csv")
    pan = Panel("Fig. 3: single limestone particles", "theta [min]", "f_l")
    for case in ("open", "filled"):
        pts = [r for r in rows if r["case"] == case]
        r0 = pts[0]
        th, fl = single_particle_R4(float(r0["dL_cm"]) / 100, float(r0["T"]), float(r0["eps_pL"]), 28.0, kin)
        tp = np.array([float(r["theta"]) for r in pts]); fp = np.array([float(r["fl"]) for r in pts])
        lab = f"{r0['dL_cm']} cm, {r0['T']} K"
        pan.series += [Series(f"{lab} model", th, fl), Series(f"{lab} paper", tp, fp, "points")]
        c.metrics.append(dict(check=f"Fig. 3 {lab}", n=len(tp),
                              mean_abs_error=float(np.mean(np.abs(np.interp(tp, th, fl) - fp)))))
    c.panels.append(pan)
    T = np.linspace(900, 1400, 60)
    c.panels.append(Panel("Equilibrium CO2 pressure K4 (Eq. 46)", "t [K]", "K4 [atm]",
                          [Series("K4", T, [kn.K4(t, kin) for t in T])], logy=True))
    for f, prof in profiles.items():
        p, m = _profile_panel(prof, f, [("fl", "f_l")], f"Furnace {f}: limestone decomposition", "f_l")
        c.panels.append(p); c.metrics += m
    c.verdict = ("Single-particle kinetics (Fig. 3) are reproduced. In the furnace, limestone decomposes "
                 "too low (near the tuyeres instead of at 16-21 m) because the model's mid-shaft "
                 "temperature is below the paper's, not because of the R4 rate itself.")
    return c


# --------------------------------------------------------------------------- R5
def check_R5(kin, profiles) -> ReactionCheck:
    c = ReactionCheck("R5", "R5  (1/3)Fe2O3 + H2 = (2/3)Fe + H2O  (indirect reduction by H2)",
                      "No lab data in this paper (kinetics from the author's earlier work, ref. 20). Only the "
                      "H2 profile in Figs. 6-7 (read here for furnace D only).", "")
    T = np.linspace(600, 1600, 80)
    K5 = [kn.K5_k5(t, kin)[0] for t in T]
    k5 = [kn.K5_k5(t, kin)[1] for t in T]
    c.panels.append(Panel("K5 and k5 (Eqs. 51-54)", "t [K]", "value",
                          [Series("K5 (H2O/H2 at equilibrium)", T, K5), Series("k5 [m/hr]", T, k5)], logy=True))
    for f, prof in profiles.items():
        p, m = _profile_panel(prof, f, [("w", "H2")], f"Furnace {f}: H2", "mole fraction")
        rp = Panel(f"Furnace {f}: R1 and R5", "kgmol/m3 hr", "z below stock line [m]",
                   [Series("R1", prof["R1"], prof.z), Series("R5", prof["R5"], prof.z)], invert_y=True)
        c.panels += [p, rp]; c.metrics += m
    c.verdict = ("Not testable against lab data. Note the step in K5 and k5 at 848 K, as printed. The H2 "
                 "profile of furnace D follows Fig. 7 to within ~0.002. R5 is small next to R1, as the "
                 "paper also concludes.")
    return c


# --------------------------------------------------------------------------- R6
def check_R6(kin, profiles) -> ReactionCheck:
    c = ReactionCheck("R6", "R6  C + H2O = CO + H2  (coke + steam)",
                      "No lab data in the paper (Eq. 61 modified from Kunugi et al.). Only the H2O profile "
                      "of Fig. 7 (furnace D).", "")
    T = np.linspace(900, 1900, 60)
    k6 = kin["R6"]["k6"]["A"] * T * np.exp(-kin["R6"]["k6"]["Ea_over_R"] / T)
    R = kin["gas_constant_kcal"]
    k2 = kin["R2"]["k2"]["A"] * np.exp(-kin["R2"]["k2"]["Ea"] / (R * T))
    c.panels.append(Panel("k6 (Eq. 61) vs printed k2 (Eq. 25)", "t [K]", "m3/kg hr",
                          [Series("k6", T, k6), Series("k2 printed", T, k2)], logy=True))
    for f, prof in profiles.items():
        p, m = _profile_panel(prof, f, [("v", "H2O")], f"Furnace {f}: H2O", "mole fraction")
        rp = Panel(f"Furnace {f}: R6 along height", "kgmol/m3 hr", "z below stock line [m]",
                   [Series("R6", prof["R6"], prof.z)], invert_y=True)
        c.panels += [p, rp]; c.metrics += m
    c.verdict = ("Not testable against lab data. k6 is many orders of magnitude above the printed k2, so "
                 "steam reacts fast wherever coke is hot. Model H2O in furnace D is ~0.001-0.002 against "
                 "~0.0035 read from Fig. 7 (that curve is small and hard to read).")
    return c


# --------------------------------------------------------------------------- R7
def check_R7(kin, profiles) -> ReactionCheck:
    c = ReactionCheck("R7", "R7  CO + H2O = CO2 + H2  (water-gas shift, at equilibrium)",
                      "No rate data needed: the paper assumes equilibrium (Eq. 63). We check that the model "
                      "holds K7 at every height, and compare H2/H2O with Figs. 6-7.", "")
    T = np.linspace(500, 2200, 80)
    c.panels.append(Panel("K7 (Eq. 63)", "T [K]", "K7", [Series("K7", T, [kn.K7(t, kin) for t in T])],
                          logy=True))
    for f, prof in profiles.items():
        m = (prof["v"] > 1e-4) & (prof["x"] > 1e-3)
        ratio = prof["y"][m] * prof["w"][m] / (prof["x"][m] * prof["v"][m])
        K = np.array([kn.K7(t, kin) for t in prof["T"][m]])
        c.panels.append(Panel(f"Furnace {f}: yw/(xv) in the model vs K7(T)", "value", "z below stock line [m]",
                              [Series("K7(T)", K, prof.z[m]), Series("model yw/(xv)", ratio, prof.z[m], "points")],
                              invert_y=True))
        c.metrics.append(dict(check=f"Furnace {f}: |yw/(xv) / K7 - 1|", n=int(m.sum()),
                              mean_abs_error=float(np.mean(np.abs(ratio[1:] / K[1:] - 1))) if m.sum() > 1 else float("nan")))
        rp = Panel(f"Furnace {f}: R7 along height", "kgmol/m3 hr", "z below stock line [m]",
                   [Series("R7", prof["R7"], prof.z)], invert_y=True)
        c.panels.append(rp)
    c.verdict = ("The model holds the shift at equilibrium everywhere H2O is present (ratio error ~0). As in "
                 "the paper, R7 runs forward (exothermic) in the upper shaft and reverses lower down.")
    return c


def color_index(panel: Panel) -> dict[str, int]:
    """Colour slot for each colour group of a panel, in order of first appearance."""
    out: dict[str, int] = {}
    for se in panel.series:
        out.setdefault(se.color_key, len(out))
    return out


def run_all(profiles: dict, kin: dict, env_by_furnace: dict) -> list[ReactionCheck]:
    return [check_R1(kin, profiles), check_R2(kin, profiles, env_by_furnace), check_R3(kin, profiles),
            check_R4(kin, profiles), check_R5(kin, profiles), check_R6(kin, profiles), check_R7(kin, profiles)]


def build(furnaces=("A", "D"), dz: float = 0.05, overrides=None, kinetics_overrides=None):
    """Run the furnaces and all reaction checks. Returns (checks, profiles)."""
    from .config import load_case
    from .model1d import Furnace1D, shoot_top_gas_temperature
    profiles, envs = {}, {}
    kin = None
    for f in furnaces:
        case, kin = load_case(f, (overrides or {}).get(f), kinetics_overrides)
        closure = case.get("options", {}).get("closure", "shoot_T0")
        if closure == "shoot_T0":
            _, prof, _ = shoot_top_gas_temperature(case, kin, dz=dz, tol=1e-5)
        else:
            prof = Furnace1D(case, kin).solve(dz=dz)
        profiles[f] = prof
        envs[f] = Furnace1D(case, kin).env
    return run_all(profiles, kin, envs), profiles
