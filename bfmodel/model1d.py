"""1D steady-state model of the blast furnace from stock line to tuyere level.

Muchi (1967), Sec. III-1: nine ODEs (Eqs. 66-74) in
    T, t, f_s, f_l, x, y, w, rho_b, p
plus two algebraic equations (Eqs. 75-76) for rho and F, and the CO/H2O
equilibrium (Eqs. 63, 64, 77) that defines R7*. Integration runs downward from
the top of the bed (z = 0) with the Runge-Kutta-Gill method, as in the paper.

Structure (kept separate so it can be reused for 2D/3D):
  * kinetics.py   local reaction rates R1*..R7* (cell-local physics)
  * sources()     local heat/mass source terms q1..q5 built from the rates
  * Furnace1D     the 1D plug-flow transport + integrator
"""
from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass, field

import numpy as np

from . import kinetics as kn
from . import moisture as mo
from . import properties as pr
from . import specific_heat as sh
from .config import load_case
from .geometry import ShaftGeometry
from .ores import ore_environments

STATE = ["T", "t", "fs", "fl", "x", "y", "w", "rho_b", "p", "melt"]
I = {k: i for i, k in enumerate(STATE)}

SQ2 = math.sqrt(2.0)


@dataclass
class Profile:
    """Result of a 1D run: arrays along z (depth below stock line, m)."""
    data: dict[str, np.ndarray]
    meta: dict = field(default_factory=dict)

    def __getitem__(self, k: str) -> np.ndarray:
        return self.data[k]

    @property
    def z(self) -> np.ndarray:
        return self.data["z"]

    def at(self, name: str, z: float) -> float:
        return float(np.interp(z, self.data["z"], self.data[name]))

    def to_frame(self):
        import pandas as pd
        return pd.DataFrame(self.data)

    def to_csv(self, path: str) -> None:
        self.to_frame().to_csv(path, index=False)


class Furnace1D:
    """1D steady-state blast furnace model (stock line -> tuyere level)."""

    def __init__(self, case: dict, kin: dict):
        self.case, self.kin = case, kin
        self.geo = ShaftGeometry.from_dict(case["geometry"])
        self.opts = dict(case.get("options", {}))
        op, bu, asu, top = case["operation"], case["burden"], case["assumed"], case["top"]
        void = asu["void"]
        # --- local environment shared by all rate expressions (constant along z)
        eps_p, eps_c, eps_pL = asu["eps_p_ore"], asu["eps_c"], asu["eps_pL"]
        eps_vL = 0.702 * eps_pL + 0.298                                  # Eq. (43)
        self.env = dict(
            void=void,
            dp=bu["dp"], d_ore=bu.get("d_ore"), N_ore=bu["N_ore"], phi_ore=asu["phi_ore"],
            dc=bu["dc"], phi_coke=asu["phi_coke"], rho_coke=asu["rho_coke"],
            dL=bu["dL"], phi_lime=asu["phi_lime"],
            # number of coke / limestone particles per m3 bed from the charge volumes
            N_coke=6.0 * (1 - void) * bu["vol_frac_coke"] / (math.pi * bu["dc"] ** 3),
            N_lime=6.0 * (1 - void) * bu["vol_frac_limestone"] / (math.pi * bu["dL"] ** 3),
            eps_v=0.53 + 0.47 * eps_p,                                   # Eq. (10)
            xi=0.238 * eps_p + 0.04,                                     # Eq. (11)
            eps_c=eps_c, xi_c=0.238 * eps_c + 0.04,                      # Sec. II-2
            eps_vL=eps_vL, xi_L=eps_vL ** 0.41,                          # Eqs. (43)-(44)
            FmH=op["FmH"], Ws=op["Ws"], rho_slag=asu["rho_slag"], rho_wustite=asu["rho_wustite"],
        )
        # several ores (burden.ores): each has its own rate parameters and its own degree of reduction; "fs" is their mean by iron
        self.ores = ore_environments(case, self.env)
        self.ore_names = list(bu.get("ores") or {})
        self.ore_share = np.array([bu["ores"][k]["share"] for k in self.ore_names])
        self.Fb, self.Fs = op["Fb"], op["Fs"]
        self.cH0, self.cL0 = op["cH0"], op["cL0"]
        # Eq. (76) numerator: N2 of the blast (0.79 x 60 = 47.4 for air) and of injected coal [Nm3/hr]
        self.N2 = 60.0 * (1.0 - op.get("O2_blast", 0.21)) * self.Fb + op.get("N2_injected", 0.0)
        self.Twe = op["Twe"]
        self.Cs_ab = (bu["Cs"]["a"], bu["Cs"]["b"])
        self.Pr = asu["Pr"]
        # options of the improved model (Yagi & Muchi 1970); the defaults keep Muchi (1967)
        self.kinetic_shift = self.opts.get("shift_mode") == "kinetic"      # Eqs. (6)-(8)
        self.hp_eq = int(self.opts.get("hp_eq", 12))                       # Eqs. (12)-(17)
        self.charge = bu.get("charge")                                     # component Cs, Eqs. (18)-(38)
        self.t_melt = self.opts.get("t_melt", 1673.0)
        # heat-transfer surface below the melting level: "burden" (all particles, as printed) or "coke"
        self.melt_area = self.opts.get("melt_heat_area", "burden")
        self.coke_share = bu["vol_frac_coke"]
        self.sum_latent = op.get("sum_latent", 0.0)

        # free water of the charge [kg/hr]. The states x, y, w and F stay those of the gas without its steam (see _wet_gas)
        self.water = sum((op.get("burden_water") or {}).values())
        self.dry_range = mo.drying_range(self.opts)
        if self.water and self.charge:
            raise ValueError("burden_water does not work with the component heat of the 1970 cases")

        # --- top boundary values
        T0, x0, y0, w0 = top["T0"], top["x0"], top["y0"], top["w0"]
        v0 = top.get("v0")
        if v0 is None:   # equilibrium of CO + H2O = CO2 + H2 at the top (Eq. 63)
            v0 = y0 * w0 / (x0 * kn.K7(T0, kin)) if x0 > 0 else 0.0
        F0 = self.N2 / max(1.0 - x0 - y0 - w0 - v0, 1e-6)
        self.psi = F0 * (w0 + v0)                                         # Eq. (64)
        self.top = dict(T=T0, t=top["t0"], fs=top.get("fs0", 0.0), fl=top.get("fl0", 0.0),
                        x=x0, y=y0, w=w0, v=v0, rho_b=op["rho_b0"],
                        p=(top["p0_gauge"] + 1.0332) * 1e4, melt=0.0)

        # --- wall heat loss, Eqs. (83), (106)
        Qw = (400 * self.geo.Db + 1000 * self.geo.D1 + 100) * 1e3      # kcal/hr
        Tm = op["T_tuyere_gas"]
        lmtd = (Tm - T0) / math.log((Tm - self.Twe) / (T0 - self.Twe))
        self.Aw = self.geo.wall_area()
        self.U = Qw / (self.Aw * lmtd) * self.opts.get("wall_loss_factor", 1.0)
        self.Qw = Qw

    # ------------------------------------------------------------------ algebraic
    def gas(self, x: float, y: float, w: float) -> tuple[float, float, float]:
        """F, v, rho from the N2 balance (Eq. 76), psi = F(w+v) (Eq. 64) and Eq. (75)."""
        F = (self.N2 + self.psi) / max(1.0 - x - y, 1e-6)
        v = max(self.psi / F - w, 0.0)
        rho = pr.gas_density_std(y, w, v)
        return F, v, rho

    def _wet_gas(self, t, x, y, w, v, F, rho):
        """Gas with the steam that rises from the drying burden below: (F, rho, share of the reacting gas)."""
        S = mo.nm3(self.water) * (1.0 - float(mo.evaporated(t, self.dry_range)))
        Fg = F + S
        f = F / Fg
        return Fg, pr.gas_density_std(y * f, w * f, v * f + S / Fg), f

    def _drying_slope(self, t: float) -> float:
        """Water leaving per K of burden temperature [kg/hr K]."""
        lo, hi = self.dry_range
        return self.water / (hi - lo) if lo <= t < hi else 0.0

    # ------------------------------------------------------------------ local sources
    def rates(self, z: float, Y: np.ndarray, melted: bool, R7: float = 0.0) -> dict:
        T, t, fs, fl, x, y, w, rho_b, p = (Y[I[k]] for k in STATE[:9])
        A = self.geo.area(z)
        F, v, rho = self.gas(x, y, w)
        Fg, rhog, share = self._wet_gas(t, x, y, w, v, F, rho) if self.water else (F, rho, 1.0)
        s = kn.LocalState(T=T, t=t, fs=fs, fl=fl, x=x, y=y, w=w, v=v, p=p, rho=rhog, G=rhog * Fg / A)
        env, kin, o = self.env, self.kin, self.opts
        done = fs >= 1.0
        by_ore = None
        if melted:
            Ri = 0.0 if done else kn.rate_R3(s, env, kin, o)
            R5 = kn.rate_R5(s, env, kin, o) if (o.get("r5_in_melt") and not done) else 0.0
            if self.ores:                        # one common melt: its oxygen is taken from the ores in proportion to what each has left
                left = self.ore_share * np.maximum(1.0 - Y[len(STATE):], 0.0)
                left = left / max(left.sum(), 1e-30)
                by_ore = Ri * left, R5 * left
        elif self.ores:
            r1, r5 = np.zeros(len(self.ores)), np.zeros(len(self.ores))
            for i, (e, f) in enumerate(zip(self.ores, Y[len(STATE):])):
                if f < 1.0:
                    si = dataclasses.replace(s, fs=float(f))
                    r1[i], r5[i] = kn.rate_R1(si, e, kin, o), kn.rate_R5(si, e, kin, o)
            by_ore = r1, r5
            Ri, R5 = float(r1.sum()), float(r5.sum())
        else:
            Ri = 0.0 if done else kn.rate_R1(s, env, kin, o)
            R5 = 0.0 if done else kn.rate_R5(s, env, kin, o)
        R2 = kn.rate_R2(s, env, kin, o)
        R4 = 0.0 if fl >= 1.0 else kn.rate_R4(s, env, kin, o)
        R6 = kn.rate_R6(s, env, kin, o)
        kinetic = self._shift_is_kinetic(t)
        if kinetic:
            fwd, bwd = kn.rate_R7(s, env["void"], kin)
            R7 = fwd - bwd
        # with the shift kinetics R7 also makes CO2 and takes H2O; at equilibrium it is applied after each step
        R7c = R7 if kinetic else 0.0
        # CO2 cannot become negative. Where the gas holds no CO2 any more, the CO2
        # released by indirect reduction and limestone is gasified at once by coke
        # (R2 >= R1 + R4), i.e. the net reaction becomes FeO + C = Fe + CO.
        if y <= o.get("y_min", 1e-5):
            R2 = max(R2, (0.0 if melted else Ri) + R4 + R7c)
        # Same for H2O: where no steam is left, H2O from H2 reduction reacts with coke (R6 >= R5).
        if v <= o.get("y_min", 1e-5):
            R6 = max(R6, R5 - R7c)
        return dict(Ri=Ri, R1=0.0 if melted else Ri, R3=Ri if melted else 0.0,
                    R2=R2, R4=R4, R5=R5, R6=R6, R7=R7, F=F, v=v, rho=rho, Fg=Fg, rhog=rhog, share=share, A=A, state=s, by_ore=by_ore)

    def _dH_reduction(self, fs: float, t: float, which: str) -> float:
        h = self.kin["heats"]
        st = kn._stage(fs, self.kin)
        pre = "R1" if which == "CO" else "R5"
        hm, mw, wf = h[f"{pre}_hem_to_mag"], h[f"{pre}_mag_to_wus"], h[f"{pre}_wus_to_fe"]
        if st == 0:
            return hm
        # Paper: heat of R1/R5 chosen by the reduction stage (fs) only. Optional: below
        # 848 K wustite is unstable, so Fe3O4 -> Fe directly (not in the paper).
        if self.opts.get("wustite_unstable_heat") and t < 848.0:
            return (mw + 3.0 * wf) / 4.0
        return mw if st == 1 else wf

    def sources(self, z: float, Y: np.ndarray, melted: bool, R7: float = 0.0) -> dict:
        """Rates plus heat/mass source terms q1..q5 (paper, under Eqs. 66-67)."""
        r = self.rates(z, Y, melted, R7)
        T, t, fs = Y[I["T"]], Y[I["t"]], Y[I["fs"]]
        h, f = self.kin["heats"], self.kin["heat_to_solid"]
        xi, tau = (1.0, 0.0) if melted else (0.0, 1.0)
        dHi = h["R3"] if melted else self._dH_reduction(fs, t, "CO")
        dH5 = self._dH_reduction(fs, t, "H2")
        if self.ores:                            # every ore at its own stage: mean heats weighted by the rates
            for which, i in (("CO", 0), ("H2", 1)):
                rk = r["by_ore"][i]
                if rk.sum() > 0 and not (melted and which == "CO"):
                    dH = sum(a * self._dH_reduction(f, t, which) for a, f in zip(rk, Y[len(STATE):])) / rk.sum()
                    dHi, dH5 = (dH, dH5) if which == "CO" else (dHi, dH)
        terms = [("Ri", dHi), ("R2", h["R2"]), ("R4", h["R4"]), ("R5", dH5), ("R6", h["R6"]), ("R7", h["R7"])]
        q1 = sum((1.0 - f[k]) * (-dH) * r[k] for k, dH in terms)
        q4 = sum(f[k] * (-dH) * r[k] for k, dH in terms)
        q2 = ((1.2507 * xi + 0.7261 * tau) * r["Ri"] + 0.5246 * r["R2"] + 1.9768 * r["R4"]
              + 0.7143 * r["R5"] + 0.5364 * r["R6"])
        q5 = (16 + 12 * xi) * r["Ri"] + 12 * r["R2"] + 44 * r["R4"] + 16 * r["R5"] + 12 * r["R6"]
        # gas-solid heat transfer, Eq. (81) + q3
        s = r["state"]
        if self.water:
            f_ = r["share"]
            C, dC = pr.gas_cp(T, s.x * f_, s.y * f_, s.w * f_, s.v * f_ + 1.0 - f_)
        else:
            C, dC = pr.gas_cp(T, s.x, s.y, s.w, s.v)
        mu = pr.viscosity(T)
        dp, share, phi = self.env["dp"], 1.0, self.env["phi_ore"]
        if melted and self.melt_area == "coke":        # only the coke is still a solid particle
            dp, phi = self.env["dc"], self.env["phi_coke"]
            share = self.coke_share
        Re = dp * s.G / mu
        k_gas = C * mu / self.Pr
        hp = pr.nusselt_eq(self.hp_eq, Re, self.Pr, self.env["void"]) * k_gas / dp
        q3 = 6.0 * (1.0 - self.env["void"]) * share * hp * (T - t) / (phi * dp)
        r.update(q1=q1, q2=q2, q3=q3, q4=q4, q5=q5, C=C, dC=dC, hp=hp, Re=self.env["dp"] * s.G / mu, xi=xi, tau=tau, mu=mu)
        return r

    def _shift_is_kinetic(self, t: float) -> bool:
        """Finite-rate shift below t_shift_equilibrium, equilibrium above it (option shift_mode: kinetic).

        Above it the shift and coke + steam are fast: steam no longer survives. Integrating a fast
        steam-consuming reaction downward (against the gas) is also unstable.
        """
        return self.kinetic_shift and t < self.opts.get("t_shift_equilibrium", 1173.0)

    def solid_heat(self, t: float, fs: float, fl: float, rho_b: float, melted: bool) -> tuple[float, float]:
        """Mean specific heat Cs and apparent heat capacity dh/dt of the burden [kcal/kg K]."""
        if self.charge:
            return sh.burden_cp(self.charge, t, fs, fl, rho_b * self.Fs, melted)
        Cs, dCs = pr.solid_cp(t, *self.Cs_ab)
        return Cs, Cs + t * dCs

    # ------------------------------------------------------------------ ODE right-hand side
    def rhs(self, z: float, Y: np.ndarray, melted: bool, R7: float = 0.0) -> np.ndarray:
        r = self.sources(z, Y, melted, R7)
        T, t, fs, fl, x, y, w, rho_b, p, melt = Y[:len(STATE)]
        A, F, rho, Fg, rhog = r["A"], r["F"], r["rho"], r["Fg"], r["rhog"]
        D = self.geo.diameter(z)
        xi, tau = r["xi"], r["tau"]
        Ri, R2, R4, R5, R6 = r["Ri"], r["R2"], r["R4"], r["R5"], r["R6"]
        zeta = -1.0 if melted else 1.0
        d = np.zeros(len(Y))
        # Eq. (66) gas temperature
        d[I["T"]] = (A * (r["q1"] + 22.4 * r["C"] * r["q2"] * T + r["q3"])
                     + math.pi * D * self.U * (T - self.Twe)) / (rhog * Fg * (r["C"] + T * r["dC"]))
        # Eq. (67) solid temperature
        Cs, Ch = self.solid_heat(t, fs, fl, rho_b, melted)
        heat_solid = A * (r["q3"] + Cs * t * r["q5"] + r["q4"])
        if self.opts.get("latent_heat_plateau") and melted and melt < 1.0 and self.sum_latent > 0:
            d[I["t"]] = 0.0
            d[I["melt"]] = heat_solid / self.sum_latent
        else:
            d[I["t"]] = heat_solid / (rho_b * self.Fs * Ch)
        if self.water:                             # drying: heat out of the burden, steam of temperature t into the gas
            m_ = self._drying_slope(t)
            if m_ > 0:
                d[I["t"]] = heat_solid / (rho_b * self.Fs * Ch + m_ * mo.drying_heat(t))
                d[I["T"]] += m_ * d[I["t"]] * (mo.steam_heat(T) - mo.steam_heat(t)) / (rhog * Fg * (r["C"] + T * r["dC"]))
        # Eqs. (68)-(69) conversions
        d[I["fs"]] = A * (Ri + R5) / (3.0 * self.Fs * self.cH0)
        if self.ores:
            d[len(STATE):] = A * (r["by_ore"][0] + r["by_ore"][1]) / (3.0 * self.Fs * self.cH0 * self.ore_share)
        d[I["fl"]] = A * R4 / (self.Fs * self.cL0)
        # Eqs. (70)-(72) gas composition
        k = 22.4 * A / F
        d[I["x"]] = k * ((zeta + xi * x) * Ri + (x - 2) * R2 + x * R4 + (x - 1) * R6)
        d[I["y"]] = k * ((xi * y - tau) * Ri + (y + 1) * R2 + (y - 1) * R4 + y * R6)
        d[I["w"]] = k * (xi * w * Ri + w * R2 + w * R4 + R5 + (w - 1) * R6)
        if self._shift_is_kinetic(t):      # CO + H2O -> CO2 + H2 going up (no change in moles)
            d[I["x"]] += k * r["R7"]
            d[I["y"]] -= k * r["R7"]
            d[I["w"]] -= k * r["R7"]
        # Eq. (73) bulk density
        d[I["rho_b"]] = -A * r["q5"] / self.Fs
        # Eq. (74) pressure (modified Ergun)
        G = rhog * Fg / A
        eps = self.env["void"]
        fk = pr.ergun_fk(eps, r["Re"])
        d[I["p"]] = (fk * (1 - eps) * G ** 2 * pr.P_STD * T
                     / (pr.GC * eps ** 3 * self.env["dp"] * rhog * pr.T_STD * p))
        return d

    # ------------------------------------------------------------------ integration
    def _gill_step(self, z, Y, h, melted, R7):
        f = lambda zz, YY: self.rhs(zz, YY, melted, R7)
        k1 = h * f(z, Y)
        Y1 = Y + 0.5 * k1
        k2 = h * f(z + 0.5 * h, Y1)
        Y2 = Y + (-0.5 + 1 / SQ2) * k1 + (1 - 1 / SQ2) * k2
        k3 = h * f(z + 0.5 * h, Y2)
        Y3 = Y - (1 / SQ2) * k2 + (1 + 1 / SQ2) * k3
        k4 = h * f(z + h, Y3)
        return Y + k1 / 6 + (1 - 1 / SQ2) * k2 / 3 + (1 + 1 / SQ2) * k3 / 3 + k4 / 6

    def initial_state(self) -> np.ndarray:
        Y = np.array([self.top[k] for k in STATE] + [self.top["fs"]] * len(self.ores), dtype=float)
        if self.water:
            Y[I["t"]] = self._flash(Y[I["t"]])
        return Y

    def _flash(self, t0: float) -> float:
        """Burden charged hotter than the start of drying loses water at once and cools itself: its temperature after that [K]."""
        lo, _ = self.dry_range
        if t0 <= lo:
            return t0
        from scipy.optimize import brentq
        a, b = self.Cs_ab
        h = lambda t: (a + b * t) * t                      # noqa: E731
        M = self.top["rho_b"] * self.Fs
        g = lambda t: M * (h(t) - h(t0)) + self.water * float(mo.evaporated(t, self.dry_range)) * mo.drying_heat(t)       # noqa: E731
        return brentq(g, lo, t0)

    def solve(self, dz: float | None = None, z_end: float | None = None,
              T_abort: float = 4000.0) -> Profile:
        dz = dz or self.opts.get("dz", 0.01)
        H = z_end if z_end is not None else self.geo.H
        n = int(math.ceil(H / dz))
        h = H / n
        Y = self.initial_state()
        mode = self.opts.get("shift_mode", "consistent")
        melted = False
        R7 = 0.0
        rows, status = [], "ok"
        z = 0.0
        for i in range(n + 1):
            melted = melted or Y[I["t"]] >= self.t_melt
            src = self.sources(z, Y, melted, R7)
            rows.append(self._record(z, Y, src, melted))
            if i == n:
                break
            Yn = self._gill_step(z, Y, h, melted, R7)
            if self.ores:
                Yn[len(STATE):] = np.minimum(Yn[len(STATE):], 1.0)
                Yn[I["fs"]] = float(self.ore_share @ Yn[len(STATE):])
            Yn[I["fs"]] = min(Yn[I["fs"]], 1.0)
            Yn[I["fl"]] = min(Yn[I["fl"]], 1.0)
            Yn[I["melt"]] = min(Yn[I["melt"]], 1.0)
            for k in ("x", "y", "w"):
                Yn[I[k]] = max(Yn[I[k]], 0.0)
            # R7: CO + H2O = CO2 + H2 held at equilibrium (Eqs. 63-65, 77)
            F, v, _ = self.gas(Yn[I["x"]], Yn[I["y"]], Yn[I["w"]])
            # total hydrogen is fixed (psi): H2 cannot exceed it (keeps H2O >= 0)
            Yn[I["w"]] = min(Yn[I["w"]], self.psi / F)
            w_before = Yn[I["w"]]
            if self._shift_is_kinetic(Yn[I["t"]]):      # R7 is already in the balances (Eqs. 6-8)
                if not np.all(np.isfinite(Yn)) or max(Yn[I["T"]], Yn[I["t"]]) > T_abort:
                    status = f"stopped at z={z + h:.2f} m (non-physical state)"
                    break
                Y, R7 = Yn, 0.0
                z += h
                continue
            xn, yn, wn, vn = kn.shift_equilibrium(Yn[I["x"]], Yn[I["y"]], w_before, v,
                                                  Yn[I["T"]], self.kin, "consistent" if self.kinetic_shift else mode)
            Yn[I["x"]], Yn[I["y"]], Yn[I["w"]] = xn, yn, wn
            # Eq. (65): R7 = d(Fw) / 22.4 A dz ; sign: production going *up* the furnace
            A = self.geo.area(z + h)
            R7 = -F * (wn - w_before) / (22.4 * A * h)
            if not np.all(np.isfinite(Yn)) or Yn[I["T"]] > T_abort or Yn[I["t"]] > T_abort:
                status = f"stopped at z={z + h:.2f} m (non-physical state)"
                break
            Y = Yn
            z += h
        data = {k: np.array([r[k] for r in rows]) for k in rows[0]}
        meta = dict(status=status, U=self.U, Aw=self.Aw, Qw=self.Qw, psi=self.psi, H=self.geo.H,
                    volume=self.geo.volume(), name=self.case.get("name", ""),
                    omega1=self.geo.omega1_deg, omega2=self.geo.omega2_deg,
                    z_melt=_first_z(data, "melted"))
        return Profile(data, meta)

    def _record(self, z, Y, src, melted) -> dict:
        row = {"z": z}
        for k in STATE:
            row[k] = float(Y[I[k]])
        row.update({f"fs_{k}": float(f) for k, f in zip(self.ore_names, Y[len(STATE):])})
        f = src["share"]
        if self.water:                             # the profile holds the real gas, with the steam s of the charge
            row.update({k: row[k] * f for k in ("x", "y", "w")}, s=1.0 - f)
        row.update(v=src["v"] * f, F=src["Fg"], rho=src["rhog"], N2=1 - row["x"] - row["y"] - row["w"] - src["v"] * f - row.get("s", 0.0),
                   D=self.geo.diameter(z), A=src["A"],
                   R1=src["R1"], R2=src["R2"], R3=src["R3"], R4=src["R4"], R5=src["R5"],
                   R6=src["R6"], R7=src["R7"], q3=src["q3"], q4=src["q4"], hp=src["hp"],
                   Cs=self.solid_heat(row["t"], row["fs"], row["fl"], row["rho_b"], melted)[0],
                   melted=float(melted))
        # heat-capacity flows of burden and gas [kcal/hr K], the denominators of Eqs. (66)-(67),
        # and the heat of all reactions (gas + solid share) [kcal/m3 hr]
        Cs, dCs = pr.solid_cp(row["t"], *self.Cs_ab)
        row.update(Wm=row["rho_b"] * self.Fs * (Cs + row["t"] * dCs),
                   Wg=src["rhog"] * src["Fg"] * (src["C"] + row["T"] * src["dC"]),
                   qchem=src["q1"] + src["q4"])
        return row


def shoot_top_gas_temperature(case: dict, kin: dict, T_target: float | None = None,
                              lo: float = 420.0, hi: float = 1000.0, tol: float = 1e-7,
                              dz: float | None = None, max_iter: int = 60):
    """Find the top gas temperature T0 for which the gas reaches T_target at tuyere level.

    Integrating the counter-current bed from the top is very sensitive to T0
    (small changes either freeze the profile in the thermal reserve zone or make it
    run away). The paper closes the problem by adjusting conditions until the
    tuyere-level temperatures agree with the overall heat balance (Sec. III-1,
    steps 1-3). Here that closure is done by bisection on T0.
    Returns ``(T0, profile, history)``.
    """
    import copy
    T_target = T_target or case["operation"]["T_tuyere_gas"]
    history = []

    def run_with(T0):
        c = copy.deepcopy(case)
        c["top"]["T0"] = T0
        try:
            prof = Furnace1D(c, kin).solve(dz=dz, T_abort=T_target + 600.0)
        except (ZeroDivisionError, OverflowError, ValueError):     # runaway inside one step
            history.append((T0, float("inf")))
            return None, float("inf")
        ok = prof.meta["status"] == "ok"
        Tend = float(prof["T"][-1]) if ok else float("inf")
        history.append((T0, Tend))
        return prof, Tend

    best = None
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        prof, Tend = run_with(mid)
        if prof is not None and (best is None or abs(Tend - T_target) < abs(best[2] - T_target)):
            best = (mid, prof, Tend)
        if Tend > T_target:
            hi = mid
        else:
            lo = mid
        if hi - lo < tol:
            break
    T0, prof, _ = best
    prof.meta.update(shooting=dict(T0=T0, T_target=T_target, iterations=len(history)))
    return T0, prof, history


def _first_z(data, key):
    idx = np.nonzero(data[key] > 0.5)[0]
    return float(data["z"][idx[0]]) if len(idx) else None


def simulate(furnace: str = "A", overrides: dict | None = None,
             kinetics_overrides: dict | None = None, closure: str | None = None,
             dz: float | None = None, tol: float = 1e-6) -> Profile:
    """Main entry point.

    closure = "shoot_T0" (default): adjust the top gas temperature T0 so that the gas
              reaches ``operation.T_tuyere_gas`` at tuyere level (paper's step 1-3).
    closure = "fixed_T0": integrate from the top with T0 exactly as in the data file.
    """
    case, kin = load_case(furnace, overrides, kinetics_overrides)
    closure = closure or case.get("options", {}).get("closure", "shoot_T0")
    if closure == "shoot_T0":
        _, prof, _ = shoot_top_gas_temperature(case, kin, dz=dz, tol=tol)
    else:
        prof = Furnace1D(case, kin).solve(dz=dz)
    prof.meta["closure"] = closure
    prof.meta["T0_used"] = float(prof["T"][0])
    return prof


def run(furnace: str = "A", overrides: dict | None = None,
        kinetics_overrides: dict | None = None, **solve_kw) -> Profile:
    """Convenience: load data files, build the model and integrate."""
    case, kin = load_case(furnace, overrides, kinetics_overrides)
    return Furnace1D(case, kin).solve(**solve_kw)
