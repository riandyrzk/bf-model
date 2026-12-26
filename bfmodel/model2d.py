"""2D axisymmetric (r, z) steady-state model of the blast furnace, stock line -> tuyere level.

The local physics is the same as the 1D model (Muchi 1967): the rates R1..R7 from
``kinetics.py``, the heats of reaction, the gas-solid heat transfer (Eq. 81) and the
Ergun law (Eq. 74). What changes is the transport:

* Gas: flows up through the bed in r and z. Its path follows the vector form of the
  Ergun equation, -grad p = (alpha + beta |G|) G, with total moles conserved
  (sources from the reactions). The gas therefore picks its way through the more
  permeable parts of the burden.
* Solids: descend as plug flow along lines r/R(z) = const (each radial column is a
  stream tube). The ore/coke ratio can vary with radius (burden distribution).
* Heat and species: finite volumes, first-order upwind in the flow direction, gas
  and solid energy solved together, small radial dispersion of heat.
* Boundaries are put where the material enters: solids at the stock line (t0, fs = 0),
  gas at the tuyere level (T = T_tuyere_gas, composition from the blast). No shooting
  on the top gas temperature is needed; T0 is a result.

The coupled nonlinear system is solved by Picard iteration: rates from the current
state (under-relaxed) -> gas flow -> gas species -> water-gas shift -> energy -> solid
conversion. Grid: ``nz`` rows of equal height, ``nr`` columns of equal width in r/R.
Index convention: arrays are (nz, nr); row 0 is at the stock line, column 0 at the axis.
"""
from __future__ import annotations

import copy
import math
import time
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from . import enthalpy as en
from . import kinetics as kn
from . import kinetics_vec as kv
from . import moisture as mo
from . import properties as pr
from .config import load_case
from .geometry import ShaftGeometry
from .model1d import Furnace1D, simulate
from .specific_heat import coke_and_ore

DEFAULTS_2D = dict(
    nr=8,                 # radial columns
    dz=0.2,               # row height [m]
    max_iter=800,
    tol_T=1.0,            # K, change per iteration for convergence
    tol_f=5e-4,           # change in fs, x, y per iteration
    relax=0.1,            # under-relaxation of the reaction rates
    relax_T=0.4,          # under-relaxation of the temperatures
    damp_after=60,
    max_step_T=40.0,      # K: largest temperature change of a cell in one iteration       # after this many iterations the relaxation factors shrink slowly
    t_solution_loss=1273.0,  # K: above this solid temperature CO2 and H2O are gasified by coke at once  # ASSUMED
    sl_window=20.0,       # K: width of that switch (and of the melting switch, melt_window)
    melt_window=20.0,
    init="1d",            # "1d": start from the 1D shooting solution; "linear"
    bosh_gas="blast",     # "blast": gas at tuyere level from blast (O2 -> CO, H2O -> CO + H2)
    Pe_r_heat=10.0,       # radial Peclet number for gas heat dispersion   # ASSUMED
    k_solid_eff=5.0,      # effective radial conductivity of the burden [kcal/m hr K]  # ASSUMED
    ore_profile={"r": [0.0, 1.0], "rel": [1.0, 1.0]},     # relative ore share vs r/R (1 = uniform)
    layered_voids=False,  # True: ore and coke layers with their own void and size (Dong et al. 2010, Table V)
    cz_softening=False,   # True (with layered_voids): ore layers lose void/size in the cohesive zone (Dong 2010);
                          # EXPERIMENTAL: strong feedback, may not converge, raises the pressure drop
    gas_flow="mixed",     # "mixed": one bed with the calibrated void (Muchi 1967); "layers": sloping ore and coke layers and a
                          # cohesive zone as in Yagi et al., Trans. ISIJ 22 (1982) 884; bed properties: LAYER_BED
                          # "explicit": every ore layer and coke layer has its own cells (settings: layer_stack)
    layer_stack=None,     # {"pair_height": m of one ore + coke pair at the stock line, "phase": 0..1}; gas_flow = "explicit" only
    layer_angles=None,    # {"ore": deg, "coke": deg}: surface angles at the stock line; they set the radial ore share
    layers={},            # changes to LAYER_BED. "layers" replaces layered_voids and cz_softening
    burden_flow="plug",   # "plug": every column sinks at the speed of the stock line, molten ore included (Muchi 1967); "potential": solids flow to
                          # the raceway around a deadman and the melt is a separate liquid; "columns": separate liquid only. See burden.py
    liquid={},            # changes to burden.LIQUID
    coke_heat=False,      # True (burden_flow != "plug"): coke and ore each with their own specific heat, see specific_heat.coke_and_ore; False: both
                          # with the mean of the burden (Muchi 1967)
    raceway_depth=None,   # m: gas enters only through the annulus R1 - depth .. R1 at tuyere level (raceway);
                          # None = whole cross-section (as in Muchi's 1D model). Measured depth: 1.35 m
                          # (1.05-1.65 m), Wei & Chen, ISIJ Int. 55 (2015) 586 (Baosteel No. 3 BF)
    descent_profile={"r": [0.0, 1.0], "rel": [1.0, 1.0]},  # relative burden descent velocity vs r/R
    gas_T_profile={"r": [0.0, 1.0], "rel": [1.0, 1.0]},    # relative gas T at tuyere level vs r/R
    coke_size_profile={"r": [0.0, 1.0], "rel": [1.0, 1.0]},  # coke diameter vs r/R, times burden.dc
    # gas-solid heat transfer: h = factor (2 + 0.6 (Re_factor Re)^0.5 Pr^(1/3)) k / dp, with the factor going linearly to
    # factor_hot between the two temperatures of t_range. The defaults are Eq. 81 of Muchi (1967); Shen et al. (2015): 0.2, 9, 0.02
    # fusion_of: "all": factor_hot holds for the whole bed; "ore": only for the share of the ore, coke keeps `factor` (burden_flow != "plug")
    # factor_coke: own factor for the share of the coke, at every temperature (with fusion_of = "ore"); None: `factor`
    heat_data="1967",     # "1967": specific heats and heats of reaction as printed by Muchi (1967); "corrected": heat contents above 25 C, see
                          # enthalpy.py (contains the heat of fusion over latent_range, latent_heat is then not used)
    shift="equilibrium",  # water-gas shift CO + H2O = CO2 + H2: at once to equilibrium (Muchi 1967), "kinetic": rate equation of Yagi & Muchi (1970),
                          # measured without ore, or "ore": that rate plus the one on iron and iron oxides (kinetics_vec.shift_on_ore)
    hearth_gas=False,     # True (heat_data = "corrected"): the CO made below the tuyeres joins the gas: from the FeO that is left there, and operation.side_CO
                          # [kmol/hr] from Si, Mn and P. It enters with the gas of the tuyeres, at the temperature of the hot metal
    latent_heat=False,    # True: melting the ore takes operation.sum_latent [kcal/hr], evenly over latent_range (enthalpy method)
    latent_range=[1473.0, 1673.0],
    heat_exchange=dict(factor=1.0, Re_factor=1.0, factor_hot=None, t_range=[1473.0, 1673.0], fusion_of="all", factor_coke=None),
)

LAYER_BED = dict(         # layered gas flow of Yagi, Takeda & Omori (1982)
    # voids: Ichikawa et al., ISIJ Int. 57 (2017) 254, Sec. 4.1.2: ore layer measured (0.28, no mixed coke), coke layer 0.42 with shape
    # factor 0.785 (after Yamada et al. 1974). Yagi et al. (1982), Table 2, use 0.36 and 0.45 / 0.90: half the pressure drop in the shaft
    void_ore=0.28, void_coke=0.42, phi_coke=0.785,
    void_cohesive=0.10, phi_ore=0.84,                                   # Yagi et al. (1982), Table 2
    size_cohesive=1.0,               # ore size at the end of the cohesive zone / at the start (Dong et al. 2010: 0.4)
    f_equal=0.50, f_flat=0.83,       # share of the height at which both slopes are equal / the layers are flat (18 and 10 m there)
    t_soft=1473.0,                   # K, start of the cohesive zone (Dong et al. 2010); it ends at t_melt
    relax=0.05)                      # per iteration, for the permeability

VARS = ["T", "t", "fs", "fl", "x", "y", "w", "v", "p", "rho_b", "G", "Nz", "Nr",
        "R1", "R2", "R3", "R4", "R5", "R6", "R7", "q3", "q4", "melted"]


@dataclass
class Field2D:
    """Result of a 2D run. ``data[name]`` is an (nz, nr) array at the cell centres."""
    data: dict[str, np.ndarray]
    z: np.ndarray          # (nz,) cell-centre depth below stock line [m]
    xi: np.ndarray         # (nr,) cell-centre r/R
    R: np.ndarray          # (nz,) furnace radius at z
    area_frac: np.ndarray  # (nr,) share of the cross-section of each column
    meta: dict = field(default_factory=dict)

    def __getitem__(self, k: str) -> np.ndarray:
        return self.data[k]

    @property
    def r(self) -> np.ndarray:
        return self.xi[None, :] * self.R[:, None]

    def mean(self, name: str, weight: str = "area") -> np.ndarray:
        """Cross-section mean along z. weight = "area" or "gas" (gas molar flow, for T, x, y, w, v)."""
        a = self.area_frac[None, :] * np.ones_like(self.data[name])
        if weight == "gas":
            a = a * np.maximum(self.data["Nz"], 0.0)
        return np.sum(self.data[name] * a, axis=1) / np.sum(a, axis=1)

    def mean_profile(self):
        """1D-like profile (cross-section means) for comparison with the 1D model and the paper."""
        from .model1d import Profile
        d = {"z": self.z}
        for k in ("T", "x", "y", "w", "v", *(("s",) if "s" in self.data else ())):
            d[k] = self.mean(k, "gas")
        for k in ("t", "fs", "fl", "p", "rho_b", "R1", "R2", "R3", "R4", "R5", "R6", "R7", *(f"fs_{o}" for o in self.meta.get("ores", {}))):
            d[k] = self.mean(k)
        return Profile(d, dict(self.meta))

    def to_frame(self):
        import pandas as pd
        nz, nr = self.data["T"].shape
        cols = {"z": np.repeat(self.z, nr), "r_over_R": np.tile(self.xi, nz),
                "r": self.r.ravel()}
        for k, v in self.data.items():
            cols[k] = v.ravel()
        return pd.DataFrame(cols)

    def to_csv(self, path: str) -> None:
        self.to_frame().to_csv(path, index=False)


def _profile(spec: dict, xi: np.ndarray) -> np.ndarray:
    return np.interp(xi, np.asarray(spec["r"], float), np.asarray(spec["rel"], float))


class Furnace2D:
    """2D axisymmetric steady-state model, built on the same data files as the 1D model."""

    def __init__(self, case: dict, kin: dict, settings: dict | None = None):
        self.case, self.kin = case, kin
        s = dict(DEFAULTS_2D)
        s.update(case.get("model2d", {}) or {})
        s.update(settings or {})
        self.s = s
        if s["gas_flow"] not in ("mixed", "layers", "explicit"):
            raise ValueError(f'gas_flow must be "mixed", "layers" or "explicit", not {s["gas_flow"]!r}')
        if s["burden_flow"] not in ("plug", "columns", "potential"):
            raise ValueError(f'burden_flow must be "plug", "columns" or "potential", not {s["burden_flow"]!r}')
        if s["burden_flow"] != "plug" and s["gas_flow"] != "layers":
            raise ValueError('burden_flow = "columns" and "potential" need gas_flow = "layers"')
        if s["burden_flow"] == "potential" and not s["raceway_depth"]:
            raise ValueError('burden_flow = "potential" needs a raceway (raceway_depth)')
        fusion = s["heat_exchange"].get("fusion_of", "all")
        if fusion not in ("all", "ore") or (fusion == "ore" and s["burden_flow"] == "plug"):
            raise ValueError('heat_exchange.fusion_of must be "all" or "ore"; "ore" needs burden_flow = "columns" or "potential"')
        if s["heat_data"] not in ("1967", "corrected"):
            raise ValueError(f'heat_data must be "1967" or "corrected", not {s["heat_data"]!r}')
        if s["shift"] not in ("equilibrium", "kinetic", "ore"):
            raise ValueError(f'shift must be "equilibrium", "kinetic" or "ore", not {s["shift"]!r}')
        self.true_heat = s["heat_data"] == "corrected"
        if s["hearth_gas"] and not self.true_heat:
            raise ValueError('hearth_gas needs heat_data = "corrected"')
        if self.true_heat:
            self.kin = {**kin, "heats": {**kin["heats"], **en.reaction_heats()}}
        self.m1 = Furnace1D(case, kin)          # shared constants: env, psi, U, top state
        self.geo = ShaftGeometry.from_dict(case["geometry"])
        self.opts = self.m1.opts
        op, bu, asu = case["operation"], case["burden"], case["assumed"]
        self._grid(int(s["nr"]), float(s["dz"]))

        # ---- radial burden distribution (per column)
        nr = self.nr
        void = asu["void"]
        phiL = bu["vol_frac_limestone"]
        phiC = bu["vol_frac_coke"]
        phiO = 1.0 - phiC - phiL
        m = _profile(s["ore_profile"], self.xi_c)
        if s["layer_angles"]:
            m = m * self._ore_share_from_angles(phiO + phiL)
        # a column with no ore at all (central coke) would divide by zero in the conversion;
        # keep 1 % of the mean ore share there (numerical floor, recorded in the README)
        m = np.maximum(m, 0.01)
        m = m / np.sum(self.af * m)                     # keep the total ore charged
        phiC_j = 1.0 - phiL - phiO * m
        if np.any(phiC_j <= 0.02):
            raise ValueError("ore_profile leaves (almost) no coke in some column")
        d_ore = (6.0 * (1 - void) * phiO / (math.pi * bu["N_ore"])) ** (1 / 3)
        dc_j = bu["dc"] * _profile(s["coke_size_profile"], self.xi_c)
        if s["layered_voids"] and np.ptp(dc_j) > 0:
            raise ValueError("layered_voids works with one coke size only; use gas_flow = 'layers' with coke_size_profile")
        sauter = lambda po, pc, dc: po / d_ore + pc / dc + phiL / bu["dL"]  # noqa: E731
        dp_j = bu["dp"] * sauter(phiO, phiC, bu["dc"]) / sauter(phiO * m, phiC_j, dc_j)
        # the coke mass matters for the corrected heat balance: 479 kg/m3 of coke layer (Table 1), not the assumed 700
        rho_coke_bulk = (en.coke_bulk(case) if self.true_heat else (1 - void) * asu["rho_coke"]) * phiC
        rho_b0_j = rho_coke_bulk * phiC_j / phiC + (op["rho_b0"] - rho_coke_bulk) * m
        self.m_ore, self.dp_j, self.phiC_j = m, dp_j, phiC_j
        self.rho_ore_j = rho_b0_j - rho_coke_bulk * phiC_j / phiC              # ore and limestone [kg/m3 bed]
        self._layer_factors(d_ore, bu["dc"], phiO * m, phiC_j, phiL, phiO, phiC, void, bu["dp"])
        self._lay = {**LAYER_BED, **s["layers"]}
        self._lay_d = (d_ore, dc_j, phiO * m + phiL)           # sizes and ore-layer share of the bed volume
        self._lay_K = None
        self.fo_cell = self._stack() if s["gas_flow"] == "explicit" else None
        self.env = []
        for j in range(nr):
            e = dict(self.m1.env)
            e.update(N_ore=bu["N_ore"] * m[j], dp=dp_j[j], dc=dc_j[j],
                     N_coke=self.m1.env["N_coke"] * phiC_j[j] / phiC * (bu["dc"] / dc_j[j]) ** 3)
            self.env.append(e)
        self.ore_names, self.ore_share = self.m1.ore_names, self.m1.ore_share     # several ores: names and shares of the iron
        # their rate parameters: numbers per m3 follow the ore share of the column
        self.ore_env = [{**e, "N_ore": e["N_ore"] * m[None, :]} for e in self.m1.ores]
        dsc = _profile(s["descent_profile"], self.xi_c)
        dsc = dsc / np.sum(self.af * dsc)
        self.Fs_j = op["Fs"] * self.af * dsc            # m3(bed)/hr through each column
        self.cH0_j = op["cH0"] * m
        self.cL0_j = op["cL0"] * np.ones(nr)
        self.rho_b0_j = rho_b0_j
        if self.true_heat:
            share_C = case["mass_balance"]["compositions"]["coke"]["C"]
            C = rho_coke_bulk * phiC_j / phiC * self.Fs_j * share_C
            fe2, lime = self.cH0_j * self.Fs_j, self.cL0_j * self.Fs_j
            rest = rho_b0_j * self.Fs_j - C - fe2 * 159.70 - lime * 100.09
            self.stock = en.Burden(fe2, lime, C, rest, en.gangue_shares(case), s["latent_range"])
        self.void = void
        self.Pr = asu["Pr"]
        self.Cs_ab = self.m1.Cs_ab
        self.t_melt = self.m1.t_melt
        self.U, self.Twe = self.m1.U, self.m1.Twe
        self.burden = None
        self._water(op.get("burden_water"), phiC)

        # ---- boundary values
        top = self.m1.top
        self.t0, self.p_top = top["t"], top["p"]
        self.fs0 = float(top["fs"])                     # reduction of the ore as charged (FeO in the ore)
        self.T_in = op["T_tuyere_gas"] * _profile(s["gas_T_profile"], self.xi_c)
        psi = self.m1.psi
        if s["bosh_gas"] == "blast":
            # raceway: O2 + 2C -> 2CO, H2O + C -> CO + H2; all hydrogen (psi, from the top gas as in
            # the 1D model, includes oil) arrives as H2. Moisture from humidity; without it, psi.
            N2 = self.m1.N2                             # Nm3/hr (79 % of dry air; coal nitrogen)
            if op.get("humidity") is not None:
                H2O = op["humidity"] * op.get("Fb_wet", op["Fb"]) * 60.0 / 18.0 * 22.4 / 1000.0
            else:
                H2O = psi
            CO = 2.0 * 60.0 * op.get("O2_blast", 0.21) * op["Fb"] + H2O + op.get("CO_injected", 0.0)
            F = N2 + CO + psi
            self.gas_in = dict(F=F, x=CO / F, y=0.0, w=psi / F, v=0.0)
        else:                                           # dict with F, x, y, w, v
            self.gas_in = dict(s["bosh_gas"])
        if s["burden_flow"] != "plug":
            from .burden import Burden
            self.burden = Burden(self)

    # ------------------------------------------------------------------ water of the charge (moisture.py)
    def _water(self, water: dict | None, phiC: float):
        """W_j: free water that enters each column [kg/hr]; None without water. It follows the ore, coke and limestone of the column."""
        water = {k: v for k, v in (water or {}).items() if v > 0}
        self.W_j, self.dry = None, None
        if not water:
            return
        self.dry_range = mo.drying_range(self.opts)
        W = 0.0
        for k, v in water.items():
            a = self.Fs_j * (self.phiC_j / phiC if k == "coke" else 1.0 if k == "limestone" else self.m_ore)
            W = W + v * a / a.sum()
        self.W_j = W

    def _drying(self, t: np.ndarray) -> dict:
        """Share of the water gone at the outlet of each cell (g = s0 + ds t) and the steam set free in it [kg/hr].

        The water sinks straight down with its column, also with burden_flow: it is gone long before the solids turn sideways."""
        lo, hi = self.dry_range
        own = mo.evaporated(t, self.dry_range)
        g = np.maximum.accumulate(own, axis=0)                  # steam does not condense again
        ds = np.where((t > lo) & (t < hi) & (own >= g), 1.0 / (hi - lo), 0.0)
        return dict(g=g, ds=ds, s0=g - ds * t, steam=self.W_j[None, :] * np.diff(g, axis=0, prepend=0.0))

    def _drying_heat(self, st: dict, add, bvec: np.ndarray):
        """Heat of drying in the energy equations: out of the solids, with the steam into the gas; linearised at the old t."""
        N, nr, ii, d, t = self.N, self.nr, np.arange(self.N), self.dry, st["t"]
        steam = (lambda a: en.h_gas("H2O", a) / mo.M_H2O) if self.true_heat else mo.steam_heat
        L = (self.W_j[None, :] * (mo.LATENT + steam(t) - steam(mo.T_REF))).ravel()
        ds, s0 = d["ds"].ravel(), d["s0"].ravel()
        up = ii[nr:]
        add(ii + N, ii + N, L * ds)
        bvec[N:2 * N] -= L * s0
        add(up + N, up - nr + N, -L[up] * ds[up - nr])
        bvec[up + N] += L[up] * s0[up - nr]
        bvec[:N] += (d["steam"] * steam(t)).ravel()

    def _h2o(self, st: dict):
        """All water vapour: v (takes part in the reactions) + s (steam from the charge)."""
        return st["v"] if self.W_j is None else st["v"] + st["s"]

    # ------------------------------------------------------------------ grid
    def _grid(self, nr: int, dz: float):
        g = self.geo
        nz = int(math.ceil(g.H / dz))
        self.nz, self.nr, self.N = nz, nr, nz * nr
        zf = np.linspace(0.0, g.H, nz + 1)
        self.zf, self.zc = zf, 0.5 * (zf[1:] + zf[:-1])
        self.dz = zf[1] - zf[0]
        self.xi_f = np.linspace(0.0, 1.0, nr + 1)
        self.xi_c = 0.5 * (self.xi_f[1:] + self.xi_f[:-1])
        self.af = np.diff(self.xi_f ** 2)                 # area share of each column
        Rf = np.array([g.radius(z) for z in zf])
        Rc = np.array([g.radius(z) for z in self.zc])
        self.Rf, self.Rc = Rf, Rc
        # row volume, exact for a piecewise-linear profile (section corners may fall inside a row)
        zz = np.union1d(np.linspace(0.0, g.H, 8 * nz + 1), g.zp)
        Rz = np.interp(zz, g.zp, g.Dp) / 2
        cum = np.r_[0.0, np.cumsum(math.pi * np.diff(zz) / 3 * (Rz[:-1] ** 2 + Rz[:-1] * Rz[1:] + Rz[1:] ** 2))]
        Vrow = np.diff(np.interp(zf, zz, cum))
        self.V = Vrow[:, None] * self.af[None, :]
        self.Ah = math.pi * Rf[:, None] ** 2 * self.af[None, :]          # (nz+1, nr) horizontal faces
        # gas inlet at tuyere level: share of each bottom face inside the raceway annulus
        depth = self.s.get("raceway_depth")
        if depth is None or depth <= 0 or depth >= Rf[-1]:
            self.w_in = np.ones(nr)
        else:
            x0 = (1.0 - depth / Rf[-1]) ** 2                              # (r/R)^2 at the raceway tip
            lo, hi = self.xi_f[:-1] ** 2, self.xi_f[1:] ** 2
            self.w_in = np.clip((hi - np.maximum(lo, x0)) / (hi - lo), 0.0, 1.0)
        self.Ar = 2 * math.pi * self.xi_f[None, 1:-1] * Rc[:, None] * self.dz   # (nz, nr-1) radial faces
        self.dr = (self.xi_c[1:] - self.xi_c[:-1])[None, :] * Rc[:, None]     # (nz, nr-1)
        self.Awall = math.pi * 2 * Rc * self.dz                              # as in 1D: pi D dz
        idx = np.arange(self.N).reshape(nz, nr)
        self.idx = idx
        # internal faces: vertical (upper cell, lower cell) and radial (inner, outer)
        self.fv = (idx[:-1, :].ravel(), idx[1:, :].ravel())
        self.fr = (idx[:, :-1].ravel(), idx[:, 1:].ravel())

    # ------------------------------------------------------------------ initial state
    def initial_state(self) -> dict:
        nz, nr = self.nz, self.nr
        z = self.zc
        st = {}
        if self.s["init"] == "1d":
            prof = simulate_1d_for_init(self.case, self.kin)
            for k in ("T", "t", "fs", "fl", "x", "y", "w", "v", "p"):
                st[k] = np.repeat(np.interp(z, prof.z, prof[k])[:, None], nr, axis=1)
            if self.ore_names:
                st["fs_o"] = np.stack([np.repeat(np.interp(z, prof.z, prof[f"fs_{k}"])[:, None], nr, axis=1) for k in self.ore_names])
            for k in ("R1", "R2", "R3", "R4", "R5", "R6", "R7"):
                st[k] = np.repeat(np.interp(z, prof.z, prof[k])[:, None], nr, axis=1)
            if self.W_j is not None:
                st["s"] = np.repeat(np.interp(z, prof.z, prof["s"])[:, None], nr, axis=1)
            st["T"][-1, :] = self.T_in
        else:
            top = self.m1.top
            lin = lambda a, b: np.repeat((a + (b - a) * z / self.geo.H)[:, None], nr, axis=1)  # noqa: E731
            gi = self.gas_in
            st.update(T=lin(top["T"], gi and self.T_in.mean()), t=lin(top["t"], 1900.0),
                      fs=lin(0.0, 0.95), fl=lin(0.0, 1.0), x=lin(top["x"], gi["x"]),
                      y=lin(top["y"], 0.0), w=lin(top["w"], gi["w"]), v=lin(top["v"], 0.0),
                      p=lin(top["p"], top["p"] * 1.5))
            for k in ("R1", "R2", "R3", "R4", "R5", "R6", "R7"):
                st[k] = np.zeros((nz, nr))
            if self.W_j is not None:
                st["s"] = np.zeros((nz, nr))
        st["rho_b"] = np.repeat(self.rho_b0_j[None, :], nz, axis=0)
        # plug-flow estimate of the gas molar flux [Nm3/m2 hr]
        F = self.gas_in["F"]
        st["Nz"] = np.repeat((F / (math.pi * self.Rc ** 2))[:, None], nr, axis=1)
        st["Nr"] = np.zeros((nz, nr))
        st["melted"] = self._melt_fraction(st["t"])
        return st

    # ------------------------------------------------------------------ local physics
    def _melt_fraction(self, t: np.ndarray) -> np.ndarray:
        """Share of the ore that has melted (R1 -> R3). The paper switches at t_melt; on a
        finite grid this is spread over +/- melt_window/2 so that the iteration settles.
        Once melted, the ore stays melted further down the column."""
        W = max(float(self.s.get("melt_window", 20.0)), 1e-6)
        phi = np.clip((t - self.t_melt) / W + 0.5, 0.0, 1.0)
        return np.maximum.accumulate(phi, axis=0)

    def _env_arrays(self) -> dict:
        """Per-column env values as (1, nr) arrays (scalars stay scalars), for kinetics_vec."""
        if getattr(self, "_env_arr", None) is None:
            ea = {}
            for k, v0 in self.env[0].items():
                if isinstance(v0, (int, float, np.floating)):
                    col = np.array([float(e[k]) for e in self.env])
                    ea[k] = col[None, :] if np.any(col != col[0]) else float(v0)
                else:
                    ea[k] = v0
            self._env_arr = ea
        return self._env_arr

    def _rates(self, st: dict, t_shift: float = 0.0) -> dict:
        """Rates R1..R6 in every cell from the current state (same logic as Furnace1D.rates).
        All cells at once with numpy (kinetics_vec); tests check it equals kinetics.py."""
        if self.burden is not None:
            return self.burden.rates(st, t_shift)
        kin, o = self.kin, self.opts
        rho = pr.gas_density_std(st["y"], st["w"], self._h2o(st))
        G = rho * np.hypot(st["Nz"], st["Nr"])
        tt = st["t"] + t_shift
        phi = self._melt_fraction(tt)
        r5_melt = bool(o.get("r5_in_melt"))
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            raw = kv.rates(st["T"], tt, st["fs"], st["fl"], st["x"], st["y"], st["w"], st["v"],
                           st["p"], rho, G, self._env_arrays(), kin, o)
        if self.fo_cell is not None:
            # the ore reacts in the ore layers and the coke in the coke layers; where the ore has melted only coke is left, everywhere
            fo = self._lay_d[2][None, :]
            ore, coke = self.fo_cell / fo, (1.0 - self.fo_cell) / (1.0 - fo)
            coke = coke + phi * (1.0 - coke)
            for k, share in (("R1", ore), ("R5", ore), ("R4", ore), ("R2", coke), ("R6", coke)):
                raw[k] = raw[k] * share
        if self.ore_names:
            r1, r5 = self.ore_rates(st, tt, st["fs_o"], rho, G)
            if self.fo_cell is not None:
                r1, r5 = r1 * ore, r5 * ore
            left = self._oxygen_left(st["fs_o"])                 # the melt is common to all ores
            r1, r5 = (1.0 - phi) * r1, (1.0 - phi) * r5 + (phi * raw["R5"] * left if r5_melt else 0.0)
            return {"R1": r1.sum(axis=0), "R5": r5.sum(axis=0), "R1o": r1, "R5o": r5,
                    "R3": np.where((st["fs"] >= 1.0) | (phi <= 0.0), 0.0, phi * raw["R3"]), "R2": raw["R2"],
                    "R4": np.where(st["fl"] >= 1.0, 0.0, raw["R4"]), "R6": raw["R6"], "phi": phi}
        done = st["fs"] >= 1.0
        f5 = np.ones_like(phi) if r5_melt else (1.0 - phi)
        out = {
            "R1": np.where(done | (phi >= 1.0), 0.0, (1.0 - phi) * raw["R1"]),
            "R3": np.where(done | (phi <= 0.0), 0.0, phi * raw["R3"]),
            "R5": np.where(done | (f5 <= 0.0), 0.0, f5 * raw["R5"]),
            "R2": raw["R2"],
            "R4": np.where(st["fl"] >= 1.0, 0.0, raw["R4"]),
            "R6": raw["R6"],
        }
        # (the CO2 / H2O closures are applied in the species march, see _species)
        out["phi"] = phi
        return out

    def ore_rates(self, st: dict, t, fs_o, rho, G) -> tuple[np.ndarray, np.ndarray]:
        """R1 and R5 of every ore, (ores, nz, nr), each with its own degree of reduction."""
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            r = [kv.ore_rates(st["T"], t, f, st["x"], st["y"], st["w"], st["v"], st["p"], rho, G, e, self.kin, self.opts)
                 for f, e in zip(fs_o, self.ore_env)]
        return tuple(np.where(fs_o >= 1.0, 0.0, np.stack([q[i] for q in r])) for i in (0, 1))

    def _oxygen_left(self, fs_o) -> np.ndarray:
        """Share of every ore in the oxygen that is still in the ores."""
        left = self.ore_share.reshape(-1, *([1] * (np.ndim(fs_o) - 1))) * np.maximum(1.0 - fs_o, 0.0)
        return left / np.maximum(left.sum(axis=0), 1e-30)

    def _rates_loop(self, st: dict, t_shift: float = 0.0) -> dict:
        """Rates R1..R6 in every cell from the current state (same logic as Furnace1D.rates)."""
        nz, nr = self.nz, self.nr
        kin, o = self.kin, self.opts
        out = {k: np.zeros((nz, nr)) for k in ("R1", "R2", "R3", "R4", "R5", "R6")}
        rho = pr.gas_density_std(st["y"], st["w"], self._h2o(st))
        G = rho * np.hypot(st["Nz"], st["Nr"])
        tt = st["t"] + t_shift
        phi = self._melt_fraction(tt)
        r5_melt = bool(o.get("r5_in_melt"))
        for i in range(nz):
            for j in range(nr):
                s = kn.LocalState(T=st["T"][i, j], t=tt[i, j], fs=st["fs"][i, j], fl=st["fl"][i, j],
                                  x=st["x"][i, j], y=st["y"][i, j], w=st["w"][i, j], v=st["v"][i, j],
                                  p=st["p"][i, j], rho=rho[i, j], G=G[i, j])
                env = self.env[j]
                ph = phi[i, j]
                done = s.fs >= 1.0
                R1 = R3 = R5 = 0.0
                if not done:
                    if ph < 1.0:
                        R1 = (1.0 - ph) * kn.rate_R1(s, env, kin, o)
                    if ph > 0.0:
                        R3 = ph * kn.rate_R3(s, env, kin, o)
                    f5 = 1.0 if r5_melt else (1.0 - ph)
                    if f5 > 0.0:
                        R5 = f5 * kn.rate_R5(s, env, kin, o)
                R2 = kn.rate_R2(s, env, kin, o)
                R4 = 0.0 if s.fl >= 1.0 else kn.rate_R4(s, env, kin, o)
                R6 = kn.rate_R6(s, env, kin, o)
                # (the CO2 / H2O closures are applied in the species march, see _species)
                out["R1"][i, j], out["R3"][i, j] = R1, R3
                out["R2"][i, j], out["R4"][i, j], out["R5"][i, j], out["R6"][i, j] = R2, R4, R5, R6
        out["phi"] = phi
        return out

    def _limit_rates(self, R: dict):
        """March down each column: reduction and calcination in a cell cannot exceed what
        is left in the solids entering it. Returns fs, fl at the cell outlets."""
        if self.ore_names:
            self._limit_ores(R)
        nz = self.nz
        fs, fl = np.zeros((nz, self.nr)), np.zeros((nz, self.nr))
        fs_in, fl_in = np.full(self.nr, self.fs0), np.zeros(self.nr)
        capped = np.zeros((nz, self.nr), bool)
        kO = 3.0 * self.Fs_j * self.cH0_j
        kL = self.Fs_j * self.cL0_j
        for i in range(nz):
            V = self.V[i]
            tot = R["R1"][i] + R["R3"][i] + R["R5"][i]
            cap = kO * np.maximum(1.0 - fs_in, 0.0) / V
            fac = np.where(tot > cap, cap / np.maximum(tot, 1e-30), 1.0)
            capped[i] = tot > cap
            for k in ("R1", "R3", "R5"):
                R[k][i] = R[k][i] * fac
            capL = kL * np.maximum(1.0 - fl_in, 0.0) / V
            R["R4"][i] = np.minimum(R["R4"][i], capL)
            fs_in = np.minimum(fs_in + V * (R["R1"][i] + R["R3"][i] + R["R5"][i]) / kO, 1.0)
            fl_in = np.minimum(fl_in + V * R["R4"][i] / kL, 1.0)
            fs[i], fl[i] = fs_in, fl_in
        R["_capped"] = capped | R.pop("_capped", False)
        return fs, fl

    def _limit_ores(self, R: dict):
        """The same cap for R1 and R5 of every ore by itself; the total R1 and R5 follow. R3 is capped by _limit_rates."""
        kO = 3.0 * self.Fs_j * self.cH0_j * self.ore_share[:, None]
        f = np.full(kO.shape, self.fs0)
        capped = np.zeros((self.nz, self.nr), bool)
        for i in range(self.nz):
            V = self.V[i]
            left = np.maximum(1.0 - f, 0.0) * kO / V
            tot = R["R1o"][:, i] + R["R5o"][:, i]
            fac = np.where(tot > left, left / np.maximum(tot, 1e-30), 1.0)
            capped[i] = np.any(tot > left * (1 + 1e-12), axis=0)
            for k in ("R1o", "R5o"):
                R[k][:, i] = R[k][:, i] * fac
            left = left - tot * fac
            all_left = left.sum(axis=0)
            r3 = np.minimum(R["R3"][i], all_left) * left / np.maximum(all_left, 1e-30)
            f = np.minimum(f + V * (tot * fac + r3) / kO, 1.0)
        R["R1"], R["R5"], R["_capped"] = R["R1o"].sum(axis=0), R["R5o"].sum(axis=0), capped

    def _ore_conversion(self, R: dict) -> np.ndarray:
        """Degree of reduction of every ore at the cell outlets."""
        kO = 3.0 * self.Fs_j * self.cH0_j * self.ore_share[:, None]
        out, f = np.zeros_like(R["R1o"]), np.full(kO.shape, self.fs0)
        for i in range(self.nz):
            f = f + self.V[i] * (R["R1o"][:, i] + R["R5o"][:, i]) / kO
            left = np.maximum(1.0 - f, 0.0) * kO
            f = np.minimum(f + self.V[i] * R["R3"][i] * left / np.maximum(left.sum(axis=0), 1e-30) / kO, 1.0)
            out[:, i] = f
        return out

    def _solid_conversion(self, R: dict):
        fs = np.minimum(self.fs0 + np.cumsum(self.V * (R["R1"] + R["R3"] + R["R5"]), axis=0)
                        / (3.0 * self.Fs_j * self.cH0_j)[None, :], 1.0)
        fl = np.minimum(np.cumsum(self.V * R["R4"], axis=0) / (self.Fs_j * self.cL0_j)[None, :], 1.0)
        return fs, fl

    def _stage_heats(self, fs, t, fs_in=None):
        """Heats of R1 and R5 of an ore with degree of reduction fs at the cell outlets."""
        h = self.kin["heats"]
        # Heat of R1/R5 by reduction stage (paper). A cell whose conversion crosses a stage limit
        # gets the conversion-weighted mean of the stage heats (avoids a jump between iterations).
        b1, b2 = self.kin["stages"]["hem_mag"], self.kin["stages"]["mag_wus"]
        fa = fs_in if fs_in is not None else np.vstack([np.full((1, fs.shape[1]), self.fs0), fs[:-1]])
        fb = np.maximum(fs, fa + 1e-9)
        span = fb - fa
        w0 = np.clip(np.minimum(fb, b1) - fa, 0, None) / span
        w1 = np.clip(np.minimum(fb, b2) - np.maximum(fa, b1), 0, None) / span
        w2 = np.clip(fb - np.maximum(fa, b2), 0, None) / span
        dH1 = w0 * h["R1_hem_to_mag"] + w1 * h["R1_mag_to_wus"] + w2 * h["R1_wus_to_fe"]
        dH5 = w0 * h["R5_hem_to_mag"] + w1 * h["R5_mag_to_wus"] + w2 * h["R5_wus_to_fe"]
        if self.opts.get("wustite_unstable_heat"):
            low = (w0 < 1) & (t < 848.0)
            dH1 = np.where(low, w0 * h["R1_hem_to_mag"] + (1 - w0) * (h["R1_mag_to_wus"] + 3 * h["R1_wus_to_fe"]) / 4, dH1)
            dH5 = np.where(low, w0 * h["R5_hem_to_mag"] + (1 - w0) * (h["R5_mag_to_wus"] + 3 * h["R5_wus_to_fe"]) / 4, dH5)
        return dH1, dH5

    def _heat_sources(self, R: dict, st: dict):
        """q1 (to gas), q4 (to solid), q5 (solid mass lost) per m3 bed, as in Furnace1D.sources."""
        f, h = self.kin["heat_to_solid"], self.kin["heats"]
        if "R1o" in R:                                           # every ore at its own stage: mean heats weighted by the rates
            pairs = [self._stage_heats(q, st["t"], None if st.get("fs_in_o") is None else st["fs_in_o"][i]) for i, q in enumerate(st["fs_o"])]
            mean = lambda r, k: sum(a * p[k] for a, p in zip(r, pairs)) / np.where(r.sum(axis=0) > 0, r.sum(axis=0), 1.0)     # noqa: E731
            dH1, dH5 = mean(R["R1o"], 0), mean(R["R5o"], 1)
        else:
            dH1, dH5 = self._stage_heats(st["fs"], st["t"], st.get("fs_in"))
        terms = [(R["R1"], dH1, f["Ri"]), (R["R3"], h["R3"], f["Ri"]), (R["R2"], h["R2"], f["R2"]), (R["R4"], h["R4"], f["R4"]),
                 (R["R5"], dH5, f["R5"]), (R["R6"], h["R6"], f["R6"]), (R["R7"], h["R7"], f["R7"])]
        q1 = sum((1.0 - fk) * (-dH) * r for r, dH, fk in terms)
        q4 = sum(fk * (-dH) * r for r, dH, fk in terms)
        q5 = 16 * R["R1"] + 28 * R["R3"] + 12 * R["R2"] + 44 * R["R4"] + 16 * R["R5"] + 12 * R["R6"]
        return q1, q4, q5

    def _species_sources(self, R: dict):
        """Molar production in the gas [kgmol/m3 hr] of CO, CO2, H2, H2O (N2: none)."""
        S = dict(
            x=-R["R1"] + R["R3"] + 2 * R["R2"] + R["R6"] - R["R7"],
            y=R["R1"] - R["R2"] + R["R4"] + R["R7"],
            w=-R["R5"] + R["R6"] + R["R7"],
            v=R["R5"] - R["R6"] - R["R7"],
        )
        S["tot"] = S["x"] + S["y"] + S["w"] + S["v"]
        return S

    def _layer_factors(self, d_ore, d_coke, po, pc, pl, phiO, phiC, void, dp_mean):
        """Relative Ergun resistance of each column for layered burden (layered_voids=True).

        Ore (with limestone) and coke are charged in separate layers. Layer voidage from the
        correlations of Dong, Yu, Chew, Zulli, Metall. Mater. Trans. B 41 (2010) 330, Table V:
            ore:  eps = 0.403 (100 d_ore)^0.14,   coke: eps = 0.153 log10(d_coke) + 0.724   (d in m)
        Layers lie horizontally: in series for vertical flow (resistances add by layer thickness),
        in parallel for radial flow. Only the radial *distribution* comes from the layers: each
        factor is divided by its value for the uniform burden, so with a uniform burden the model
        keeps the calibrated single void (0.30) in the lumpy zone.
        In the cohesive zone (layered CZ of Dong et al. 2010) the ore layers soften: their voidage falls
        to 20 % and their size to 40 % of the initial values as the normalised shrinkage Sh* goes from
        0 to 1 (linear in Sh*, assumed); below the melting point the ore is gone and only coke remains
        (dripping zone). This is applied in _ergun from the current solid temperature.
        """
        nr = self.nr
        ones = np.ones(nr)
        self.fa_z = self.fb_z = self.fa_r = self.fb_r = ones
        self.eps_layers = None
        if not self.s.get("layered_voids"):
            return
        e_o = 0.403 * (100.0 * d_ore) ** 0.14
        e_c = 0.153 * math.log10(d_coke) + 0.724
        A = lambda e, d: (1 - e) ** 2 / (e ** 3 * d ** 2)    # noqa: E731  viscous term
        B = lambda e, d: (1 - e) / (e ** 3 * d)              # noqa: E731  inertial term
        def series_parallel(fo):
            fc = 1.0 - fo
            az, bz = fo * A(e_o, d_ore) + fc * A(e_c, d_coke), fo * B(e_o, d_ore) + fc * B(e_c, d_coke)
            ar = 1.0 / (fo / A(e_o, d_ore) + fc / A(e_c, d_coke))
            br = 1.0 / (fo / B(e_o, d_ore) + fc / B(e_c, d_coke))
            return az, bz, ar, br
        self._fo_j = (po + pl) / (po + pl + pc)              # ore-layer share of the bed volume
        fo_u = (phiO + pl) / (phiO + pl + phiC)                # same for the uniform burden
        self._sp = series_parallel
        self._az0, self._bz0, _, _ = series_parallel(fo_u)
        # the 2D model keeps dp_j in its own Ergun terms: remove that so the layers set the radial change
        self._corr_a = (self.dp_j / dp_mean) ** 2
        self._corr_b = self.dp_j / dp_mean
        self._layer_consts = (e_o, d_ore, e_c, d_coke, A, B)
        az, bz, ar, br = series_parallel(self._fo_j)
        self.fa_z, self.fb_z = az / self._az0 * self._corr_a, bz / self._bz0 * self._corr_b
        self.fa_r, self.fb_r = ar / self._az0 * self._corr_a, br / self._bz0 * self._corr_b
        self.eps_layers = dict(ore=e_o, coke=e_c, d_ore=d_ore, d_coke=d_coke)

    def _ore_share_from_angles(self, fo: float) -> np.ndarray:
        """Relative ore share of each column when ore and coke are charged with different surface angles.

        A steeper ore surface makes the ore layer thin in the centre and thick at the wall (Yagi et al. 1982, case 3).
        Layer thickness at radius r: mean +/- (tan a_ore - tan a_coke) (r - 2 R / 3)."""
        a = self.s["layer_angles"]
        ch = self.case.get("charge")
        if not ch:
            raise ValueError("layer_angles needs the `charge:` block (volumes per charge) of the furnace file")
        R = self.Rf[0]
        h = sum(float(q["vol"]) for q in ch["materials"].values()) / (math.pi * R ** 2)       # one ore + coke pair [m]
        d = (math.tan(math.radians(a["ore"])) - math.tan(math.radians(a["coke"]))) * R * (self.xi_c - 2.0 / 3.0)
        share = fo + d / h
        if np.any(share < 0.02) or np.any(share > 0.95):
            raise ValueError("with these layer angles the ore or coke layer vanishes at some radius; bring the two angles closer")
        return share / fo

    def _stack(self) -> np.ndarray:
        """(nz, nr) ore-layer share of every cell when the layers are followed one by one (gas_flow = "explicit").

        One pair = ore layer on top of its coke layer. Every pair keeps its volume on the way down (the burden sinks in plug flow),
        so the layers get thinner where the furnace gets wider. phase: where the pattern stands at the stock line; the burden
        moves by one pair as it goes from 0 to 1. A cell crossed by a boundary gets the exact share of each layer."""
        q = {"phase": 0.0, **(self.s["layer_stack"] or {})}
        if not q.get("pair_height", 0) > 0:
            raise ValueError('gas_flow = "explicit" needs layer_stack = {"pair_height": metres}')
        if self.s["layer_angles"]:
            raise ValueError('gas_flow = "explicit" works with flat layers; give the radial ore share with ore_profile')
        pair = q["pair_height"] * math.pi * self.Rf[0] ** 2 * self.af                         # m3 per column
        fo = self._lay_d[2][None, :]
        n = np.vstack([np.zeros((1, self.nr)), np.cumsum(self.V, axis=0)]) / pair + q["phase"]
        if np.diff(n, axis=0).max() > 0.5:
            raise ValueError("the rows are too high for these layers: use at least 2 rows per ore + coke pair (dz)")
        ore = np.floor(n) * fo + np.minimum(n - np.floor(n), fo)                              # ore above each level, in pairs
        return np.clip(np.diff(ore, axis=0) / np.diff(n, axis=0), 0.0, 1.0)

    def _layer_slope(self) -> np.ndarray:
        """tan of the slope of the layers in every row; they rise towards the wall and flatten on the way down."""
        a = self.s["layer_angles"] or {"ore": 0.0, "coke": 0.0}
        q, low, mean = self._lay, min(a.values()), (a["ore"] + a["coke"]) / 2
        f = self.zc / self.geo.H
        return np.tan(np.radians(np.interp(f, [0.0, q["f_equal"], q["f_flat"]], [mean, low, 0.0])))

    def _ergun_layers(self, st: dict, rho: np.ndarray):
        """Permeability of the layered bed: (vertical, radial, cross) [kg/m2 hr per kgf/m3], gas_flow = "layers" or "explicit".

        Ergun equation in each layer; across the layers the resistances add up, along them the permeabilities do.
        The layers are thinner than the furnace is wide, so the bed acts as one anisotropic medium turned by the slope."""
        q = self._lay
        d_o, d_c, fo = self._lay_d
        T, p, t = st["T"], st["p"], st["t"]
        rho_act = rho * (pr.T_STD / T) * (p / pr.P_STD)
        mu = pr.viscosity(T)
        s = self._layer_slope()[:, None]
        cos, sin = 1 / np.sqrt(1 + s * s), s / np.sqrt(1 + s * s)
        Gz, Gr = rho * st["Nz"], rho * st["Nr"]
        Gn, Gt = np.abs(Gz * cos - Gr * sin), np.abs(Gz * sin + Gr * cos)      # mean flow across and along the layers
        sh = np.clip((t - q["t_soft"]) / max(self.t_melt - q["t_soft"], 1e-6), 0.0, 1.0)
        void_coke = np.asarray(q["void_coke"], float)
        if self.burden is not None:
            fo, void_coke, d_c = self.burden.bed()
        else:
            fo = (np.broadcast_to(fo[None, :], t.shape) if self.fo_cell is None else self.fo_cell) * (1.0 - self._melt_fraction(t))              # molten: coke only
        eo = q["void_ore"] + (q["void_cohesive"] - q["void_ore"]) * sh
        self._void = fo * eo + (1.0 - fo) * void_coke                          # mean of the layers, for the gas velocity (gasflow.py)

        def ab(e, d):
            return (150.0 * (1 - e) ** 2 * mu / (pr.GC * e ** 3 * d ** 2 * rho_act), 1.75 * (1 - e) / (pr.GC * e ** 3 * d * rho_act))
        (ao, bo), (ac, bc) = ab(eo, d_o * q["phi_ore"] * (1.0 - (1.0 - q["size_cohesive"]) * sh)), ab(void_coke, d_c * q["phi_coke"])
        prev = self._lay_K
        # flow along the layers: the same pressure gradient in both, so the coke carries more of it
        ko, kc = (1.0 / (ao + bo * np.hypot(Gn, Gt)), 1.0 / (ac + bc * np.hypot(Gn, Gt))) if prev is None else prev[2:]
        kt = fo * ko + (1 - fo) * kc
        ko, kc = 1.0 / (ao + bo * np.hypot(Gn, Gt * ko / kt)), 1.0 / (ac + bc * np.hypot(Gn, Gt * kc / kt))
        new = [1.0 / (fo / ko + (1 - fo) / kc), fo * ko + (1 - fo) * kc, ko, kc]
        if prev is not None:
            w = q["relax"]
            new = [a ** (1 - w) * b ** w for a, b in zip(prev, new)]
        self._lay_K = new
        kn_, kt = new[:2]
        return kn_ * cos ** 2 + kt * sin ** 2, kn_ * sin ** 2 + kt * cos ** 2, (kt - kn_) * sin * cos

    def _ergun(self, st: dict, rho: np.ndarray):
        """Cell permeability K [kg/m2 hr per kgf/m3]: G = K |grad p| (Eq. 74 in vector form).
        Returns (K for vertical flow, K for radial flow); equal unless layered_voids is on. gas_flow = "mixed" only."""
        eps = self.void
        dp = self.dp_j[None, :]
        T, p = st["T"], st["p"]
        rho_act = rho * (pr.T_STD / T) * (p / pr.P_STD)
        mu = pr.viscosity(T)
        a = 150.0 * (1 - eps) ** 2 * mu / (pr.GC * eps ** 3 * dp ** 2 * rho_act)
        b = 1.75 * (1 - eps) / (pr.GC * eps ** 3 * dp * rho_act)
        G = rho * np.hypot(st["Nz"], st["Nr"])
        fa_z, fb_z, fa_r, fb_r = self._layer_fields(st["t"])
        Kz = 1.0 / (a * fa_z + b * fb_z * G)
        Kr = 1.0 / (a * fa_r + b * fb_r * G)
        return Kz, Kr

    def _layer_fields(self, t):
        """(nz, nr) Ergun factors; the cohesive and dripping zones change the ore layers (layered_voids)."""
        if self.eps_layers is None or not self.s.get("cz_softening"):
            return (self.fa_z[None, :], self.fb_z[None, :], self.fa_r[None, :], self.fb_r[None, :])
        e_o, d_o, e_c, d_c, A, B = self._layer_consts
        # the cohesive-zone permeability feeds back on the temperature: follow t slowly (relaxation)
        w = float(self.s.get("relax_layers", 0.1))
        prev = getattr(self, "_t_lay", None)
        t = t.copy() if prev is None or prev.shape != t.shape else prev + w * (t - prev)
        self._t_lay = t
        t_soft, t_melt = float(self.s.get("cz_t_soft", 1473.0)), float(self.t_melt)
        sh = np.clip((t - t_soft) / max(t_melt - t_soft, 1e-6), 0.0, 1.0)
        eo = e_o * (1.0 - 0.8 * sh)                  # down to 20 % of the initial voidage
        do = d_o * (1.0 - 0.6 * sh)                  # down to 40 % of the initial size
        fo = np.where(t >= t_melt, 0.0, self._fo_j[None, :] * np.ones_like(t))   # molten: coke only
        fc = 1.0 - fo
        Ao, Bo, Ac, Bc = A(eo, do), B(eo, do), A(e_c, d_c), B(e_c, d_c)
        az, bz = fo * Ao + fc * Ac, fo * Bo + fc * Bc
        ar = 1.0 / (fo / Ao + fc / Ac)
        br = 1.0 / (fo / Bo + fc / Bc)
        ca, cb = self._corr_a[None, :], self._corr_b[None, :]
        return az / self._az0 * ca, bz / self._bz0 * cb, ar / self._az0 * ca, br / self._bz0 * cb

    # ------------------------------------------------------------------ transport solves
    def _gradients(self):
        """Sparse d/dz (downward) and d/dr at the cell centres; one-sided at the edges."""
        if getattr(self, "_grad", None) is None:
            nz, nr, idx = self.nz, self.nr, self.idx

            def diff(lo, hi, h):
                i = np.r_[np.arange(self.N), np.arange(self.N)]
                return sp.csr_matrix((np.r_[1 / h, -1 / h], (i, np.r_[hi.ravel(), lo.ravel()])), shape=(self.N, self.N))
            k, j = np.arange(nz), np.arange(nr)
            z0, z1, r0, r1 = np.maximum(k - 1, 0), np.minimum(k + 1, nz - 1), np.maximum(j - 1, 0), np.minimum(j + 1, nr - 1)
            hz = np.repeat(((z1 - z0) * self.dz)[:, None], nr, axis=1).ravel()
            hr = ((self.xi_c[r1] - self.xi_c[r0])[None, :] * self.Rc[:, None]).ravel()
            self._grad = diff(idx[z0], idx[z1], hz), diff(idx[:, r0], idx[:, r1], hr)
        return self._grad

    def _flow(self, st: dict, S_tot: np.ndarray):
        """Pressure and molar gas flow. Total moles conserved per cell; Ergun in vector form.
        Bottom: uniform pressure p_b (unknown) with the total inflow fixed; top: p = p_top."""
        nz, nr, N = self.nz, self.nr, self.N
        rho = pr.gas_density_std(st["y"], st["w"], self._h2o(st))
        Kx = None
        if self.s["gas_flow"] != "mixed":
            Kz, Kr, Kx = self._ergun_layers(st, rho)
        else:
            Kz, Kr = self._ergun(st, rho)
        Km = (Kz / rho).ravel()                             # molar permeability, vertical
        Kmr = (Kr / rho).ravel()                            # molar permeability, radial
        hm = lambda a, b: 2 * a * b / (a + b)               # noqa: E731
        rows, cols, vals = [], [], []
        b = np.zeros(N + 1)

        def add(i, j, v):
            rows.append(i), cols.append(j), vals.append(v)

        u, l = self.fv
        Tv = hm(Km[u], Km[l]) * self.Ah[1:-1, :].ravel() / self.dz
        rI, rO = self.fr
        Tr = hm(Kmr[rI], Kmr[rO]) * self.Ar.ravel() / self.dr.ravel()
        for (c1, c2, T) in ((u, l, Tv), (rI, rO, Tr)):
            add(c1, c1, T), add(c2, c2, T), add(c1, c2, -T), add(c2, c1, -T)
        top = self.idx[0]
        Tt = Km[top] * self.Ah[0] / (0.5 * self.dz)
        add(top, top, Tt)
        b[top] += Tt * self.p_top
        bot = self.idx[-1]
        Tb = Km[bot] * self.Ah[-1] * self.w_in / (0.5 * self.dz)
        add(bot, bot, Tb), add(bot, np.full(nr, N), -Tb)
        add(np.full(nr, N), bot, -Tb), add(np.array([N]), np.array([N]), np.array([Tb.sum()]))
        b[:N] += 22.4 * (self.V * S_tot).ravel()
        if self.dry is not None:
            b[:N] += mo.nm3(self.dry["steam"]).ravel()
        b[N] = self.gas_in["F"]
        cross = None
        if Kx is not None and np.any(Kx) and nr > 1:
            # sloping layers: a pressure gradient along r also drives gas along z, and the other way round
            Dz, Dr = self._gradients()
            X = sp.diags((Kx / rho).ravel())
            one = lambda i: sp.csr_matrix((np.full(len(i), 0.5), (np.arange(len(i)), i)), shape=(len(i), N))      # noqa: E731
            Fv = sp.diags(self.Ah[1:-1].ravel()) @ (one(u) + one(l)) @ (-X @ Dr)        # upward through the vertical faces
            Fr = sp.diags(self.Ar.ravel()) @ (one(rI) + one(rO)) @ (X @ Dz)             # outward (z counts downward)
            cross = (Fv, Fr)
        A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N + 1, N + 1))
        if cross is not None:
            inc = lambda out, into: 2 * (one(out) - one(into)).T                         # noqa: E731
            C = (inc(l, u) @ Fv + inc(rI, rO) @ Fr).tocsr()
            C.resize(N + 1, N + 1)
            A = A + C
        sol = spla.spsolve(A, b)
        p, pb = sol[:N], sol[N]
        cv, cr = (cross[0] @ p, cross[1] @ p) if cross else (0.0, 0.0)
        flows = dict(
            v=Tv * (p[l] - p[u]) + cv,        # upward, lower -> upper cell
            r=Tr * (p[rI] - p[rO]) + cr,      # outward, inner -> outer
            top=Tt * (p[top] - self.p_top),   # out of the top
            bot=Tb * (pb - p[bot]),           # in at the bottom
        )
        return p.reshape(nz, nr), pb, flows

    def _upwind_matrix(self, flows: dict, w_cell: np.ndarray | None = None):
        """Matrix of the steady upwind balance  sum_out N w phi_c - sum_in N w phi_up.
        Returns (A, inflow weights at the bottom faces)."""
        N = self.N
        w = np.ones(N) if w_cell is None else w_cell
        rows, cols, vals = [], [], []
        diag = np.zeros(N)
        u, l = self.fv
        rI, rO = self.fr
        for (src, dst, q) in ((l, u, flows["v"]), (rI, rO, flows["r"])):
            pos = q > 0
            # q > 0: src -> dst ; q < 0: dst -> src
            a, bb, qq = np.where(pos, src, dst), np.where(pos, dst, src), np.abs(q)
            np.add.at(diag, a, qq * w[a])
            rows.append(bb), cols.append(a), vals.append(-qq * w[a])
        top = self.idx[0]
        np.add.at(diag, top, np.maximum(flows["top"], 0.0) * w[top])
        bot = self.idx[-1]
        np.add.at(diag, bot, np.maximum(-flows["bot"], 0.0) * w[bot])
        rows.append(np.arange(N)), cols.append(np.arange(N)), vals.append(diag)
        A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
        return A

    def _upwind_order(self, flows: dict):
        """Cells sorted so that every cell comes after the cells that feed it gas
        (Kahn's algorithm on the flow graph). None if the flow has a loop."""
        N = self.N
        u, l = self.fv
        rI, rO = self.fr
        src, dst, q = [], [], []
        for (a, b, f) in ((l, u, flows["v"]), (rI, rO, flows["r"])):
            pos = f > 0
            src.append(np.where(pos, a, b)), dst.append(np.where(pos, b, a)), q.append(np.abs(f))
        src, dst, q = np.concatenate(src), np.concatenate(dst), np.concatenate(q)
        keep = q > 0
        src, dst, q = src[keep], dst[keep], q[keep]
        indeg = np.bincount(dst, minlength=N)
        order_d = np.argsort(src, kind="stable")
        starts = np.searchsorted(src[order_d], np.arange(N + 1))
        ready = list(np.nonzero(indeg == 0)[0][::-1])
        order = []
        indeg = indeg.copy()
        level = np.zeros(N, dtype=int)          # longest path from an inlet: cells of one level are independent
        while ready:
            c = ready.pop()
            order.append(c)
            for e in order_d[starts[c]:starts[c + 1]]:
                d = dst[e]
                if level[c] + 1 > level[d]:
                    level[d] = level[c] + 1
                indeg[d] -= 1
                if indeg[d] == 0:
                    ready.append(d)
        if len(order) < N:
            return None, None
        # incoming edges per cell
        order_in = np.argsort(dst, kind="stable")
        in_starts = np.searchsorted(dst[order_in], np.arange(N + 1))
        self._levels = level
        return order, (src, q, order_in, in_starts)

    def _species(self, flows: dict, R: dict, T: np.ndarray, t: np.ndarray, p: np.ndarray | None = None, on_ore: np.ndarray | None = None):
        """Gas composition, marching through the cells in flow order with molar flows, so that
        every element is conserved exactly. In each cell:
          * CO2 closure: above t_solution_loss (solid temperature) coke gasifies all CO2 in the
            cell (R2 >= CO2 in + R1 + R4), as the 1D model does below the depth where CO2 runs out;
          * H2O closure: likewise R6 >= H2O in + R5; CO2 and H2O never < 0;
          * the water-gas shift is brought to equilibrium (Eqs. 62-65); its extent is R7.
        The gas leaving a cell is shared between its outlet faces as in the flow solution.
        R2, R6 (and, if CO or H2 would run out, R1, R5) are updated in R; R7 is returned.

        Same arithmetic as _species_loop (cell by cell), but all cells of one "level" (cells
        whose upstream cells are all done) are computed together with numpy."""
        order, edges = self._upwind_order(flows)
        if order is None:
            raise RuntimeError("gas flow has a loop (downward flow somewhere); not supported")
        src, q, order_in, in_starts = edges
        N, nr = self.N, self.nr
        level = self._levels
        Qout_flow = np.maximum(self._cell_outflow(flows).ravel(), 1e-30)
        qin_bot = np.zeros(N)
        qin_bot[self.idx[-1]] = np.maximum(flows["bot"], 0.0)
        V22 = 22.4 * self.V.ravel()
        Tf = T.ravel()
        tt = t.ravel()
        Wsl = max(float(self.s["sl_window"]), 1e-6)
        tsl = float(self.s["t_solution_loss"])
        psi_sl = np.clip((tt - tsl) / Wsl + 0.5, 0.0, 1.0)
        near = np.abs(tt - tsl) < 0.5 * Wsl
        r = {k: R[k].ravel().copy() for k in ("R1", "R2", "R3", "R4", "R5", "R6")}
        keys = ("x", "y", "w", "v", "n")             # n = N2
        wet = self.dry is not None
        if wet:                                      # s = steam from the charge: carried along, takes no part in the reactions
            keys += ("s",)
            steam = mo.nm3(self.dry["steam"]).ravel()
        comp = {k: np.zeros(N) for k in keys}
        Nout = np.zeros(N)
        R7 = np.zeros(N)
        dR2dt, dR6dt = np.zeros(N), np.zeros(N)
        mode = self.opts.get("shift_mode", "consistent")
        slow_shift = self.s["shift"] in ("kinetic", "ore")
        if slow_shift:
            Pf, void_c = np.broadcast_to(p, T.shape).ravel(), np.full(N, self.void)
            K7 = np.exp(self.kin["R7"]["K7"]["b"] / Tf + self.kin["R7"]["K7"]["a"])
        gi = dict(self.gas_in)
        gi["n"] = 1.0 - gi["x"] - gi["y"] - gi["w"] - gi["v"]
        gi["s"] = 0.0
        # upstream cells of each cell, padded to the largest in-degree (weight 0 = no edge)
        deg = np.diff(in_starts)
        K = max(int(deg.max()), 1)
        ups = np.zeros((N, K), dtype=int)
        qq = np.zeros((N, K))
        for k in range(K):
            has = deg > k
            e = order_in[in_starts[:-1][has] + k]
            ups[has, k] = src[e]
            qq[has, k] = q[e]
        by_level = np.argsort(level, kind="stable")
        lstart = np.searchsorted(level[by_level], np.arange(level.max() + 2))
        for L in range(level.max() + 1):
            c = by_level[lstart[L]:lstart[L + 1]]
            u = ups[c]
            fl_in = qq[c] / Qout_flow[u] * Nout[u]       # actual gas from each upstream cell
            n = {k: qin_bot[c] * gi[k] + np.sum(fl_in * comp[k][u], axis=1) for k in keys}
            V = V22[c]
            R1, R2, R3, R4, R5, R6 = (r[k][c] for k in ("R1", "R2", "R3", "R4", "R5", "R6"))
            # CO and H2 cannot run out (rare): limit the indirect reductions
            co_av = n["x"] + V * (R3 + 2 * R2 + R6)
            R1 = np.where(V * R1 > co_av, np.maximum(co_av, 0.0) / V, R1)
            h2_av = n["w"] + V * R6
            R5 = np.where(V * R5 > h2_av, np.maximum(h2_av, 0.0) / V, R5)
            ps = psi_sl[c]
            sw = (ps < 1.0) & near[c]
            # CO2 closure (solution loss)
            co2_av = np.maximum(n["y"] + V * (R1 + R4), 0.0) / V
            m = (ps * co2_av > R2) & sw
            dR2dt[c[m]] = co2_av[m] / Wsl
            R2 = np.minimum(np.maximum(R2, ps * co2_av), co2_av)
            # H2O closure (coke + steam)
            h2o_av = np.maximum(n["v"] + V * R5, 0.0) / V
            m = (ps * h2o_av > R6) & sw
            dR6dt[c[m]] = h2o_av[m] / Wsl
            R6 = np.minimum(np.maximum(R6, ps * h2o_av), h2o_av)
            nx = n["x"] + V * (-R1 + R3 + 2 * R2 + R6)
            ny = n["y"] + V * (R1 - R2 + R4)
            nw = n["w"] + V * (-R5 + R6)
            nv = n["v"] + V * (R5 - R6)
            nn = n["n"]
            Ftot = nx + ny + nw + nv + nn
            if wet:
                ns = n["s"] + steam[c]
                Ftot = Ftot + ns
                comp["s"][c] = ns / Ftot
            x, y, w, v = (np.maximum(a, 0.0) / Ftot for a in (nx, ny, nw, nv))
            xn, yn, wn, vn = kv.shift_equilibrium(x, y, w, v, Tf[c], self.kin, "consistent" if slow_shift else mode)
            if slow_shift:                       # at the speed of its rate equation, at most to equilibrium
                ext = x - xn
                net = kv.shift_rate(x, y, w, v, Tf[c], Pf[c], void_c[c], self.kin)
                if on_ore is not None:
                    net = net + on_ore.ravel()[c] * (x * v - y * w / K7[c])
                net = np.abs(net) * V / Ftot
                ext = ext * -np.expm1(-net / np.maximum(np.abs(ext), 1e-12))
                xn, yn, wn, vn = x - ext, y + ext, w + ext, v - ext
            comp["x"][c], comp["y"][c], comp["w"][c], comp["v"][c] = xn, yn, wn, vn
            comp["n"][c] = nn / Ftot
            Nout[c] = Ftot
            R7[c] = Ftot * (x - xn) / V
            r["R1"][c], r["R2"][c], r["R5"][c], r["R6"][c] = R1, R2, R5, R6
        for k in ("R1", "R2", "R5", "R6"):
            R[k] = r[k].reshape(self.nz, nr)
        out = {k: comp[k].reshape(self.nz, nr) for k in keys if k != "n"}
        h = self.kin["heats"]
        self._dq4_closure = (-h["R2"] * dR2dt - h["R6"] * dR6dt).reshape(self.nz, nr)
        return out, R7.reshape(self.nz, nr), Nout.reshape(self.nz, nr)

    def _species_loop(self, flows: dict, R: dict, T: np.ndarray, t: np.ndarray):
        """Gas composition, marching through the cells in flow order with molar flows, so that
        every element is conserved exactly. In each cell:
          * CO2 closure: above t_solution_loss (solid temperature) coke gasifies all CO2 in the
            cell (R2 >= CO2 in + R1 + R4), as the 1D model does below the depth where CO2 runs out;
          * H2O closure: likewise R6 >= H2O in + R5; CO2 and H2O never < 0;
          * the water-gas shift is brought to equilibrium (Eqs. 62-65); its extent is R7.
        The gas leaving a cell is shared between its outlet faces as in the flow solution.
        R2, R6 (and, if CO or H2 would run out, R1, R5) are updated in R; R7 is returned.
        Reference for the tests; without the steam of a wet charge."""
        order, edges = self._upwind_order(flows)
        if order is None:
            raise RuntimeError("gas flow has a loop (downward flow somewhere); not supported")
        src, q, order_in, in_starts = edges
        N, nr = self.N, self.nr
        Qout_flow = np.maximum(self._cell_outflow(flows).ravel(), 1e-30)
        qin_bot = np.zeros(N)
        qin_bot[self.idx[-1]] = np.maximum(flows["bot"], 0.0)
        V22 = 22.4 * self.V.ravel()
        Tf = T.ravel()
        Wsl = max(float(self.s["sl_window"]), 1e-6)
        psi_sl = np.clip((t.ravel() - float(self.s["t_solution_loss"])) / Wsl + 0.5, 0.0, 1.0)
        r = {k: R[k].ravel().copy() for k in ("R1", "R2", "R3", "R4", "R5", "R6")}
        keys = ("x", "y", "w", "v", "n")             # n = N2
        comp = {k: np.zeros(N) for k in keys}
        Nout = np.zeros(N)
        R7 = np.zeros(N)
        dR2dt, dR6dt = np.zeros(N), np.zeros(N)
        tt = t.ravel()
        tsl = float(self.s["t_solution_loss"])
        mode = self.opts.get("shift_mode", "consistent")
        gi = dict(self.gas_in)
        gi["n"] = 1.0 - gi["x"] - gi["y"] - gi["w"] - gi["v"]
        for c in order:
            es = order_in[in_starts[c]:in_starts[c + 1]]
            ups = src[es]
            fl_in = q[es] / Qout_flow[ups] * Nout[ups]      # actual gas from each upstream cell
            n = {k: qin_bot[c] * gi[k] + float(np.dot(fl_in, comp[k][ups])) for k in keys}
            tot_in = sum(n.values())
            V = V22[c]
            R1, R2, R3, R4, R5, R6 = (r[k][c] for k in ("R1", "R2", "R3", "R4", "R5", "R6"))
            # CO and H2 cannot run out (rare): limit the indirect reductions
            co_av = n["x"] + V * (R3 + 2 * R2 + R6)
            if V * R1 > co_av:
                R1 = max(co_av, 0.0) / V
            h2_av = n["w"] + V * R6
            if V * R5 > h2_av:
                R5 = max(h2_av, 0.0) / V
            ps = psi_sl[c]
            # CO2 closure (solution loss)
            co2_av = max(n["y"] + V * (R1 + R4), 0.0) / V
            if ps * co2_av > R2 and ps < 1.0 and abs(tt[c] - tsl) < 0.5 * Wsl:
                dR2dt[c] = co2_av / Wsl
            R2 = min(max(R2, ps * co2_av), co2_av)
            # H2O closure (coke + steam)
            h2o_av = max(n["v"] + V * R5, 0.0) / V
            if ps * h2o_av > R6 and ps < 1.0 and abs(tt[c] - tsl) < 0.5 * Wsl:
                dR6dt[c] = h2o_av / Wsl
            R6 = min(max(R6, ps * h2o_av), h2o_av)
            nx = n["x"] + V * (-R1 + R3 + 2 * R2 + R6)
            ny = n["y"] + V * (R1 - R2 + R4)
            nw = n["w"] + V * (-R5 + R6)
            nv = n["v"] + V * (R5 - R6)
            nn = n["n"]
            Ftot = nx + ny + nw + nv + nn
            x, y, w, v = (max(a, 0.0) / Ftot for a in (nx, ny, nw, nv))
            xn, yn, wn, vn = kn.shift_equilibrium(x, y, w, v, Tf[c], self.kin, mode)
            comp["x"][c], comp["y"][c], comp["w"][c], comp["v"][c] = xn, yn, wn, vn
            comp["n"][c] = nn / Ftot
            Nout[c] = Ftot
            R7[c] = Ftot * (x - xn) / V
            r["R1"][c], r["R2"][c], r["R5"][c], r["R6"][c] = R1, R2, R5, R6
        for k in ("R1", "R2", "R5", "R6"):
            R[k] = r[k].reshape(self.nz, nr)
        out = {k: comp[k].reshape(self.nz, nr) for k in ("x", "y", "w", "v")}
        h = self.kin["heats"]
        self._dq4_closure = (-h["R2"] * dR2dt - h["R6"] * dR6dt).reshape(self.nz, nr)
        return out, R7.reshape(self.nz, nr), Nout.reshape(self.nz, nr)

    def _energy(self, st: dict, flows: dict, q1: np.ndarray, q4: np.ndarray, Mtop: np.ndarray, Mbot: np.ndarray,
                dq4: np.ndarray | None = None):
        """Gas T and solid t together (2N unknowns). Gas: upwind along the gas flow, wall loss on the
        outer column, radial dispersion. Solid: upwind downward in each column."""
        nz, nr, N = self.nz, self.nr, self.N
        T, t = st["T"], st["t"]
        rho = pr.gas_density_std(st["y"], st["w"], self._h2o(st))
        C, _ = pr.gas_cp(T, st["x"], st["y"], st["w"], self._h2o(st))
        if self.true_heat:
            hv, cv = en.gas_mix(T, st["x"], st["y"], st["w"], self._h2o(st))      # heat content, linearised at the old T
            C = cv / rho
            gas_rest = self._upwind_matrix(flows) @ (hv - cv * T).ravel()
        e = (rho * C).ravel()                                 # kcal/Nm3 K (h = e T)
        Ag = self._upwind_matrix(flows, e)
        # gas-solid heat transfer coefficient per m3 bed (Eq. 81)
        G = rho * np.hypot(st["Nz"], st["Nr"])
        mu = pr.viscosity(T)
        dp, void = self.dp_j[None, :], self.void
        if self.fo_cell is not None:
            # particle size and void of the layer in the cell. Where the ore has melted, burden and liquid are one stream in this
            # model, so that stream keeps the surface of the mixture, as with the other settings of gas_flow
            d_o, d_c, _ = self._lay_d
            fo, m = self.fo_cell, st["melted"]
            dp = 1.0 / ((1.0 - m) * (fo / d_o + (1.0 - fo) / d_c) + m / dp)
            void = (1.0 - m) * (fo * self._lay["void_ore"] + (1.0 - fo) * np.asarray(self._lay["void_coke"], float)) + m * void
        if self.burden is not None:
            fo, void_c, d_c = self.burden.bed()
            dp = 1.0 / (fo / self._lay_d[0] + (1.0 - fo) / d_c)
            void = fo * self._lay["void_ore"] + (1.0 - fo) * void_c
        Re = dp * G / mu
        kg = C * mu / self.Pr
        hx = {**DEFAULTS_2D["heat_exchange"], **self.s["heat_exchange"]}
        hp = (2.0 + 0.60 * np.sqrt(np.maximum(hx["Re_factor"] * Re, 0)) * self.Pr ** (1 / 3)) * kg / dp * hx["factor"]
        if hx["factor_hot"] is not None:
            lo, hi = hx["t_range"]
            soft = np.clip((t - lo) / (hi - lo), 0.0, 1.0)
            if hx["fusion_of"] == "ore":          # coke does not fuse: only the share of the ore softens
                soft = soft * fo
            coke = 0.0
            if hx["fusion_of"] == "ore" and hx["factor_coke"] is not None:
                coke = (hx["factor_coke"] / hx["factor"] - 1.0) * (1.0 - fo)
            hp = hp * (1.0 + (hx["factor_hot"] / hx["factor"] - 1.0) * soft + coke)
        ah = 6.0 * (1.0 - void) * hp / (self.m1.env["phi_ore"] * dp)
        Vah = (self.V * ah).ravel()
        # radial conduction (gas dispersion and burden)
        kgas = (C * G * dp / self.s["Pe_r_heat"])
        rI, rO = self.fr
        kg_f = 0.5 * (kgas.ravel()[rI] + kgas.ravel()[rO])
        cond_g = kg_f * self.Ar.ravel() / self.dr.ravel()
        cond_s = self.s["k_solid_eff"] * self.Ar.ravel() / self.dr.ravel()
        if self.burden is not None:
            hot = hx["factor"] if hx["factor_hot"] is None else hx["factor"] + (hx["factor_hot"] - hx["factor"]) * np.clip(
                (t - hx["t_range"][0]) / (hx["t_range"][1] - hx["t_range"][0]), 0.0, 1.0)
            if self.true_heat:
                return self._energy_liquid_true(st, Ag, Vah, cond_g, cond_s, q1, q4, dq4, gas_rest, flows, ah, *self.burden.liquid_exchange(T, G, kg, hot))
            return self._energy_liquid(st, Ag, Vah, cond_g, cond_s, q1, q4, dq4, flows, ah, *self.burden.liquid_exchange(T, G, kg, hot))
        # solid enthalpy flow  M Cs(t) t, linearised with Cs at the old t
        a_, b_ = self.Cs_ab
        Cs = (a_ + b_ * t).ravel()
        Mout = Mbot.ravel()
        Min = Mtop.ravel()
        rows, cols, vals = [], [], []
        bvec = np.zeros(2 * N)

        def add(i, j, v):
            rows.append(np.asarray(i)), cols.append(np.asarray(j)), vals.append(np.asarray(v, float))

        Ag = Ag.tocoo()
        add(Ag.row, Ag.col, Ag.data)
        ii = np.arange(N)
        add(ii, ii, Vah), add(ii, ii + N, -Vah)
        wall = self.idx[:, -1]
        Uw = self.U * self.Awall
        add(wall, wall, Uw)
        bvec[wall] += Uw * self.Twe
        bvec[:N] += -(self.V * q1).ravel()
        bot = self.idx[-1]
        bvec[bot] += np.maximum(flows["bot"], 0.0) * self.gas_in_e * self.T_in
        for (c1, c2, g) in ((rI, rO, cond_g), (rI + N, rO + N, cond_s)):
            add(c1, c1, g), add(c2, c2, g), add(c1, c2, -g), add(c2, c1, -g)
        add(ii + N, ii + N, Vah)
        add(ii + N, ii, -Vah)
        up = ii[nr:]
        topc = self.idx[0]
        bvec[N:] += (self.V * q4).ravel()
        if self.true_heat:
            # solid: E(t_c) - E_up(t_up) - V ah (T - t) = V (q4 - heat content of the gas made), E linearised at the old t
            E, Wcap = (a.ravel() for a in self.stock.heat(t, st["fs_sol"], st["fl_sol"], st["carbon"]))
            E0 = self.stock.heat(np.full(nr, self.t0), np.full(nr, self.fs0), np.zeros(nr), self.stock.carbon)[0]
            add(ii + N, ii + N, Wcap), add(up + N, up - nr + N, -Wcap[up - nr])
            rest = E - Wcap * t.ravel()
            bvec[N:] -= rest
            bvec[up + N] += rest[up - nr]
            bvec[topc + N] += E0
            moved = (self.V * st["gas_heat"]).ravel()
            bvec[N:] -= moved
            bvec[:N] += moved - gas_rest
        else:
            # solid: Mout Cs t_c - Min Cs_up t_up - V ah (T - t) = V q4
            Wcap = Mout * Cs
            add(ii + N, ii + N, Wcap)
            add(up + N, up - nr + N, -Min[up] * Cs[up - nr])
            bvec[topc + N] += Min[topc] * (a_ + b_ * self.t0) * self.t0
        if self.s["latent_heat"] and not self.true_heat:
            # heat of fusion carried by the burden, L s(t) with s from 0 to 1 over latent_range, linearised at the old t
            lo, hi = self.s["latent_range"]
            L = np.tile(self.case["operation"]["sum_latent"] * self.Fs_j * self.cH0_j / np.sum(self.Fs_j * self.cH0_j), nz)
            tf = t.ravel()
            ds = np.where((tf > lo) & (tf < hi), 1.0 / (hi - lo), 0.0)
            s0 = np.clip((tf - lo) / (hi - lo), 0.0, 1.0) - ds * tf
            add(ii + N, ii + N, L * ds)
            bvec[N:] -= L * s0
            add(up + N, up - nr + N, -L[up] * ds[up - nr])
            bvec[up + N] += L[up] * s0[up - nr]
        if self.dry is not None:
            self._drying_heat(st, add, bvec)
        if dq4 is not None:
            # implicit part of the reaction heat: q4(t) ~ q4 + dq4/dt (t - t_old); a positive slope
            # (exothermic, speeding up with t) is capped so that the matrix stays diagonally dominant
            D = np.minimum((self.V * dq4).ravel(), 0.5 * Wcap)
            add(ii + N, ii + N, -D)
            bvec[N:] += -D * t.ravel()
        A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(2 * N, 2 * N))
        sol = spla.spsolve(A, bvec)
        return sol[:N].reshape(nz, nr), sol[N:].reshape(nz, nr), ah

    def burden_cp(self, t):
        """Specific heat of ore and of coke [kcal/kg K] at t [K]; heat content = c t."""
        if self.burden is not None and self.s["coke_heat"]:
            b = self.burden
            return coke_and_ore(t, self.Cs_ab, float(b.C0.sum() / (b.C0.sum() + b.M0.sum())))
        c = self.Cs_ab[0] + self.Cs_ab[1] * np.asarray(t, float)
        return c, c

    def _energy_liquid(self, st, Ag, Vah, cond_g, cond_s, q1, q4, dq4, flows, ah, h_gl, h_ls):
        """As _energy, for burden_flow != "plug": gas T, solid t and liquid tl together (3N unknowns).

        The solids carry their heat along the flow of burden.py. Ore that melts takes its heat (at the temperature of the solids, with
        the heat of fusion) into the liquid, which drips straight down."""
        nz, nr, N = self.nz, self.nr, self.N
        b, s = self.burden, self.burden.state
        ii, V = np.arange(N), self.V.ravel()
        t, tl = st["t"].ravel(), st["tl"].ravel()
        # c_o, c_c: specific heat of ore and of coke; the liquid is molten ore
        (c_o, c_c), Cl = self.burden_cp(t), self.burden_cp(tl)[0]
        rows, cols, vals, bvec = [], [], [], np.zeros(3 * N)

        def add(i, j, v):
            rows.append(np.asarray(i)), cols.append(np.asarray(j)), vals.append(np.asarray(v, float))
        # gas
        Ag, wall, bot, (rI, rO) = Ag.tocoo(), self.idx[:, -1], self.idx[-1], self.fr
        add(Ag.row, Ag.col, Ag.data), add(wall, wall, self.U * self.Awall)
        bvec[wall] += self.U * self.Awall * self.Twe
        bvec[:N] -= V * q1.ravel()
        bvec[bot] += np.maximum(flows["bot"], 0.0) * self.gas_in_e * self.T_in
        for c1, c2, g in ((rI, rO, cond_g), (rI + N, rO + N, cond_s)):
            add(c1, c1, g), add(c2, c2, g), add(c1, c2, -g), add(c2, c1, -g)
        for i, j, h in ((ii, ii + N, Vah), (ii, ii + 2 * N, V * h_gl.ravel()), (ii + N, ii + 2 * N, V * h_ls.ravel())):
            add(i, i, h), add(j, j, h), add(i, j, -h), add(j, i, -h)
        # solids: what leaves (as solid and as melt) minus what comes from the cells that feed this one
        Mo, Mc, melt = s["M_ore"].ravel(), s["C"].ravel(), s["melt_M"].ravel()
        W = Mo * c_o + Mc * c_c                                      # heat capacity flow of the solids that leave a cell
        add(ii + N, ii + N, W + melt * c_o)
        for k in range(4):
            w = b.w[:, k]
            c = np.nonzero(w > 0)[0]
            up = b.ups[c, k]
            add(c + N, up + N, -w[c] * W[up])
        c0 = self.burden_cp(self.t0)
        bvec[self.idx[0] + N] += (b.M0 * c0[0] + b.C0 * c0[1]) * self.t0
        bvec[N:2 * N] += (self.V * q4).ravel()
        if self.s["latent_heat"]:
            lo, hi = self.s["latent_range"]
            L = self.case["operation"]["sum_latent"] / b.H0.sum()          # kcal per kgmol of hematite
            H, Hm = s["H"].ravel(), s["melt_H"].ravel()
            if b.q["melting"] == "linear":                                 # only what melts takes up heat; it follows the temperature
                dH = np.where(Hm > 0, s["Ho"].ravel() / (hi - lo), 0.0)
                add(ii + N, ii + N, L * dH)
                bvec[N:2 * N] -= L * (Hm - dH * t)
            else:                                                          # softening ore takes it up between lo and hi and carries it along
                ds = np.where((t > lo) & (t < hi), 1.0 / (hi - lo), 0.0)
                s0 = np.clip((t - lo) / (hi - lo), 0.0, 1.0) - ds * t
                add(ii + N, ii + N, L * H * ds)
                bvec[N:2 * N] -= L * (H * s0 + Hm)                         # molten ore has taken up all of it
                for k in range(4):
                    w = b.w[:, k]
                    c = np.nonzero(w > 0)[0]
                    up = b.ups[c, k]
                    add(c + N, up + N, -L * w[c] * H[up] * ds[up])
                    bvec[c + N] += L * w[c] * H[up] * s0[up]
        if self.dry is not None:
            self._drying_heat(st, add, bvec)
        if dq4 is not None:
            D = np.minimum((self.V * dq4).ravel(), 0.5 * W)
            add(ii + N, ii + N, -D)
            bvec[N:2 * N] -= D * t
        # liquid; without liquid its temperature is that of the solids
        Ml = s["Ml"].ravel()
        eps = 1e-6 * (b.M0.sum() + b.C0.sum()) * c_o.mean()
        add(ii + 2 * N, ii + 2 * N, Ml * Cl + eps), add(ii + 2 * N, ii + N, -(melt * c_o + eps))
        add(ii[nr:] + 2 * N, ii[:-nr] + 2 * N, -(Ml * Cl)[:-nr])
        A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(3 * N, 3 * N))
        sol = spla.spsolve(A, bvec)
        self._tl_new = sol[2 * N:].reshape(nz, nr)
        return sol[:N].reshape(nz, nr), sol[N:2 * N].reshape(nz, nr), ah

    def _energy_liquid_true(self, st, Ag, Vah, cond_g, cond_s, q1, q4, dq4, gas_rest, flows, ah, h_gl, h_ls):
        """As _energy_liquid, with the heat contents of enthalpy.py (heat_data = "corrected"). Ore that melts takes its heat of fusion from the
        solids and carries it into the liquid. Every heat content is linearised at the old temperature."""
        nz, nr, N = self.nz, self.nr, self.N
        b, s = self.burden, self.burden.state
        ii, V = np.arange(N), self.V.ravel()
        t, tl = st["t"].ravel(), st["tl"].ravel()
        q = b.heat_contents(st["t"], st["tl"])
        (Es, Ws), (Em, Wm), (El, Wl) = ((e.ravel(), k.ravel()) for e, k in (q["solid"], q["melt"], q["liquid"]))
        moved = (self.V * st["gas_heat"]).ravel()
        rows, cols, vals, bvec = [], [], [], np.zeros(3 * N)

        def add(i, j, v):
            rows.append(np.asarray(i)), cols.append(np.asarray(j)), vals.append(np.asarray(v, float))
        # gas
        Ag, wall, bot, (rI, rO) = Ag.tocoo(), self.idx[:, -1], self.idx[-1], self.fr
        add(Ag.row, Ag.col, Ag.data), add(wall, wall, self.U * self.Awall)
        bvec[wall] += self.U * self.Awall * self.Twe
        bvec[:N] += moved - gas_rest - V * q1.ravel()
        bvec[bot] += np.maximum(flows["bot"], 0.0) * self.gas_in_e * self.T_in
        for c1, c2, g in ((rI, rO, cond_g), (rI + N, rO + N, cond_s)):
            add(c1, c1, g), add(c2, c2, g), add(c1, c2, -g), add(c2, c1, -g)
        for i, j, h in ((ii, ii + N, Vah), (ii, ii + 2 * N, V * h_gl.ravel()), (ii + N, ii + 2 * N, V * h_ls.ravel())):
            add(i, i, h), add(j, j, h), add(i, j, -h), add(j, i, -h)
        # solids: what leaves (as solid and as melt) minus what comes from the cells that feed this one
        lo, hi = b.range
        Hm = s["melt_H"].ravel()
        dfus = np.where(Hm > 0, q["fusion"].ravel() / np.maximum(Hm, 1e-30) * s["Ho"].ravel() / (hi - lo), 0.0)      # more ore melts when t rises
        add(ii + N, ii + N, Ws + Wm + dfus)
        bvec[N:2 * N] += V * q4.ravel() - moved - (Es + Em) + (Ws + Wm + dfus) * t
        for k in range(4):
            w = b.w[:, k]
            c = np.nonzero(w > 0)[0]
            up = b.ups[c, k]
            add(c + N, up + N, -w[c] * Ws[up])
            bvec[c + N] += w[c] * (Es[up] - Ws[up] * t[up])
        one = np.ones(nr)
        bvec[self.idx[0] + N] += self.stock.heat(one * self.t0, one * self.fs0, 0 * one, self.stock.carbon)[0]
        if self.dry is not None:
            self._drying_heat(st, add, bvec)
        if dq4 is not None:
            D = np.minimum((self.V * dq4).ravel(), 0.5 * Ws)
            add(ii + N, ii + N, -D)
            bvec[N:2 * N] -= D * t
        # liquid; without liquid its temperature is that of the solids
        eps = 1e-6 * float(np.mean(Ws[:nr])) * nr
        add(ii + 2 * N, ii + 2 * N, Wl + eps), add(ii + 2 * N, ii + N, -(Wm + eps))
        bvec[2 * N:] += Wl * tl - El + Em - Wm * t
        add(ii[nr:] + 2 * N, ii[:-nr] + 2 * N, -Wl[:-nr])
        bvec[2 * N + nr:] += (El - Wl * tl)[:-nr]
        A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(3 * N, 3 * N))
        sol = spla.spsolve(A, bvec)
        self._tl_new = sol[2 * N:].reshape(nz, nr)
        return sol[:N].reshape(nz, nr), sol[N:2 * N].reshape(nz, nr), ah

    # ------------------------------------------------------------------ gas from the hearth
    def _hearth_CO(self, fs: np.ndarray) -> float:
        """CO made below the tuyeres [kmol/hr]: one for every O still in the ore there, and that of Si, Mn and P."""
        left = self.stock.fe2 * (1.0 - fs[-1])
        if self.burden is not None:
            b, q = self.burden, self.burden.state
            left = q["H"][-1] * b.leave * (1.0 - q["fs_solid"][-1]) + q["Hl"][-1] * (1.0 - q["fs_liquid"][-1])
        return 3.0 * float(np.sum(left)) + self.case["operation"].get("side_CO", 0.0)

    def _add_hearth_gas(self, blast_gas: tuple, CO: float) -> float:
        """Mix CO [kmol/hr] at the temperature of the hot metal into the gas of the tuyeres (gas_in, T_in); returns its density [kg/Nm3]."""
        g, T0 = blast_gas
        F = g["F"] + en.VM * CO
        gi = {k: g["F"] * g[k] / F for k in ("x", "y", "w", "v")}
        gi["x"] += en.VM * CO / F
        self.gas_in.update(gi, F=F)
        h = (g["F"] * en.gas_mix(T0, g["x"], g["y"], g["w"], g["v"])[0] + CO * en.h_gas("CO", self.case["hearth"]["T_hot_metal"])) / F
        T = self.T_in
        for _ in range(4):
            hT, c = en.gas_mix(T, gi["x"], gi["y"], gi["w"], gi["v"])
            T = T - (hT - h) / c
        self.T_in = T
        return pr.gas_density_std(gi["y"], gi["w"], gi["v"])

    # ------------------------------------------------------------------ main loop
    def warm_state(self, prev: "Field2D") -> dict | None:
        """Starting state from an earlier 2D result (warm start). Used only if the grid is the
        same (same nz x nr); returns None otherwise and the 1D start is used."""
        if prev is None or self.burden is not None:
            return None
        d = prev.data
        if d["T"].shape != (self.nz, self.nr):
            return None
        st = {k: np.array(d[k], dtype=float, copy=True)
              for k in ("T", "t", "fs", "fl", "x", "y", "w", "v", "p", "rho_b", "Nz", "Nr",
                        "R1", "R2", "R3", "R4", "R5", "R6", "R7")}
        st["melted"] = self._melt_fraction(st["t"])
        if self.W_j is not None:
            st["s"] = np.array(d["s"], copy=True) if "s" in d else np.zeros((self.nz, self.nr))
        if self.ore_names and all(f"fs_{k}" in d for k in self.ore_names):
            st["fs_o"] = np.stack([d[f"fs_{k}"] for k in self.ore_names])
        return st

    def _dry_twin(self) -> "Furnace2D":
        """The same furnace with a dry charge of at least 450 K. A wet, cold charge does not settle from the 1D start; from here it does."""
        c = copy.deepcopy(self.case)
        c["operation"].pop("burden_water")
        c["top"]["t0"] = max(c["top"]["t0"], 450.0)
        return Furnace2D(c, self.kin, self.s)

    def solve(self, verbose: bool = False, callback=None, init: "Field2D | None" = None) -> Field2D:
        """Picard iteration. ``init``: an earlier 2D result to start from (warm start, e.g. after a
        small change of a slider); it converges to the same solution within tol_T / tol_f."""
        s = self.s
        if init is None and self.W_j is not None and self.burden is None:
            init = self._dry_twin().solve()
        st = self.warm_state(init)
        warm = st is not None
        if not warm:
            st = self.initial_state()
        gi, hearth, moved_CO = self.gas_in, 0.0, 0.0
        blast_gas = (dict(gi), self.T_in.copy())
        rho_in = pr.gas_density_std(gi["y"], gi["w"], gi["v"])
        self._gas_in_rho = rho_in
        hist = []
        t_start = time.time()
        om, omT = s["relax"], s["relax_T"]
        if warm and "relax_end" in init.meta:
            # the iteration is kept stable by relaxation that shrinks after damp_after iterations;
            # a warm start continues with the factors the earlier run ended with
            om, omT = init.meta["relax_end"]
        R = {k: st[k].copy() for k in ("R1", "R2", "R3", "R4", "R5", "R6", "R7")}
        Rk = {k: st[k].copy() for k in ("R1", "R2", "R3", "R4", "R5", "R6")}
        if self.ore_names:
            st.setdefault("fs_o", np.repeat(st["fs"][None], len(self.ore_names), axis=0))
            for k in ("R1", "R5"):
                Rk[k + "o"] = self.ore_share[:, None, None] * Rk[k]
        S_tot = self._species_sources(R)["tot"]
        bd = self.burden
        if bd is not None:
            bd.initial(st)
        converged = False
        omT_low = 0.1 if self.W_j is None else 0.03     # a wet, cold charge brings gas and burden close together at the top: smaller steps
        for it in range(int(s["max_iter"])):
            if self.W_j is not None:
                self.dry = self._drying(st["t"])
            # 1) kinetic rates from the current state (under-relaxed)
            Rn = self._rates(st)
            Rn.pop("phi")
            # sensitivity of the reaction heat to the solid temperature (used implicitly)
            dlt = 2.0
            Rp = self._rates(st, t_shift=dlt)
            Rp.pop("phi")
            Rn7, Rp7 = {**Rn, "R7": R["R7"]}, {**Rp, "R7": R["R7"]}
            dq4 = (self._heat_sources(Rp7, dict(st, t=st["t"] + dlt))[1] - self._heat_sources(Rn7, st)[1]) / dlt
            for k in Rn:
                Rk[k] = (1 - om) * Rk[k] + om * Rn[k]
            # 2) gas flow and pressure (moles produced: last iteration's rates)
            p, pb, flows = self._flow(st, S_tot)
            # 3) solids caps, then gas species march with closures and shift (gives R7)
            R = {k: Rk[k].copy() for k in Rk}
            if bd is not None:
                bd.flow()
                bd.march(R, st["t"])
            else:
                self._limit_rates(R)
                capped = R.pop("_capped")
            on_ore = None
            if s["shift"] == "ore":
                on_ore = kv.shift_on_ore(st["T"], st["t"], st["p"], st["fs"], (1.0 - self.void) * self._lay_d[2][None, :], self.rho_ore_j[None, :], self.kin)
            comp, R["R7"], Nout = self._species(flows, R, st["T"], st["t"], st["p"], on_ore)
            if self.ore_names:                      # the species march can cut R1 and R5 where CO or H2 would run out
                for k in ("R1", "R5"):
                    R[k + "o"] = R[k + "o"] * (R[k] / np.maximum(R[k + "o"].sum(axis=0), 1e-30))
            S_tot = self._species_sources(R)["tot"]
            if bd is not None:
                bd.state = bd.march(R, st["t"], sink=True)
                fs, fl, capped = bd.state["fs"], bd.state["fl"], bd.state["capped"]
                fs_o = bd.state.get("fs_o")
                q1, q4, q5 = self._heat_sources(R, dict(st, fs=bd.state["fs_solid"], fs_in=bd.state["fs_in"], fs_o=fs_o, fs_in_o=bd.state.get("fs_in_o")))
                rho_bot = rho_top = bd.state["M"] / np.maximum(bd.state["volume"], 1e-9)
            else:
                fs, fl = self._solid_conversion(R)
                fs_o = self._ore_conversion(R) if self.ore_names else None
                q1, q4, q5 = self._heat_sources(R, dict(st, fs=fs, fs_o=fs_o))
                rho_bot = self.rho_b0_j[None, :] - np.cumsum(self.V * q5, axis=0) / self.Fs_j[None, :]
                rho_top = np.vstack([self.rho_b0_j[None, :], rho_bot[:-1]])
            if s["hearth_gas"]:
                new = self._hearth_CO(fs)
                moved_CO = abs(new - hearth) if it else math.inf
                hearth = hearth + (0.1 if it else 1.0) * (new - hearth)
                rho_in = self._add_hearth_gas(blast_gas, hearth)
            # 5) energy (gas and solid together)
            C_in, _ = pr.gas_cp(self.T_in, gi["x"], gi["y"], gi["w"], gi["v"])
            self.gas_in_e = rho_in * C_in
            st_e = dict(st)
            st_e.update(comp)
            if self.true_heat:
                self.gas_in_e = en.gas_mix(self.T_in, gi["x"], gi["y"], gi["w"], gi["v"])[0] / self.T_in
                st_e.update(fs_sol=fs if fs_o is None else [(a, f_) for a, f_ in zip(self.ore_share, fs_o)], fl_sol=fl,
                            carbon=self.stock.carbon - 12.0 * np.cumsum(self.V * (R["R2"] + R["R3"] + R["R6"]), axis=0),
                            gas_heat=en.reaction_gas_heat(R, st["T"], st["t"]))
            Tn, tn, ah = self._energy(st_e, flows, q1, q4, rho_top * self.Fs_j[None, :], rho_bot * self.Fs_j[None, :],
                                      np.where(capped, 0.0, dq4) + self._dq4_closure)
            # 7) update state
            dT = float(np.max(np.abs(Tn - st["T"])))
            dt = float(np.max(np.abs(tn - st["t"])))
            dfs = float(np.max(np.abs(fs - st["fs"])))
            if fs_o is not None:
                dfs = max(dfs, float(np.max(np.abs(fs_o - st["fs_o"]))))
                st["fs_o"] = fs_o
            dx = float(max(np.max(np.abs(comp[k] - st[k])) for k in ("x", "y")))
            if it >= int(s["damp_after"]) or warm:          # damp small limit cycles (switches at 848 K, fs stages)
                om, omT = max(om * 0.985, 0.05), max(omT * 0.985, omT_low)
            lim = float(s["max_step_T"])           # trust region: no cell moves more than this per iteration
            st["T"] = st["T"] + np.clip(omT * (Tn - st["T"]), -lim, lim)
            st["t"] = st["t"] + np.clip(omT * (tn - st["t"]), -lim, lim)
            if bd is not None:
                st["tl"] = st["tl"] + np.clip(omT * (self._tl_new - st["tl"]), -lim, lim)
            st["fs"], st["fl"], st["rho_b"], st["p"] = fs, fl, rho_bot, p
            st.update(comp)
            Nz, Nr = self._cell_flux(flows)
            st["Nz"], st["Nr"] = Nz, Nr
            st["melted"] = self._melt_fraction(st["t"]) if bd is None else bd.state["melted"]
            hist.append(dict(it=it, dT=dT, dt=dt, dfs=dfs, dx=dx, T0=float(self._top_gas(st, flows)["T"])))
            if verbose:
                h = hist[-1]
                print(f"it {it:3d}  dT {dT:8.2f}  dt {dt:8.2f}  dfs {dfs:.2e}  dx {dx:.2e}  T0 {h['T0']:.1f}")
            if callback:
                callback(it, hist[-1])
            if it > 5 and max(dT, dt) < s["tol_T"] and max(dfs, dx) < s["tol_f"] and moved_CO * 22.4 < 1e-3 * gi["F"]:
                converged = True
                break
        data = {k: st[k] for k in ("T", "t", "fs", "fl", "x", "y", "w", "v", "p", "rho_b", "Nz", "Nr", "melted")}
        data.update({k: R[k] for k in R if k not in ("R1o", "R5o")})
        if self.W_j is not None:
            data.update(s=st["s"], drying=self.dry["steam"] / self.V, water_left=1.0 - self.dry["g"])
        for i, k in enumerate(self.ore_names):
            data.update({f"fs_{k}": st["fs_o"][i], f"R1_{k}": R["R1o"][i], f"R5_{k}": R["R5o"][i]})
            if bd is not None and self.true_heat:
                data[f"fs_in_{k}"] = bd.state["fs_in_o"][i]                    # for the heat balance
        rho = pr.gas_density_std(st["y"], st["w"], self._h2o(st))
        data["G"] = rho * np.hypot(st["Nz"], st["Nr"])
        data["void"] = np.full(st["T"].shape, self.void) if s["gas_flow"] == "mixed" else np.broadcast_to(self._void, st["T"].shape).copy()
        data["q3"] = ah * (st["T"] - st["t"])
        data["q4"] = q4
        data["V"] = self.V.copy()          # cell volume [m3]
        if self.fo_cell is not None:
            data["ore_layer"] = self.fo_cell.copy()
        if bd is not None:
            data.update(tl=np.where(bd.state["Ml"] > 1.0, st["tl"], np.nan), solid_down=bd.speed()[0], solid_out=bd.speed()[1], deadman=bd.deadman.astype(float),
                        ore_share=bd.state["fo"], coke_flow=bd.state["C"], ore_flow=bd.state["M_ore"], ore_H=bd.state["H"],
                        liquid=bd.state["Ml"], fs_solid=bd.state["fs_solid"], fs_in=bd.state["fs_in"], fs_liquid=bd.state["fs_liquid"])
        topgas = self._top_gas(st, flows, Nout)
        meta = dict(name=self.case.get("name", ""), converged=converged, iterations=len(hist),
                    history=hist, seconds=time.time() - t_start, p_bottom=pb, top_gas=topgas,
                    gas_in=dict(gi, T=float(np.mean(self.T_in))), U=self.U, nr=self.nr, nz=self.nz,
                    dz=self.dz, m_ore=self.m_ore.tolist(), dp_col=self.dp_j.tolist(),
                    Fs_col=self.Fs_j.tolist(), volume_cells=float(self.V.sum()),
                    volume_geometry=self.geo.volume(), H=self.geo.H, t_melt=float(self.t_melt), warm_start=warm, relax_end=(om, omT),
                    ores=dict(zip(self.ore_names, self.ore_share.tolist())), settings={k: v for k, v in self.s.items()})
        if bd is not None:
            s_ = bd.state
            meta["burden"] = dict(t_solid=st["t"][-1].tolist(), solid=(s_["M"][-1] * bd.leave).tolist(), coke_out=(s_["C"][-1] * bd.leave).tolist(), H_solid=(s_["H"][-1] * bd.leave).tolist(),
                                  t_liquid=st["tl"][-1].tolist(), liquid=s_["Ml"][-1].tolist(), H_liquid=s_["Hl"][-1].tolist(),
                                  coke=float(np.sum(s_["C"][-1] * bd.leave)), H=float(bd.H0.sum()), melting=bd.q["melting"],
                                  volume_error=float(np.sum(self.Fs_j) - np.sum(bd.sink) - np.sum(bd.fl["bot"])) / float(np.sum(self.Fs_j)),
                                  oxygen_out=float(np.sum(s_["H"][-1] * bd.leave * s_["fs_solid"][-1] + s_["Hl"][-1] * s_["fs_liquid"][-1])))
        if self.true_heat:
            left = self.stock.fe2 * (1.0 - st["fs"][-1])
            if bd is not None:
                left = s_["H"][-1] * bd.leave * (1.0 - s_["fs_solid"][-1]) + s_["Hl"][-1] * (1.0 - s_["fs_liquid"][-1])
                q = bd.heat_contents(st["t"], st["tl"])
                fus = en.Burden(s_["Hl"], s_["Ll"], 0.0, s_["Gl"], self.stock.shares, self.stock.t_range).heat(
                    st["tl"], s_["fs_liquid"], np.ones_like(st["t"]), np.zeros_like(st["t"]), parts=True, molten=1.0)
                meta["burden"].update(heat_solid=float(np.sum(q["solid"][0][-1] * bd.leave)), heat_liquid=float(np.sum(q["liquid"][0][-1])),
                                      heat_fusion=float(np.sum(fus[-1])))      # above 25 C [kcal/hr]
            if s["hearth_gas"]:
                meta["hearth_CO"] = hearth                                 # CO from below the tuyeres, part of the gas [kmol/hr]
            meta["oxide_left"] = float(np.sum(left))                       # Fe2O3 not yet reduced at tuyere level [kmol/hr]; the hearth reduces it
        if self.W_j is not None:
            meta["water"] = dict(charged=float(self.W_j.sum()), evaporated=float(self.dry["steam"].sum()))      # kg/hr
        if self.fo_cell is not None:
            meta["layer_stack"] = dict(pair_height=self.s["layer_stack"]["pair_height"], phase=self.s["layer_stack"].get("phase", 0.0),
                                       ore_share=self._lay_d[2].tolist(), depth=self.zf.tolist(),
                                       volume=np.r_[0.0, np.cumsum(self.V.sum(axis=1))].tolist(), throat_area=math.pi * float(self.Rf[0]) ** 2)
        return Field2D(data, self.zc.copy(), self.xi_c.copy(), self.Rc.copy(), self.af.copy(), meta)

    def _cell_outflow(self, flows):
        """Total molar outflow of each cell [Nm3/hr]."""
        out = np.zeros(self.N)
        u, l = self.fv
        rI, rO = self.fr
        for (src, dst, q) in ((l, u, flows["v"]), (rI, rO, flows["r"])):
            np.add.at(out, np.where(q > 0, src, dst), np.abs(q))
        np.add.at(out, self.idx[0], np.maximum(flows["top"], 0.0))
        np.add.at(out, self.idx[-1], np.maximum(-flows["bot"], 0.0))
        return out.reshape(self.nz, self.nr)

    def _cell_flux(self, flows):
        """Cell-centre molar flux components [Nm3/m2 hr]: Nz upward, Nr outward."""
        nz, nr = self.nz, self.nr
        qv = np.zeros((nz + 1, nr))
        qv[1:-1] = flows["v"].reshape(nz - 1, nr)
        qv[0] = flows["top"]
        qv[-1] = flows["bot"]
        Nz = 0.5 * (qv[:-1] / self.Ah[:-1] + qv[1:] / self.Ah[1:])
        qr = np.zeros((nz, nr + 1))
        if nr > 1:
            qr[:, 1:-1] = flows["r"].reshape(nz, nr - 1)
        Ar = np.zeros((nz, nr + 1))
        Ar[:, 1:-1] = self.Ar
        with np.errstate(invalid="ignore", divide="ignore"):
            fr = np.where(Ar > 0, qr / np.where(Ar > 0, Ar, 1), 0.0)
        Nr = 0.5 * (fr[:, :-1] + fr[:, 1:])
        return Nz, Nr

    def _top_gas(self, st, flows, Nout=None):
        q = np.maximum(flows["top"], 0.0)
        if Nout is not None:     # actual gas leaving (species march) shared as in the flow solution
            Qf = np.maximum(self._cell_outflow(flows)[0], 1e-30)
            q = q / Qf * Nout[0]
        tot = q.sum()
        out = {k: float(np.sum(q * st[k][0]) / tot) for k in ("T", "x", "y", "w", "v", *(("s",) if self.W_j is not None else ()))}
        out["F"] = float(tot)
        return out


_INIT_CACHE: dict = {}


def simulate_1d_for_init(case: dict, kin: dict):
    """1D shooting solution used as the starting guess of the 2D iteration."""
    from .model1d import shoot_top_gas_temperature
    key = repr((case, kin))
    if key not in _INIT_CACHE:
        _, prof, _ = shoot_top_gas_temperature(copy.deepcopy(case), kin, dz=0.05, tol=1e-4)
        if len(_INIT_CACHE) >= 16:                  # keep the last few cases (e.g. both furnaces)
            _INIT_CACHE.pop(next(iter(_INIT_CACHE)))
        _INIT_CACHE[key] = prof
    return _INIT_CACHE[key]


def simulate2d(furnace: str = "A", overrides: dict | None = None,
               kinetics_overrides: dict | None = None, settings: dict | None = None,
               verbose: bool = False, callback=None, init: Field2D | None = None) -> Field2D:
    """Main entry point of the 2D model. ``settings`` override the ``model2d`` block of the furnace file.
    ``init``: an earlier result on the same grid to start from (warm start)."""
    case, kin = load_case(furnace, overrides, kinetics_overrides)
    return Furnace2D(case, kin, settings).solve(verbose=verbose, callback=callback, init=init)
