"""Burden flow towards the raceway and a separate liquid phase for the 2D model (setting ``burden_flow``).

Without this module (burden_flow = "plug") every column of the grid sinks by itself at the speed of the stock line, and molten ore stays part
of the burden. Here:

* Solids (ore + coke) flow as in a potential flow, v = -k grad(phi) (as Wang, Lu & Zhou, Powder Technol. 2022, 117903, do for the blast furnace;
  Shen et al. 2015 use a viscous flow). They enter evenly at the stock line and leave only through the raceway. The volume of ore that melts
  and of coke that is gasified disappears, so the burden slows down below the cohesive zone.
* Deadman: cells where the solids move slower than d_coke / 9 per minute (Shen et al. 2015, Sec. II-C). There k is 1/100, as Austin et al.,
  ISIJ Int. 37 (1997) 458, raise the viscosity 100-fold; the coke is 20 mm with 65 % solids (Shen et al.).
* Liquid (iron + slag) forms where the ore melts and drips straight down ("almost vertically", Shen et al.). It has its own temperature and
  exchanges heat with gas (Ranz-Marshall) and coke (Table III of Shen et al.); its FeO is reduced by the coke it passes (R3).

"columns": the same without sideways flow of the solids, to separate the two effects.
Amounts are carried from cell to cell in shares of the outflow, so every element is conserved whatever the state of the iteration.
"""
from __future__ import annotations

import math

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from . import enthalpy as en
from . import kinetics_vec as kv
from . import properties as pr

LIQUID = dict(
    holdup=0.003,             # liquid volume / bed volume in the dripping zone: read from Fig. 10(d) of Shen et al. (0.002-0.005)
    rho=6600.0, mu=0.005, k=28.44, sigma=1.1,       # hot metal, Table VI of Shen et al. [SI]; the slag is given the same values   # ASSUMED
    rho_slag=2600.0,
    melting="linear",         # "linear": the ore turns liquid evenly over latent_range (R4 of Table IV of Shen et al.); "end": at the melting point
    area="drops",             # contact surface of the liquid with gas and with coke: "drops": surface of drops that fill `holdup`; "onda": wetted
                              # surface of the packing, Onda, Takeuchi & Okumoto, J. Chem. Eng. Jpn. 1 (1968) 56; "niu": wetted surface
                              # measured at the contact angles of iron and slag on coke, Niu et al., Tetsu-to-Hagane 82 (1996) 647, Eq. (5)
    sigma_c=0.056,            # critical surface tension of carbon packing [N/m], as usually quoted with Onda et al.; not checked in the original   # ASSUMED
    mu_slag=1.0, sigma_slag=0.47,                   # slag, Table VI of Shen et al. (for area = "onda", mean by mass as in the paper)
    # iron and slag for area = "niu", Table 1 of Niu et al.: density, viscosity, surface tension, contact angle on coke
    niu_metal=(6600.0, 0.005, 1.1, 125.0), niu_slag=(2500.0, 0.3, 0.47, 105.0),
    heat=1.0,                 # factor on both heat transfers of the liquid, for the sensitivity test
    deadman_k=0.01, deadman_void=0.35, deadman_d=0.02, critical=9.0,        # v < d_coke / critical per minute
    relax=0.1, deadman_updates=150)
W_TO_KCAL = 0.859845          # W -> kcal/hr


class Burden:
    def __init__(self, m):
        self.m, self.q = m, {**LIQUID, **m.s["liquid"]}
        d_o, d_c, fo = m._lay_d
        self.fo0 = fo                                            # ore-layer share of the bed volume at the stock line
        asu, bu = m.case["assumed"], m.case["burden"]
        self.H0 = m.Fs_j * m.cH0_j                              # hematite equivalent of the ore [kgmol/hr] per column
        self.L0 = m.Fs_j * m.cL0_j
        self.C0 = m.Fs_j * (1 - m.void) * asu["rho_coke"] * m.phiC_j                 # coke [kg/hr]
        if m.true_heat:                                          # its carbon alone; the ash stays with the ore, as in enthalpy.py
            self.C0 = m.stock.carbon
        self.M0 = m.Fs_j * m.rho_b0_j - self.C0                 # ore with gangue and limestone [kg/hr]
        self.vo = m.Fs_j * fo / self.H0                         # m3 of bed per kgmol of hematite
        self.vc = m.Fs_j * (1 - fo) / self.C0                   # m3 of bed per kg of coke
        self.deadman = np.zeros((m.nz, m.nr), bool)
        self.sink = np.zeros((m.nz, m.nr))
        self.n = 0
        self.sideways = m.s["burden_flow"] == "potential"
        if self.q["melting"] == "linear":
            self.range = tuple(m.s["latent_range"])
        else:
            W = max(float(m.s["melt_window"]), 1e-6)
            self.range = (m.t_melt - W / 2, m.t_melt + W / 2)
        self.w_out = m.w_in if self.sideways else np.ones(m.nr)

    # ------------------------------------------------------------------ flow of the solids
    def flow(self):
        """Volume flows of the solids [m3 bed/hr] through the faces, for the present sinks: v (down), r (outward), bot."""
        m = self.m
        N, u, l = m.N, *m.fv                                     # noqa: E741
        k = np.where(self.deadman, self.q["deadman_k"], 1.0).ravel()
        hm = lambda a, b: 2 * a * b / (a + b)                    # noqa: E731
        Tv = hm(k[u], k[l]) * m.Ah[1:-1].ravel() / m.dz
        rI, rO = m.fr
        Tr = hm(k[rI], k[rO]) * m.Ar.ravel() / m.dr.ravel() * (1.0 if self.sideways else 0.0)
        bot = m.idx[-1]
        Tb = k[bot] * m.Ah[-1] * self.w_out / (0.5 * m.dz)
        b = -self.sink.ravel().copy()
        b[m.idx[0]] += m.Fs_j
        d = np.zeros(N)
        for a, c, T in ((u, l, Tv), (rI, rO, Tr)):
            np.add.at(d, a, T), np.add.at(d, c, T)
        d[bot] += Tb
        i = np.r_[u, l, rI, rO, np.arange(N)]
        j = np.r_[l, u, rO, rI, np.arange(N)]
        f = spla.spsolve(sp.csr_matrix((np.r_[-Tv, -Tv, -Tr, -Tr, d], (i, j)), shape=(N, N)).tocsc(), b)
        self.fl = dict(v=Tv * (f[u] - f[l]), r=Tr * (f[rI] - f[rO]), bot=np.maximum(Tb * f[bot], 0.0))
        self._order()
        if self.n < self.q["deadman_updates"] and self.sideways and self.n > 20:
            self._find_deadman()
        self.n += 1

    def speed(self) -> np.ndarray:
        """Speed of the solids in every cell [m/hr]: (down, outward)."""
        m = self.m
        qv = np.vstack([m.Fs_j[None, :], self.fl["v"].reshape(m.nz - 1, m.nr), self.fl["bot"][None, :]]) / m.Ah
        qr = np.zeros((m.nz, m.nr + 1))
        qr[:, 1:-1] = self.fl["r"].reshape(m.nz, m.nr - 1) / m.Ar
        return 0.5 * (qv[:-1] + qv[1:]), 0.5 * (qr[:, :-1] + qr[:, 1:])

    def _find_deadman(self):
        """Slow cells that connect to the axis at the bottom. A cell that joined leaves again only above 1.5 times the limit."""
        m = self.m
        lim = m._lay_d[1][None, :] / self.q["critical"] * 60.0
        v = np.hypot(*self.speed())
        slow = v < np.where(self.deadman, 1.5, 1.0) * lim
        keep = np.zeros_like(slow)
        for i in range(m.nz - 1, -1, -1):                        # from the bottom up, from the axis outward
            row = np.logical_and.accumulate(slow[i])
            keep[i] = row if i == m.nz - 1 else row & keep[i + 1]
            if not keep[i].any():
                break
        self.deadman = keep

    def _order(self):
        """Cells in levels: every cell after all cells that feed it. Solids flow down a potential, so there are no loops."""
        m = self.m
        u, l = m.fv                                              # noqa: E741
        rI, rO = m.fr
        qv, qr = self.fl["v"], self.fl["r"]
        src = np.r_[np.where(qv > 0, u, l), np.where(qr > 0, rI, rO)]
        dst = np.r_[np.where(qv > 0, l, u), np.where(qr > 0, rO, rI)]
        q = np.abs(np.r_[qv, qr])
        keep = q > 1e-9 * m.Fs_j.sum()
        src, dst, q = src[keep], dst[keep], q[keep]
        out = np.bincount(src, q, m.N)
        out[m.idx[-1]] += self.fl["bot"]
        # upstream cells of every cell (at most 4) with the share of their outflow that comes here
        o = np.argsort(dst, kind="stable")
        src, dst, w = src[o], dst[o], (q / out[src])[o]
        pos = np.arange(len(dst)) - np.searchsorted(dst, dst)
        self.ups, self.w = np.zeros((m.N, 4), int), np.zeros((m.N, 4))
        self.ups[dst, pos], self.w[dst, pos] = src, w
        level, active = np.zeros(m.N, int), self.w > 0
        for _ in range(m.N):
            new = np.where(active, level[self.ups] + 1, 0).max(axis=1)
            if np.array_equal(new, level):
                break
            level = new
            if level.max() > m.N:
                raise RuntimeError("the flow of the solids has a loop")
        by = np.argsort(level, kind="stable")
        self.levels = np.split(by, np.searchsorted(level[by], np.arange(1, level.max() + 1)))
        self.leave = self.fl["bot"] / np.maximum(out[m.idx[-1]], 1e-30)      # share of the outflow of the bottom cells that leaves the model

    # ------------------------------------------------------------------ amounts
    def march(self, R: dict, t: np.ndarray, sink: bool = False) -> dict:
        """Carry ore, coke and liquid through the furnace with the rates R (reduced in place where a material runs out)."""
        m, N, nr = self.m, self.m.N, self.m.nr
        V = m.V.ravel()
        r = {k: R[k].ravel().copy() for k in ("R1", "R2", "R3", "R4", "R5", "R6")}
        lo, hi = self.range
        phi = np.clip((t.ravel() - lo) / (hi - lo), 0.0, 1.0)
        col = np.tile(np.arange(nr), m.nz)
        # solids leaving each cell: hematite as charged (tracer), still solid, oxygen removed, limestone gone, limestone, coke, volumes, mass
        # with several ores also H and O of every ore (H0, O0, H1, ...); H and O are their sums
        names = ("Ho", "H", "O", "Lg", "L", "C", "Vo", "Vc", "M")
        ores = range(len(m.ore_names))
        if ores:
            r.update({k: R[k].reshape(len(ores), N).copy() for k in ("R1o", "R5o")})
            names += tuple(f"{q}{i}" for q in "HO" for i in ores)
        if m.true_heat:                                          # gangue and limestone that are still solid, for the heat contents
            names += ("Gs", "Ls")
        X = {k: np.zeros(N) for k in names}
        start = dict(Ho=self.H0, H=self.H0, O=3 * m.fs0 * self.H0, Lg=0 * self.L0, L=self.L0, C=self.C0, Vo=m.Fs_j * self.fo0,
                     Vc=m.Fs_j * (1 - self.fo0), M=self.M0)
        for i in ores:
            start.update({f"H{i}": self.H0 * m.ore_share[i], f"O{i}": 3 * m.fs0 * self.H0 * m.ore_share[i]})
        per_ore = tuple(f"{q}{i}" for q in "HO" for i in ores)
        if m.true_heat:
            start.update(Gs=m.stock.gangue, Ls=self.L0)
        In = {k: np.zeros(N) for k in ("H", "O", "C", "M", *per_ore)}
        with_ore = ("Gs", "Ls") if m.true_heat else ()           # they melt together with the ore
        melt = {k: np.zeros(N) for k in ("H", "O", "M", *with_ore)}
        capped = np.zeros(N, bool)
        top = m.idx[0]
        for c in self.levels:
            up, w = self.ups[c], self.w[c]
            x = {k: (w * X[k][up]).sum(axis=1) for k in names}
            first = c < nr
            for k in names:
                x[k][first] += start[k][c[first]] if not np.isscalar(start[k]) else start[k]
            for k in In:
                In[k][c] = x[k]
            for i in ores:                                        # every ore by itself: not more oxygen than it still holds
                tot, cap = V[c] * (r["R1o"][i, c] + r["R5o"][i, c]), np.maximum(3 * x[f"H{i}"] - x[f"O{i}"], 0.0)
                f = np.where(tot > cap, cap / np.maximum(tot, 1e-30), 1.0)
                capped[c] |= tot > cap * (1 + 1e-12)
                r["R1o"][i, c] *= f
                r["R5o"][i, c] *= f
                x[f"O{i}"] = x[f"O{i}"] + tot * f
            if ores:
                r["R1"][c], r["R5"][c] = r["R1o"][:, c].sum(axis=0), r["R5o"][:, c].sum(axis=0)
            # indirect reduction: not more oxygen than the solid ore still holds
            tot, cap = V[c] * (r["R1"][c] + r["R5"][c]), np.maximum(3 * x["H"] - x["O"], 0.0)
            f = np.where(tot > cap, cap / np.maximum(tot, 1e-30), 1.0)
            capped[c] |= tot > cap
            r["R1"][c] *= f
            r["R5"][c] *= f
            dO = V[c] * (r["R1"][c] + r["R5"][c])
            x["O"] = x["O"] + dO
            dL = np.minimum(V[c] * r["R4"][c], np.maximum(x["L"] - x["Lg"], 0.0))
            r["R4"][c] = dL / V[c]
            x["Lg"] = x["Lg"] + dL
            x["M"] = x["M"] - 16 * dO - 44 * dL
            # coke: not more than there is (keep 5 % so that a bed remains)
            use, have = 12 * V[c] * (r["R2"][c] + r["R6"][c] + r["R3"][c]), 0.95 * x["C"]
            f = np.where(use > have, have / np.maximum(use, 1e-30), 1.0)
            for k in ("R2", "R6", "R3"):
                r[k][c] *= f
            left = 1.0 - use * f / np.maximum(x["C"], 1e-30)
            x["C"], x["Vc"] = x["C"] * left, x["Vc"] * left
            # melting: the solid ore left is at most (1 - phi) of what was charged into this stream
            stay = np.minimum(x["H"], x["Ho"] * (1.0 - phi[c])) / np.maximum(x["H"], 1e-30)
            for k in melt:
                melt[k][c] = x[k] * (1 - stay)
            for k in ("H", "O", "M", "Vo", *per_ore, *with_ore):
                x[k] = x[k] * stay
            for k in names:
                X[k][c] = x[k]
        # liquid: straight down each column
        g = lambda a: a.reshape(m.nz, nr)                         # noqa: E731
        Hl = np.cumsum(g(melt["H"]), axis=0)
        r3 = g(r["R3"]).copy()
        Vv = m.V
        Ol = np.zeros(nr)
        O_l, O_in = np.zeros((m.nz, nr)), np.zeros((m.nz, nr))
        for i in range(m.nz):
            O_in[i] = Ol + g(melt["O"])[i]
            cap = np.maximum(3 * Hl[i] - O_in[i], 0.0) / Vv[i]
            capped[m.idx[i]] |= (r3[i] > cap) & (r3[i] > 0)
            r3[i] = np.minimum(r3[i], cap)
            Ol = O_in[i] + Vv[i] * r3[i]
            O_l[i] = Ol
        # the coke stream above used R3 before this cut; the loop marches twice per iteration, so the second pass has the cut value
        r["R3"] = r3.ravel()
        Ml = np.cumsum(g(melt["M"]) - 16 * Vv * r3, axis=0)
        for k in r:
            R[k] = r[k].reshape(*r[k].shape[:-1], m.nz, nr)
        d = {k: g(X[k]) for k in names}
        tiny = 1e-12 * self.H0.sum()
        frac = lambda O, H, before: np.where(H > tiny, O / (3 * np.maximum(H, tiny)), before)         # noqa: E731
        fs_solid = np.minimum(frac(d["O"], d["H"], 1.0), 1.0)
        fs_liquid = np.minimum(frac(O_l, Hl, 0.0), 1.0)
        H = np.maximum(d["H"] + Hl, tiny)
        vol = d["Vo"] + d["Vc"]
        out = dict(fs_solid=fs_solid, fs_liquid=fs_liquid, fs=np.minimum((d["O"] + O_l) / (3 * H), 1.0),
                   fs_in=np.minimum(frac(g(In["O"]), g(In["H"]), fs_solid), 1.0),
                   fl=np.clip(d["Lg"] / np.maximum(d["L"], 1e-30), 0.0, 1.0), melted=1.0 - d["H"] / np.maximum(d["Ho"], tiny),
                   fo=d["Vo"] / np.maximum(vol, 1e-30), H=d["H"], C=d["C"], M_ore=d["M"], M=d["M"] + d["C"], Hl=Hl, Ml=np.maximum(Ml, 0.0),
                   melt_M=g(melt["M"]), melt_H=g(melt["H"]), Ho=d["Ho"], volume=vol, capped=capped.reshape(m.nz, nr))
        if m.true_heat:
            # fs of the ore that melts in the cell is that of the solid ore there: both leave with the same O / H
            out.update(Gs=d["Gs"], Ls=d["Ls"], melt_Gs=g(melt["Gs"]), melt_Ls=g(melt["Ls"]), Gl=np.cumsum(g(melt["Gs"]), axis=0),
                       Ll=np.cumsum(g(melt["Ls"]), axis=0), fs_melt=np.minimum(frac(g(melt["O"]), g(melt["H"]), fs_solid), 1.0))
            if ores:
                out["H_o"] = np.stack([d[f"H{i}"] for i in ores])
        if ores:
            pair = lambda D, before: [np.minimum(frac(g(D[f"O{i}"]), g(D[f"H{i}"]), before[i]), 1.0) for i in ores]     # noqa: E731
            out["fs_o"] = np.stack(pair(X, [1.0] * len(ores)))
            out["fs_in_o"] = np.stack(pair(In, out["fs_o"]))
        if sink:
            inflow = np.zeros(N)
            for a in range(4):
                inflow += self.w[:, a] * vol.ravel()[self.ups[:, a]]
            inflow[top] += m.Fs_j
            want = g(inflow) - vol                                # volume that disappeared in the cell
            w = self.q["relax"]
            self.sink = (1 - w) * self.sink + w * want
        return out

    # ------------------------------------------------------------------ local state for the rates and the gas flow
    def initial(self, st: dict):
        """Start: burden as charged, melting by the starting temperatures."""
        m = self.m
        self.flow()
        zero = {k: np.zeros((m.nz, m.nr)) for k in ("R1", "R2", "R3", "R4", "R5", "R6")}
        if m.ore_names:
            zero.update({k: np.zeros((len(m.ore_names), m.nz, m.nr)) for k in ("R1o", "R5o")})
        self.state = self.march(zero, st["t"])
        self.state["fs_solid"] = np.where(st["fs"] < 1, st["fs"], 1.0)
        self.state["fs_liquid"] = self.state["fs_solid"].copy()
        if m.ore_names:
            self.state["fs_o"] = np.minimum(st["fs_o"], 1.0)
        st["tl"] = st["t"].copy()

    def rates(self, st: dict, t_shift: float = 0.0) -> dict:
        m, s = self.m, self.state
        rho = pr.gas_density_std(st["y"], st["w"], m._h2o(st))
        G = rho * np.hypot(st["Nz"], st["Nr"])
        tt = st["t"] + t_shift
        env = m._env_arrays()
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            raw = kv.rates(st["T"], tt, s["fs_solid"], st["fl"], st["x"], st["y"], st["w"], st["v"], st["p"], rho, G, env, m.kin, m.opts)
        fo = self.fo0[None, :]
        ore, coke = s["fo"] / fo, (1 - s["fo"]) / (1 - fo)
        done = s["fs_solid"] >= 1.0
        # R3 needs the melt: full rate (surface of the coke) where all ore of the column has passed as liquid
        wet = np.clip(s["Hl"] / self.H0[None, :], 0.0, 1.0)
        out = {"R1": np.where(done, 0.0, raw["R1"] * ore), "R5": np.where(done, 0.0, raw["R5"] * ore),
                "R4": np.where(st["fl"] >= 1.0, 0.0, raw["R4"] * ore), "R2": raw["R2"] * coke, "R6": raw["R6"] * coke,
                "R3": np.where(s["fs_liquid"] >= 1.0, 0.0, wet * kv.rate_R3(tt, s["fs_liquid"], env, m.kin)), "phi": s["melted"]}
        if m.ore_names:
            r1, r5 = m.ore_rates(st, tt, s["fs_o"], rho, G)
            out.update(R1o=r1 * ore, R5o=r5 * ore, R1=(r1 * ore).sum(axis=0), R5=(r5 * ore).sum(axis=0))
        return out

    def bed(self):
        """(ore share, coke void, coke size) of every cell; the deadman has its own coke."""
        m = self.m
        _, d_c, _ = m._lay_d
        e = np.broadcast_to(np.asarray(m._lay["void_coke"], float), (m.nz, m.nr))
        d = np.broadcast_to(np.asarray(d_c, float), (m.nz, m.nr))
        return self.state["fo"], np.where(self.deadman, self.q["deadman_void"], e), np.where(self.deadman, self.q["deadman_d"], d)

    # ------------------------------------------------------------------ heat
    def heat_contents(self, t: np.ndarray, tl: np.ndarray) -> dict:
        """Heat flows above 25 C with the heat contents of enthalpy.py: (kcal/hr, slope with the temperature) of the solids that leave every cell,
        of the ore that melts in it (at the temperature of the solids, molten) and of the liquid that leaves it, and the heat of fusion [kcal/hr]."""
        m, s = self.m, self.state
        b = lambda H, L, C, G: en.Burden(H, L, C, G, m.stock.shares, m.stock.t_range)       # noqa: E731
        fs, one, no = s["fs_solid"], np.ones_like(t), np.zeros_like(t)
        if m.ore_names:
            fs = [(h / np.maximum(s["H"], 1e-30), f) for h, f in zip(s["H_o"], s["fs_o"])]
        molten = b(s["melt_H"], s["melt_Ls"], no, s["melt_Gs"])
        return dict(solid=b(s["H"], s["Ls"], s["C"], s["Gs"]).heat(t, fs, s["fl"], s["C"], molten=0.0),
                    melt=molten.heat(t, s["fs_melt"], one, no, molten=1.0), fusion=molten.heat(t, s["fs_melt"], one, no, parts=True, molten=1.0),
                    liquid=b(s["Hl"], s["Ll"], no, s["Gl"]).heat(tl, s["fs_liquid"], one, no, molten=1.0))

    def liquid_area(self, slag: float) -> np.ndarray:
        """Wetted surface [m2/m3 bed].

        onda: a_w / a_t = 1 - exp(-1.45 (sigma_c / sigma)^0.75 Re^0.1 Fr^-0.05 We^0.2), Onda et al. (1968); one liquid with the means by mass of
        iron and slag (Shen et al. 2015), the volume follows both densities.
        niu: a_w / a_t = 0.400 Re^0.218 We^0.0428 Fr^-0.0238 (1 + cos theta)^-0.0235, Niu et al. (1996), for iron and slag apart; the two
        surfaces are added, up to the whole surface of the coke.
        slag: mass share of the slag in the liquid."""
        q, m = self.q, self.m
        mean = lambda a, b: (1 - slag) * q[a] + slag * q[b]            # noqa: E731
        mu, sigma = mean("mu", "mu_slag"), mean("sigma", "sigma_slag")
        rho = 1.0 / ((1 - slag) / q["rho"] + slag / q["rho_slag"])
        _, void, d = self.bed()
        at = 6.0 * (1.0 - void) / d
        L = np.maximum(self.state["Ml"] / 3600.0 / (m.V / m.dz), 1e-9)          # kg/m2 s
        if q["area"] == "niu":
            total = 0.0
            for share, (rho, mu, sigma, angle) in ((1 - slag, q["niu_metal"]), (slag, q["niu_slag"])):
                if share > 0:
                    u, s = share * L / rho, 1.0 - void
                    total = total + 0.400 * (rho * u * d / (mu * s)) ** 0.218 * (rho * u ** 2 * d / (sigma * s ** 2)) ** 0.0428 * (
                        u ** 2 / (d * 9.81 * s ** 2)) ** -0.0238 * (1 + math.cos(math.radians(angle))) ** -0.0235
            return at * np.minimum(total, 1.0) * np.minimum(L / 1e-3, 1.0)          # no surface without liquid
        Re, Fr, We = L / (at * mu), L ** 2 * at / (rho ** 2 * 9.81), L ** 2 / (rho * sigma * at)
        return at * -np.expm1(-1.45 * (q["sigma_c"] / sigma) ** 0.75 * Re ** 0.1 * Fr ** -0.05 * We ** 0.2)

    def liquid_exchange(self, T, G, kg_gas, hot) -> tuple[np.ndarray, np.ndarray]:
        """Heat transfer liquid-gas and liquid-coke [kcal/m3 hr K]. kg_gas: conductivity of the gas [kcal/m hr K]; hot: factor of Table III."""
        q, m, s = self.q, self.m, self.state
        dl = 0.695 / math.sqrt(q["rho"] * 9.81 / q["sigma"])       # drop size without gas drag and dynamic holdup, Table II
        present = np.clip(s["Ml"] / np.maximum(0.05 * s["Ml"].max(), 1e-9), 0.0, 1.0)
        slag = min(max(m.case["operation"]["Ws"], 0.0) / max(s["Ml"][-1].sum(), 1.0), 1.0)
        a = self.liquid_area(slag) if q["area"] in ("onda", "niu") else 6.0 * q["holdup"] / dl * present
        mu = pr.viscosity(T)
        hg = (2.0 + 0.6 * np.sqrt(dl * G / mu) * m.Pr ** (1 / 3)) * kg_gas / dl
        _, _, dc = self.bed()
        A = m.V / m.dz
        rho = 1.0 / ((1 - slag) / q["rho"] + slag / q["rho_slag"])
        U = s["Ml"] / 3600.0 / rho / A / q["holdup"]               # m/s
        cp = (m.Cs_ab[0] + m.Cs_ab[1] * 1800.0) * 4186.8
        Pr = cp * q["mu"] / q["k"]
        Re = q["rho"] * U * dc / q["mu"]
        hs = hot * q["k"] / dc * 2 * np.sqrt(Re * Pr) / (1.55 * math.sqrt(Pr) + 3.09 * math.sqrt(0.372 - 0.15 * Pr)) * W_TO_KCAL
        return q["heat"] * hg * a, q["heat"] * hs * a
