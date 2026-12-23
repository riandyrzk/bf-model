"""Finite element model of Yagi, Takeda & Omori, Trans. ISIJ 22 (1982) 884-892: gas flow through the ore and coke
layers (vectorial Ergun equation) together with the heat exchange between gas and burden, axisymmetric (r, z).

No reactions, as in the paper. SI units; z upward from the hearth bottom. Data: data/yagi1982.yaml.
"""
from __future__ import annotations

import csv
import math
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from .config import DATA_DIR, deep_merge, load_yaml
from .properties import gas_cp, viscosity
from .validation import VALID_DIR

RGAS, KCAL = 8.314, 4186.8
NC = 10                      # columns of the paper's element drawings
ORE, COKE, COHESIVE, RACEWAY = range(4)


@lru_cache(maxsize=1)
def _config() -> dict:
    return load_yaml(DATA_DIR / "yagi1982.yaml")


def config(overrides: dict | None = None) -> dict:
    return deep_merge(_config(), overrides)


# ------------------------------------------------------------------ mesh

class Shape:
    """Furnace wall and the inclined layer surfaces z = z_c + r tan(angle)."""

    def __init__(self, cfg: dict):
        p = np.array(cfg["furnace"]["profile"], float)
        self.z, self.R = p[:, 0], p[:, 1]
        self.a = cfg["angles"]
        self.top = cfg["furnace"]["z_centre"]
        seg = math.pi * np.diff(self.z) * (self.R[1:] ** 2 + self.R[1:] * self.R[:-1] + self.R[:-1] ** 2) / 3
        self.V = np.r_[0.0, np.cumsum(seg)]

    def radius(self, z):
        return np.interp(z, self.z, self.R)

    def slope(self, zc: float, kind: str) -> float:
        """tan of the surface angle: the steeper one falls to the other at z_equal, then both to 0 at z_flat (Sec. III)."""
        a, low = self.a, min(self.a["ore"], self.a["coke"])
        if zc >= a["z_equal"]:
            ang = low + (a[kind] - low) * (zc - a["z_equal"]) / (self.top - a["z_equal"])
        else:
            ang = low * max(zc - a["z_flat"], 0.0) / (a["z_equal"] - a["z_flat"])
        return math.tan(math.radians(ang))

    def wall(self, zc: float, t: float) -> float:
        """Height at which the surface meets the wall."""
        z = zc + self.radius(zc) * t
        for _ in range(60):
            z = zc + self.radius(z) * t
        return float(z)

    def volume_below(self, zc: float, kind: str) -> float:
        t = self.slope(zc, kind)
        zw = self.wall(zc, t)
        i = int(np.clip(np.searchsorted(self.z, zw) - 1, 0, len(self.z) - 2))
        R, R0 = self.radius(zw), self.R[i]
        return self.V[i] + math.pi * (zw - self.z[i]) * (R * R + R * R0 + R0 * R0) / 3 - math.pi * R ** 3 * t / 3


@dataclass
class Mesh:
    r: np.ndarray            # nodes
    z: np.ndarray
    tri: np.ndarray          # (ne, 3)
    layer: np.ndarray        # per element: layer number, 1 = ore layer at the top
    col: np.ndarray          # per element: column of the paper's drawing, 1 = axis
    kind: np.ndarray         # ORE, COKE, COHESIVE or RACEWAY
    solid: np.ndarray        # burden moves here
    top: np.ndarray          # node numbers on the bed surface
    wall: np.ndarray         # (n, 2) node pairs on the wall
    inlet: np.ndarray        # (n, 2) node pairs at the tuyeres
    wall_nodes: np.ndarray   # wall node of each layer surface, from the top
    B: np.ndarray = field(default=None)      # gradient of the shape functions (ne, 3)
    C: np.ndarray = field(default=None)
    area: np.ndarray = field(default=None)
    rc: np.ndarray = field(default=None)
    zc: np.ndarray = field(default=None)

    def __post_init__(self):
        r, z = self.r[self.tri], self.z[self.tri]
        d = (r[:, 1] - r[:, 0]) * (z[:, 2] - z[:, 0]) - (r[:, 2] - r[:, 0]) * (z[:, 1] - z[:, 0])
        self.area = d / 2
        self.B = np.stack([z[:, 1] - z[:, 2], z[:, 2] - z[:, 0], z[:, 0] - z[:, 1]], 1) / d[:, None]
        self.C = np.stack([r[:, 2] - r[:, 1], r[:, 0] - r[:, 2], r[:, 1] - r[:, 0]], 1) / d[:, None]
        self.rc, self.zc = r.mean(1), z.mean(1)

    @property
    def vol(self):
        return 2 * math.pi * self.rc * self.area


def build_mesh(cfg: dict, mesh: str, refine: int = 1, cohesive: bool = True, raceway: bool = True, roots: bool = True) -> Mesh:
    s, m = Shape(cfg), cfg["meshes"][mesh]
    zc, kinds = [s.top], ["ore"]                                    # kind of the material whose top surface this is
    V = s.volume_below(s.top, "ore")
    while True:
        V -= m["V_ore"] if kinds[-1] == "ore" else m["V_coke"]
        nxt = "coke" if kinds[-1] == "ore" else "ore"
        if V < 0.3 * m["V_coke"]:
            break
        zc.append(brentq(lambda q: s.volume_below(q, nxt) - V, 0.0, zc[-1]))
        kinds.append(nxt)
    zc.append(0.0), kinds.append("coke")
    f = np.linspace(0, 1, NC * refine + 1)
    rows = []
    for z0, k in zip(zc, kinds):
        t = s.slope(z0, k)
        rr = f * s.radius(s.wall(z0, t))
        rows.append((rr, z0 + rr * t))
    R, Z = [rows[0][0]], [rows[0][1]]
    lay = []
    for i in range(len(rows) - 1):
        for j in range(1, refine + 1):
            z = rows[i][1] + (rows[i + 1][1] - rows[i][1]) * j / refine
            Rw = s.radius(z[-1])
            R.append(f * Rw), Z.append(z)
            lay.append(i + 1)
    R, Z = np.array(R), np.array(Z)
    nz, nr = R.shape
    n = np.arange(nz * nr).reshape(nz, nr)
    tri, layer, col = [], [], []
    for i in range(nz - 1):
        for j in range(nr - 1):
            a, b, c, d = n[i + 1, j], n[i + 1, j + 1], n[i, j + 1], n[i, j]
            tri += [(a, b, c), (a, c, d)] if j % 2 else [(a, b, d), (b, c, d)]
            layer += [lay[i]] * 2
            col += [j // refine + 1] * 2
    r, z, tri, layer, col = R.ravel(), Z.ravel(), np.array(tri), np.array(layer), np.array(col)
    # material of each element
    kind = np.where(layer % 2 == 1, ORE, COKE)
    zm = np.zeros((layer.max() + 1, NC + 1))
    for k in range(1, layer.max() + 1):
        for j in range(1, NC + 1):
            zm[k, j] = z[tri[(layer == k) & (col == j)]].mean()
    if cohesive:
        for j in range(1, NC + 1):
            here = [k for k, (lo, hi) in m["cohesive"].items() if lo <= j <= hi]
            if roots or j < NC:
                kind[np.isin(layer, here) & (col == j)] = COHESIVE
            kind[(layer > max(here)) & (col == j) & (kind == ORE)] = COKE       # molten below: coke bed only
    zw = np.array([row[1][-1] for row in rows])
    lo, hi = (int(np.argmin(np.abs(zw - q))) for q in m["raceway"]["z"])       # raceway = whole layers hi+1 .. lo
    race = (layer > hi) & (layer <= lo) & (col > NC - m["raceway"]["columns"])
    if raceway:
        kind[race] = RACEWAY
    wall = np.stack([n[1:, -1], n[:-1, -1]], 1)
    wl = np.array(lay)
    inlet = wall[(wl > hi) & (wl <= lo)]
    zcen, rcen = z[tri].mean(1), r[tri].mean(1)
    solid = np.ones(len(tri), bool)
    if "dead_zone" in m:
        z0, z1 = m["dead_zone"], zw[lo]                        # foot of the raceway
        r1 = s.R[0] * (1 - m["raceway"]["columns"] / NC)
        # whole paper cells, so that a cell is either moving or dead
        zq, rq = zm[layer, col], (col - 0.5) / NC * s.radius(zcen)
        solid = ((zq > np.interp(rq, [0, r1], [z0, z1])) & (layer <= lo)) | race
    return Mesh(r, z, tri, layer, col, kind, solid, n[0], wall, inlet, n[::refine, -1])


# ------------------------------------------------------------------ physics

def bed_properties(cfg: dict, m: Mesh, sizes: str | None = None):
    """Particle diameter, shape factor and voidage of each element (Table 2, or Fig. 6 with Eqs. 21-22)."""
    keys = ("ore", "coke", "cohesive", "raceway")
    d, phi, e = (np.array([cfg["layers"][k][q] for k in keys])[m.kind] for q in ("d", "phi", "void"))
    if sizes:
        t = cfg["size_distribution"][sizes]
        do, dc = (np.interp((m.col - 0.5) / NC, t["r"], t[k]) / 100 for k in ("ore", "coke"))
        ore, coke = np.isin(m.kind, (ORE, COHESIVE)), m.kind == COKE
        d = np.where(ore, do, np.where(coke, dc, d))
        e = np.where(m.kind == ORE, void_ore(do), np.where(coke, void_coke(dc), e))
    return d, phi, e


def void_ore(d):
    return 0.403 * (100 * d) ** 0.14              # Eq. (21), d in m


def void_coke(d):
    return 0.153 * np.log10(d) + 0.724            # Eq. (22), d in m


def _assemble(m: Mesh, blocks, n: int):
    """blocks: (row offset, column offset, (ne, 3, 3) element matrices)"""
    i = np.repeat(m.tri, 3, axis=1).ravel()
    j = np.tile(m.tri, (1, 3)).ravel()
    return coo_matrix((np.concatenate([b.ravel() for *_, b in blocks]),
                       (np.concatenate([i + a for a, *_ in blocks]), np.concatenate([j + b for _, b, _ in blocks]))), shape=(n, n)).tocsr()


def _edge_load(m: Mesh, edges: np.ndarray, total: float) -> np.ndarray:
    """Nodal loads of a flux spread evenly over the wall edges; sum = total."""
    out = np.zeros(len(m.r))
    ra, rb = m.r[edges[:, 0]], m.r[edges[:, 1]]
    L = np.hypot(ra - rb, m.z[edges[:, 0]] - m.z[edges[:, 1]])
    q = total / (math.pi * np.sum((ra + rb) * L))
    np.add.at(out, edges[:, 0], q * math.pi * L * (2 * ra + rb) / 3)
    np.add.at(out, edges[:, 1], q * math.pi * L * (ra + 2 * rb) / 3)
    return out


def _dirichlet(K, b, nodes, values):
    keep = np.ones(K.shape[0])
    keep[nodes] = 0.0
    D = coo_matrix((keep, (np.arange(len(keep)),) * 2), shape=K.shape).tocsr()
    b = keep * b
    b[nodes] = values
    return D @ K + coo_matrix((1 - keep, (np.arange(len(keep)),) * 2), shape=K.shape).tocsr(), b


@dataclass
class Result:
    mesh: Mesh
    P: np.ndarray            # nodes [Pa]
    G: np.ndarray            # elements (ne, 2) [kg/m2 s]
    Tg: np.ndarray           # nodes [K]
    Ts: np.ndarray | None
    Gs: np.ndarray | None    # burden mass flux (ne, 2)
    meta: dict

    def at(self, name: str, r, z) -> np.ndarray:
        """P [MPa], Tg, Ts at points; G = magnitude of the flow averaged over an ore + coke pair and column."""
        from matplotlib.tri import LinearTriInterpolator, Triangulation
        tr = Triangulation(self.mesh.r, self.mesh.z, self.mesh.tri)
        v = {"P": self.P / 1e6, "Tg": self.Tg, "Ts": self.Ts}.get(name) if name != "G" else self.mean_flow()
        return np.ma.filled(LinearTriInterpolator(tr, v)(np.asarray(r, float), np.asarray(z, float)), np.nan)

    def mean_flow(self) -> np.ndarray:
        """Nodal |G| after averaging over ore + coke pairs ("averaged mass velocity", Figs. 8(D)-9(D))."""
        m = self.mesh
        pair = (m.layer - 1) // 2
        key = pair * (NC + 1) + m.col
        w = np.bincount(key, m.vol)
        g = np.hypot(*(np.bincount(key, m.vol * self.G[:, k]) / np.where(w > 0, w, 1) for k in (0, 1)))
        zc = np.bincount(key, m.vol * m.zc) / np.where(w > 0, w, 1)
        out = np.zeros(len(m.r))
        cols = [np.array([k for k in range(pair.max() + 1) if w[k * (NC + 1) + j] > 0]) * (NC + 1) + j for j in range(1, NC + 1)]
        R = np.interp(m.z, *self.meta["wall"])
        f = m.r / R * NC - 0.5
        j0 = np.clip(np.floor(f).astype(int), 0, NC - 2)
        t = np.clip(f - j0, 0, 1)
        for i in range(len(m.r)):
            a, b = (np.interp(-m.z[i], -zc[cols[j]], g[cols[j]]) for j in (j0[i], j0[i] + 1))
            out[i] = a + t[i] * (b - a)
        return out


def _gas_flow(cfg, m, props, Tg, P, W, vector, tol=1e-4, it=200):
    """Eqs. (1)-(12): pressure and mass velocity for a given gas temperature field."""
    d, phi, e = props
    T = Tg[m.tri].mean(1)
    mu = viscosity(T) / 3600.0
    load = _edge_load(m, m.inlet, W)
    a = None
    G = np.zeros((len(m.tri), 2))
    for k in range(it):
        rho = P[m.tri].mean(1) * cfg["gas"]["M"] * 1e-3 / (RGAS * T)
        f1 = 150 * ((1 - e) / (phi * d)) ** 2 * mu / (rho * e ** 3)
        f2 = 1.75 * (1 - e) / (rho * phi * d * e ** 3)
        grad = np.stack([np.einsum("ij,ij->i", m.B, P[m.tri]), np.einsum("ij,ij->i", m.C, P[m.tri])], 1)
        drive = np.repeat(np.hypot(*grad.T)[:, None], 2, 1) if vector else np.abs(grad)
        new = 2 / (f1[:, None] + np.sqrt(f1[:, None] ** 2 + 4 * f2[:, None] * drive))      # a0 of Eq. (3)
        a = new if a is None else np.sqrt(a * new)
        K = m.vol[:, None, None] * (a[:, 0, None, None] * m.B[:, :, None] * m.B[:, None] + a[:, 1, None, None] * m.C[:, :, None] * m.C[:, None])
        A, b = _dirichlet(_assemble(m, [(0, 0, K)], len(m.r)), load, m.top, cfg["operation"]["P_top"])
        old, last = G, P
        P = spsolve(A.tocsc(), b)
        G = -a * np.stack([np.einsum("ij,ij->i", m.B, P[m.tri]), np.einsum("ij,ij->i", m.C, P[m.tri])], 1)
        if np.max(np.hypot(*(G - old).T)) < tol * np.max(np.hypot(*G.T)) and np.max(np.abs(P / last - 1)) < 0.1 * tol:
            return P, G, True
    return P, G, False


def _solid_flow(cfg, m):
    """Eqs. (19)-(20): potential flow of the burden to the tuyeres. Mass flux of ore + coke [kg/m2 s]."""
    o = cfg["operation"]
    total = (o["ore_charge"] + o["coke_charge"]) * o["charges"]
    K = (m.vol * m.solid)[:, None, None] * (m.B[:, :, None] * m.B[:, None] + m.C[:, :, None] * m.C[:, None])
    A = _assemble(m, [(0, 0, K)], len(m.r))
    dead = np.setdiff1d(np.arange(len(m.r)), m.tri[m.solid])
    A, b = _dirichlet(A, -_edge_load(m, m.inlet, total), np.r_[m.top, dead], 0.0)
    phi = spsolve(A.tocsc(), b)
    return -np.stack([np.einsum("ij,ij->i", m.B, phi[m.tri]), np.einsum("ij,ij->i", m.C, phi[m.tri])], 1) * m.solid[:, None]


def _transport(m, flux, cap, k):
    """Element matrices of cap flux.grad(T) - div(k grad T), with streamline upwinding, and the weight of the exchange term."""
    u = np.einsum("ij,i->ij", m.B, flux[:, 0]) + np.einsum("ij,i->ij", m.C, flux[:, 1])        # flux.grad N
    s = np.sum(np.abs(u), 1)
    mag = np.hypot(*flux.T)
    h = np.where(s > 1e-12, 2 * mag / np.maximum(s, 1e-12), 0.0)                              # element length along the flow
    pe = cap * mag * h / (2 * k)
    tau = np.where(mag > 1e-9, h / (2 * np.maximum(mag, 1e-9)) * np.where(pe > 3, 1 - 1 / np.maximum(pe, 1e-9), pe / 3), 0.0)
    w = 1 / 3 + tau[:, None] * u                                                               # test function at the centroid
    M = (m.vol * cap)[:, None, None] * w[:, :, None] * u[:, None]
    M += (m.vol * k)[:, None, None] * (m.B[:, :, None] * m.B[:, None] + m.C[:, :, None] * m.C[:, None])
    return M


def solve(case: str = "4", refine: int = 1, overrides: dict | None = None) -> Result:
    """Cases 1-5 of Table 3 (gas flow only) and "A", "B" (gas flow with heat transfer, Figs. 8 and 9)."""
    if case not in ("1", "2", "3", "4", "5", "A", "B"):
        raise ValueError(f"unknown case {case}")
    cfg = config(overrides)
    heat = case in ("A", "B")
    if case in ("1", "2"):
        cfg["angles"] = {**cfg["angles"], "coke": 35.0, "ore": 30.0}
    m = build_mesh(cfg, "fig8" if heat else "fig2", refine, cohesive=case not in ("1", "2", "3"),
                   raceway=case not in ("1", "2", "3"), roots=case != "5")
    props = bed_properties(cfg, m, case if heat else None)
    o, W = cfg["operation"], cfg["gas"]["W"]
    n = len(m.r)
    top = np.interp(m.r, m.r[m.top], m.z[m.top])
    Tg = o["T_top"] + (o["T_gas_in"] - o["T_top"]) * np.clip((top - m.z) / (top - m.z[m.inlet].mean()), 0, 1)
    P = np.full(n, o["P_top"] * 1.2)
    meta = dict(case=case, wall=np.array(cfg["furnace"]["profile"], float).T, W=W, cfg=cfg)
    vector = case == "2" or (heat and cfg["gas"]["ergun_heat"] == "vector")
    P, G, ok = _gas_flow(cfg, m, props, Tg, P, W, vector)
    if not heat:
        return Result(m, P, G, Tg, None, None, {**meta, "converged": ok})
    Gs = _solid_flow(cfg, m)
    Ts, h = Tg - 50.0, cfg["heat"]
    d, phi, e = props
    x = np.r_[Tg, Ts]
    inlet = np.unique(m.inlet)
    fixed, val = np.r_[inlet, n + m.top], np.r_[np.full(len(inlet), o["T_gas_in"]), np.full(len(m.top), o["T_solid_in"])]
    for it in range(60):
        tg, ts = x[:n][m.tri].mean(1), x[n:][m.tri].mean(1)
        g = np.hypot(*G.T)
        cg = _gas_heat_capacity(tg, cfg["gas"]["CO"])
        cs = h["cs_factor"] * (h["Cs"]["a"] + 2 * h["Cs"]["b"] * ts) * KCAL                   # c + T dc/dT of Eq. (16)
        mu = viscosity(tg) / 3600.0
        lam = cg * mu / 0.7
        hp = lam / d * (2 + 0.6 * np.sqrt(g * d / mu) * 0.7 ** (1 / 3))
        ah = h["exchange"] * hp * 6 * (1 - e) / (phi * d)
        kg = lam * e + 0.1 * cg * g * d
        ks = np.full(len(d), float(h["k_solid"]))
        lump = (m.vol * ah / 3)[:, None, None] * np.eye(3)
        blocks = [(0, 0, _transport(m, G, cg, kg) + lump), (0, n, -lump), (n, n, _transport(m, Gs, cs, ks) + lump), (n, 0, -lump)]
        A = _assemble(m, blocks, 2 * n)
        b = np.zeros(2 * n)
        if h["h_wall"]:
            for a_, b_ in ((0, 1), (1, 0)):
                i, j = m.wall[:, a_], m.wall[:, b_]
                w = h["h_wall"] * math.pi * (m.r[i] + m.r[j]) * np.hypot(m.r[i] - m.r[j], m.z[i] - m.z[j]) / 2
                A = A + coo_matrix((w, (i, i)), shape=A.shape).tocsr()
                np.add.at(b, i, w * h["T_ambient"])
        A, b = _dirichlet(A, b, fixed, val)
        new = spsolve(A.tocsc(), b)
        change = np.max(np.abs(new - x) / 1000.0)
        x = x + 0.8 * (new - x)
        P, G, ok = _gas_flow(cfg, m, props, np.clip(x[:n], 290, 2500), P, W, vector)
        if change < 1e-3:
            break
    return Result(m, P, G, x[:n], x[n:], Gs, {**meta, "converged": bool(ok and change < 1e-3), "iterations": it + 1})


def _gas_heat_capacity(T, co):
    """c + T dc/dT of Eq. (15), from Muchi (1967) Eq. (78) [J/kg K]."""
    c, dc = gas_cp(T, co, 0.0, 0.0, 0.0)
    return (c + T * dc) * KCAL


# ------------------------------------------------------------------ comparison with the paper

def _rows(name: str) -> list[dict]:
    with open(VALID_DIR / name, encoding="utf-8") as fh:
        return list(csv.DictReader(r for r in fh if not r.startswith("#")))


def field_points(figure: str) -> dict[str, np.ndarray]:
    """{variable: rows of (r, z, value)} read from the contour lines of Fig. 4, 8 or 9."""
    out: dict = {}
    for q in _rows("yagi1982_fields.csv"):
        if q["figure"] == figure.removeprefix("F"):
            out.setdefault(q["variable"], []).append([float(q[k]) for k in ("r", "z", "value")])
    return {k: np.array(v) for k, v in out.items()}


def wall_points() -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """Fig. 5: {case: (number of the layer surface, pressure at the wall [MPa])}."""
    out: dict = {}
    for q in _rows("yagi1982_wall_pressure.csv"):
        out.setdefault(q["case"], []).append((int(q["surface"]), float(q["P"])))
    return {k: (np.array([a for a, _ in v]), np.array([b for _, b in v])) for k, v in out.items()}


def wall_pressure(res: Result) -> np.ndarray:
    """Pressure [MPa] at the wall end of each layer surface, from the bed surface down."""
    return res.P[res.mesh.wall_nodes] / 1e6


def _error(variable: str, model, value, top: float) -> dict:
    d = model - value
    ref = np.mean(value) - (top if variable.startswith("P") else 0.0)      # pressure: against the pressure drop
    rmse = float(np.sqrt(np.mean(d ** 2)))
    return dict(variable=variable, n=len(d), rmse=rmse, bias=float(d.mean()), max_abs=float(np.abs(d).max()), nrmse=100 * rmse / float(ref))


def errors(res: Result, points: dict | None = None) -> list[dict]:
    """Error at the points of the paper; nrmse = RMSE / mean, for the pressure RMSE / mean drop below the bed surface."""
    case, top = res.meta["case"], config()["operation"]["P_top"] / 1e6
    pts = points or field_points(config()["views"][case]["figure"])
    out = [_error(v, res.at(v, p[:, 0], p[:, 1]), p[:, 2], top) for v, p in pts.items()]
    if case in wall_points():
        k, p = wall_points()[case]
        out.append(_error("P_wall", wall_pressure(res)[k - 1], p, top))
    return out


def heat_balance(res: Result) -> dict:
    """Heat given up by the gas and taken up by the burden over the whole bed [MW] (enthalpy at the boundaries)."""
    cfg, m = res.meta["cfg"], res.mesh
    h = cfg["heat"]
    ab = h["Cs"]
    Hs = lambda t: h["cs_factor"] * (ab["a"] * t + ab["b"] * t * t) * KCAL      # noqa: E731
    Hg = lambda t: gas_cp(t, cfg["gas"]["CO"], 0.0, 0.0, 0.0)[0] * t * KCAL     # noqa: E731
    o = cfg["operation"]
    solids = (o["ore_charge"] + o["coke_charge"]) * o["charges"]
    tn = m.top                                                                  # gas leaving through the bed surface
    el = {tuple(sorted(p)): e for e, t in enumerate(m.tri) for p in ((t[0], t[1]), (t[1], t[2]), (t[0], t[2]))
          if m.layer[e] == 1}
    w, q = 0.0, 0.0
    for a, b in zip(tn[:-1], tn[1:]):
        e = el[tuple(sorted((a, b)))]
        dr, dz = m.r[b] - m.r[a], m.z[b] - m.z[a]
        f = math.pi * (m.r[a] + m.r[b]) * (res.G[e, 1] * dr - res.G[e, 0] * dz)
        w += f
        q += f * Hg((res.Tg[a] + res.Tg[b]) / 2)
    out = _edge_load(m, m.inlet, solids)
    return dict(gas=(res.meta["W"] * Hg(o["T_gas_in"]) - q * res.meta["W"] / w) / 1e6,
                solid=(float(np.sum(out[out > 0] * Hs(res.Ts[out > 0]))) - solids * Hs(o["T_solid_in"])) / 1e6, gas_out=w)
