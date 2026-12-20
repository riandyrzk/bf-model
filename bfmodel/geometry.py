"""Furnace geometry: an axisymmetric inner profile made of sections.

From top to bottom (depth z measured down from the stock line, as in the paper):

    throat   cylinder, diameter D0, height Lt below the stock line (Lt_above above it, not modelled)
    shaft    cone from D0 to the belly diameter Db, height Ls
    belly    cylinder Db, height Lb
    bosh     cone from Db to the tuyere / hearth diameter D1, height Lbosh  -> tuyere level
    hearth   cylinder D1, height Lh below the tuyeres (outside the model domain; volume only)

The paper (Fig. 5) has no throat below the stock line (Lt = 0), so the furnace files of
B.F. A and D keep the original six numbers. Any other shape can be given point by point as
``profile: {z: [...], D: [...]}`` (depth below stock line and inner diameter, straight lines
in between; the last point is the tuyere level). The models only use ``diameter(z)``, ``H``,
``Db`` (largest diameter) and ``D1`` (diameter at the tuyeres), so every shape works in both
the 1D and the 2D model.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

SECTION_KEYS = ("D0", "Db", "D1", "Ls", "Lb", "Lbosh")
OPTIONAL_KEYS = {"Lt": 0.0, "Lt_above": 0.0, "Lh": 0.0}


@dataclass
class ShaftGeometry:
    D0: float      # throat / stock-line diameter [m]
    Db: float      # belly diameter [m]
    D1: float      # tuyere-level (hearth) diameter [m]
    Ls: float      # shaft height [m]
    Lb: float      # belly height [m]
    Lbosh: float   # bosh height [m]
    Lt: float = 0.0        # throat height below the stock line [m]
    Lt_above: float = 0.0  # throat above the stock line [m] (volume only)
    Lh: float = 0.0        # hearth height below the tuyeres [m] (volume only)
    zp: np.ndarray = field(default=None, repr=False)   # profile points: depth [m]
    Dp: np.ndarray = field(default=None, repr=False)   # profile points: diameter [m]
    custom: bool = False

    def __post_init__(self):
        if self.zp is None:
            z = [0.0]
            D = [self.D0]
            if self.Lt > 0:
                z.append(self.Lt), D.append(self.D0)
            for L, Dn in ((self.Ls, self.Db), (self.Lb, self.Db), (self.Lbosh, self.D1)):
                if L > 0:
                    z.append(z[-1] + L), D.append(Dn)
            self.zp, self.Dp = np.array(z, float), np.array(D, float)
        self.check()

    @classmethod
    def from_dict(cls, d: dict) -> "ShaftGeometry":
        prof = d.get("profile")
        if prof:
            zp = np.asarray(prof["z"], float)
            Dp = np.asarray(prof["D"], float)
            i_b = int(np.argmax(Dp))
            return cls(D0=float(Dp[0]), Db=float(Dp[i_b]), D1=float(Dp[-1]),
                       Ls=float(zp[i_b]), Lb=0.0, Lbosh=float(zp[-1] - zp[i_b]),
                       Lt_above=float(d.get("Lt_above", 0.0)), Lh=float(d.get("Lh", 0.0)),
                       zp=zp, Dp=Dp, custom=True)
        kw = {k: float(d[k]) for k in SECTION_KEYS}
        kw.update({k: float(d.get(k, v) or 0.0) for k, v in OPTIONAL_KEYS.items()})
        return cls(**kw)

    def check(self):
        z, D = self.zp, self.Dp
        if len(z) < 2 or np.any(np.diff(z) <= 0):
            raise ValueError("geometry: depths must increase from the stock line to the tuyeres")
        if np.any(D <= 0):
            raise ValueError("geometry: diameters must be positive")

    # ------------------------------------------------------------------ main quantities
    @property
    def H(self) -> float:
        """Distance from stock line to tuyere level [m] (the model domain)."""
        return float(self.zp[-1])

    @property
    def Lsb(self) -> float:
        return self.Lt + self.Ls + self.Lb

    def sections(self) -> list[dict]:
        """Named sections with their depth range and diameters (for tables and plots)."""
        if self.custom:
            return [dict(name=f"segment {i + 1}", z_top=float(self.zp[i]), z_bot=float(self.zp[i + 1]),
                         D_top=float(self.Dp[i]), D_bot=float(self.Dp[i + 1])) for i in range(len(self.zp) - 1)]
        out, z = [], 0.0
        for name, L, Dt, Db_ in (("throat", self.Lt, self.D0, self.D0), ("shaft", self.Ls, self.D0, self.Db),
                                 ("belly", self.Lb, self.Db, self.Db), ("bosh", self.Lbosh, self.Db, self.D1)):
            if L > 0:
                out.append(dict(name=name, z_top=z, z_bot=z + L, D_top=Dt, D_bot=Db_))
                z += L
        return out

    # Shaft / bosh angles (paper: omega_1, omega_2), for reference against Fig. 5
    @property
    def omega1_deg(self) -> float:
        return math.degrees(math.atan2(self.Ls, (self.Db - self.D0) / 2))

    @property
    def omega2_deg(self) -> float:
        return math.degrees(math.atan2(self.Lbosh, (self.Db - self.D1) / 2))

    def diameter(self, z: float) -> float:
        """Inner diameter D_z at depth z below the stock line."""
        return float(np.interp(z, self.zp, self.Dp))

    def radius(self, z: float) -> float:
        return 0.5 * self.diameter(z)

    def area(self, z: float) -> float:
        return math.pi * self.diameter(z) ** 2 / 4.0

    def wall_area(self, n: int = 2000) -> float:
        """Inner wall area from stock line to tuyere level (A_w in Eq. 83)."""
        zs = np.union1d(np.linspace(0.0, self.H, n + 1), self.zp)
        D = np.interp(zs, self.zp, self.Dp)
        dz = np.diff(zs)
        r1, r2 = D[:-1] / 2, D[1:] / 2
        return float(np.sum(math.pi * (r1 + r2) * np.sqrt(dz ** 2 + (r2 - r1) ** 2)))

    def volume(self, n: int = 2000) -> float:
        """Volume from stock line to tuyere level (the model domain) [m3]."""
        zs = np.union1d(np.linspace(0.0, self.H, n + 1), self.zp)
        A = math.pi * np.interp(zs, self.zp, self.Dp) ** 2 / 4
        return float(np.trapezoid(A, zs))

    def inner_volume(self) -> float:
        """Inner volume including the throat above the stock line and the hearth [m3]."""
        return (self.volume() + math.pi * self.D0 ** 2 / 4 * self.Lt_above
                + math.pi * self.D1 ** 2 / 4 * self.Lh)

    def mesh_rz(self, nz: int = 100, nr: int = 20):
        """Return z (nz,), r (nz, nr) node coordinates."""
        zs = np.linspace(0.0, self.H, nz)
        r = np.array([np.linspace(0.0, self.radius(z), nr) for z in zs])
        return zs, r

    def outline(self):
        """Full inner outline (z, r) from the top of the throat to the hearth bottom, for drawing."""
        z = np.r_[-self.Lt_above, self.zp, self.H + self.Lh] if (self.Lt_above or self.Lh) else self.zp
        D = np.r_[self.Dp[0], self.Dp, self.Dp[-1]] if (self.Lt_above or self.Lh) else self.Dp
        return z, D / 2


def apply_angles(d: dict, shaft_angle: float | None = None, shaft_derive: str = "Ls",
                 bosh_angle: float | None = None, bosh_derive: str = "Lbosh") -> dict:
    """Set the shaft and/or bosh angle (degrees from the horizontal, paper's omega_1, omega_2)
    and compute the dependent dimension.

    shaft: tan(omega_1) = Ls / ((Db - D0) / 2); shaft_derive "D0" (throat diameter; method of
           Yu, Li, Xu, Shen, Powder Technol. 407 (2022) 117646: belly, bosh, hearth and shaft height
           fixed, the shaft wall pivots about the belly), "Ls" (height) or "Db" (belly diameter).
    bosh:  tan(omega_2) = Lbosh / ((Db - D1) / 2); bosh_derive "Lbosh" (height) or "D1" (tuyere diameter).
    The shaft is applied first, so a derived Db is used by the bosh. Returns a new dict.
    """
    g = dict(d)
    if shaft_angle is not None:
        t = math.tan(math.radians(shaft_angle))
        if shaft_derive == "D0":
            g["D0"] = g["Db"] - 2 * g["Ls"] / t
        elif shaft_derive == "Ls":
            g["Ls"] = t * (g["Db"] - g["D0"]) / 2
        elif shaft_derive == "Db":
            g["Db"] = g["D0"] + 2 * g["Ls"] / t
        else:
            raise ValueError("shaft_derive must be 'D0', 'Ls' or 'Db'")
    if bosh_angle is not None:
        t = math.tan(math.radians(bosh_angle))
        if bosh_derive == "Lbosh":
            g["Lbosh"] = t * (g["Db"] - g["D1"]) / 2
        elif bosh_derive == "D1":
            g["D1"] = g["Db"] - 2 * g["Lbosh"] / t
        else:
            raise ValueError("bosh_derive must be 'Lbosh' or 'D1'")
    return g
