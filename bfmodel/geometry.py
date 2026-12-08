"""Furnace geometry.

The 1D model only needs the cross-section A_z(z) and the wall perimeter pi*D_z(z)
(paper, Fig. 4 and the D_z relations under Eq. 77). The class keeps the profile
as an explicit radius function so a 2D axisymmetric (r, z) mesh can be generated
from the same object later (see ``radius`` / ``mesh_rz``).
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np


@dataclass
class ShaftGeometry:
    D0: float      # stock-line diameter [m]
    Db: float      # belly diameter [m]
    D1: float      # tuyere-level diameter [m]
    Ls: float      # shaft height [m]
    Lb: float      # belly height [m]
    Lbosh: float   # bosh height [m]

    @classmethod
    def from_dict(cls, d: dict) -> "ShaftGeometry":
        return cls(**{k: float(d[k]) for k in ("D0", "Db", "D1", "Ls", "Lb", "Lbosh")})

    @property
    def H(self) -> float:
        """Distance from stock line to tuyere level [m]."""
        return self.Ls + self.Lb + self.Lbosh

    @property
    def Lsb(self) -> float:
        return self.Ls + self.Lb

    # Shaft / bosh angles (paper: omega_1, omega_2), for reference against Fig. 5
    @property
    def omega1_deg(self) -> float:
        return math.degrees(math.atan2(self.Ls, (self.Db - self.D0) / 2))

    @property
    def omega2_deg(self) -> float:
        return math.degrees(math.atan2(self.Lbosh, (self.Db - self.D1) / 2))

    def diameter(self, z: float) -> float:
        """Inner diameter D_z at depth z below the stock line."""
        if z <= self.Ls:
            return self.D0 + (self.Db - self.D0) * z / self.Ls
        if z <= self.Lsb:
            return self.Db
        zz = min(z, self.H)
        return self.Db + (self.D1 - self.Db) * (zz - self.Lsb) / self.Lbosh

    def radius(self, z: float) -> float:
        return 0.5 * self.diameter(z)

    def area(self, z: float) -> float:
        return math.pi * self.diameter(z) ** 2 / 4.0

    def wall_area(self, n: int = 2000) -> float:
        """Inner wall area from stock line to tuyere level (A_w in Eq. 83)."""
        zs = np.linspace(0.0, self.H, n + 1)
        D = np.array([self.diameter(z) for z in zs])
        # lateral area of conical frusta
        dz = np.diff(zs)
        r1, r2 = D[:-1] / 2, D[1:] / 2
        return float(np.sum(math.pi * (r1 + r2) * np.sqrt(dz ** 2 + (r2 - r1) ** 2)))

    def volume(self, n: int = 2000) -> float:
        zs = np.linspace(0.0, self.H, n + 1)
        A = np.array([self.area(z) for z in zs])
        return float(np.trapezoid(A, zs))

    def mesh_rz(self, nz: int = 100, nr: int = 20):
        """(Future 2D use) return z (nz,), r (nz, nr) node coordinates."""
        zs = np.linspace(0.0, self.H, nz)
        r = np.array([np.linspace(0.0, self.radius(z), nr) for z in zs])
        return zs, r
