"""Matplotlib plots of a 2D result: maps over the furnace section and radial profiles."""
from __future__ import annotations

import numpy as np

MAPS = [
    ("T", "Gas temperature T [K]", "inferno", 1.0),
    ("t", "Solid temperature t [K]", "inferno", 1.0),
    ("fs", "Reduction degree f_s [-]", "viridis", 1.0),
    ("x", "CO x [-]", "cividis", 1.0),
    ("y", "CO2 y [-]", "cividis", 1.0),
    ("G", "Gas mass flux |G| [kg/m2 hr]", "magma", 1.0),
    ("p", "Pressure [kg/cm2 abs]", "plasma", 1e-4),
    ("melted", "Melted share of ore [-]", "Greys", 1.0),
]


def cell_edges(field):
    """(X, Z) arrays of cell corners in metres for pcolormesh, right half of the section."""
    nz, nr = field["T"].shape
    dz = field.meta["dz"]
    zf = np.linspace(0.0, dz * nz, nz + 1)
    xi_f = np.linspace(0.0, 1.0, nr + 1)
    R = field.R
    Rf = np.interp(zf, field.z, R, left=R[0] - (R[1] - R[0]) / 2, right=R[-1] + (R[-1] - R[-2]) / 2)
    X = xi_f[None, :] * Rf[:, None]
    Z = np.repeat(zf[:, None], nr + 1, axis=1)
    return X, Z


def plot_maps(field, path=None, names=None, ncols=4):
    import matplotlib.pyplot as plt
    names = names or [m[0] for m in MAPS]
    spec = {m[0]: m for m in MAPS}
    X, Z = cell_edges(field)
    n = len(names)
    nrows = (n + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(3.6 * ncols, 6.2 * nrows), squeeze=False)
    for ax, k in zip(axes.flat, names):
        _, title, cmap, s = spec.get(k, (k, k, "viridis", 1.0))
        v = field[k] * s
        lo, hi = float(np.min(v)), float(np.max(v))
        for sign in (1, -1):        # mirror to show the whole section
            pm = ax.pcolormesh(sign * X, Z, v, cmap=cmap, vmin=lo, vmax=hi, shading="flat")
        ax.plot(X[:, -1], Z[:, -1], "k-", lw=1)
        ax.plot(-X[:, -1], Z[:, -1], "k-", lw=1)
        ax.set_title(title, fontsize=9)
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.set_xlabel("r [m]")
        fig.colorbar(pm, ax=ax, shrink=0.7)
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    axes[0, 0].set_ylabel("depth below stock line z [m]")
    m = field.meta
    fig.suptitle(f"{m['name']} 2D  |  top gas T0 = {m['top_gas']['T']:.0f} K, CO {m['top_gas']['x']:.3f}, "
                 f"CO2 {m['top_gas']['y']:.3f}  |  {m['nz']} x {m['nr']} cells, "
                 f"{'converged' if m['converged'] else 'NOT converged'} in {m['iterations']} iterations")
    fig.tight_layout()
    if path:
        fig.savefig(path, dpi=110)
    return fig


def plot_profiles(field, furnace, prof1d=None, path=None):
    """Cross-section means (2D) against the 1D model and the paper's points, plus radial curves."""
    import matplotlib.pyplot as plt
    from .validation import load_paper_points
    paper = load_paper_points(furnace)
    mean = field.mean_profile()
    panels = [("Temperature [K]", ["T", "t"]), ("Conversion [-]", ["fs", "fl"]), ("CO, CO2 [-]", ["x", "y"]),
              ("Pressure [kg/cm2]", ["p"])]
    fig, axes = plt.subplots(1, len(panels) + 2, figsize=(4.0 * (len(panels) + 2), 6.5))
    for ax, (title, keys) in zip(axes, panels):
        for k in keys:
            s = 1e-4 if k == "p" else 1.0
            ln, = ax.plot(mean[k] * s, mean.z, label=f"{k} 2D mean")
            if prof1d is not None:
                ax.plot(prof1d[k] * s, prof1d.z, "--", color=ln.get_color(), lw=1, label=f"{k} 1D")
            if k in paper:
                zp, vp = paper[k]
                ax.plot(vp * s, zp, "o", mfc="none", color=ln.get_color(), label=f"{k} paper")
        ax.set_title(title)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
        ax.invert_yaxis()
    axes[0].set_ylabel("z below stock line [m]")
    # radial curves at a few depths
    H = field.z[-1]
    for ax, k, title in ((axes[-2], "T", "Gas T across the radius [K]"), (axes[-1], "fs", "f_s across the radius [-]")):
        for zz in (0.2 * H, 0.4 * H, 0.6 * H, 0.8 * H, 0.95 * H):
            i = int(np.argmin(abs(field.z - zz)))
            ax.plot(field.xi, field[k][i], "o-", ms=3, label=f"z = {field.z[i]:.1f} m")
        ax.set_xlabel("r / R")
        ax.set_title(title)
        ax.grid(alpha=0.3)
        ax.legend(fontsize=7)
    fig.tight_layout()
    if path:
        fig.savefig(path, dpi=110)
    return fig


def plot_zones(field, path=None, t_soft=None, t_melt=None, title=None):
    """Zones (indirect / direct reduction, cohesive, dripping) and the two reduction rates."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import BoundaryNorm, ListedColormap
    from matplotlib.patches import Patch
    from .zones2d import T_SOFT, ZONE_COLORS, ZONE_NAMES, boundary_depth, zones
    zz = zones(field, t_soft=t_soft or T_SOFT, t_melt=t_melt or field.meta.get("t_melt", 1673.0))
    X, Z = cell_edges(field)
    colors = ZONE_COLORS
    cmap, norm = ListedColormap(colors), BoundaryNorm(np.arange(len(colors) + 1) - 0.5, len(colors))
    vmax = float(np.percentile(np.r_[zz["indirect"].ravel(), zz["direct"].ravel()], 99)) or 1.0
    fig, axes = plt.subplots(1, 3, figsize=(12, 6.6))
    panels = [(zz["code"], "Zones", dict(cmap=cmap, norm=norm)),
              (zz["indirect"], "Indirect reduction (gas)\n[kgmol O/m3 hr]", dict(cmap="YlOrRd", vmin=0, vmax=vmax)),
              (zz["direct"], "Direct reduction (carbon)\n[kgmol O/m3 hr]", dict(cmap="YlOrRd", vmin=0, vmax=vmax))]
    r_col = field.xi[None, :] * field.R[:, None]
    lines = [(zz["t_soft"], "--"), (zz["t_melt"], "-"), (zz["t_mix"], ":"), (zz["t_direct"], "-.")]
    for ax, (v, ttl, kw) in zip(axes, panels):
        for sign in (1, -1):
            pm = ax.pcolormesh(sign * X, Z, v, shading="flat", **kw)
        for temp, ls in lines:
            zb = boundary_depth(field, temp)
            rb = np.array([np.interp(z, field.z, r_col[:, j]) if np.isfinite(z) else np.nan for j, z in enumerate(zb)])
            ax.plot(np.r_[-rb[::-1], rb], np.r_[zb[::-1], zb], "k" + ls, lw=1.6)
        ax.plot(X[:, -1], Z[:, -1], "k-", lw=1)
        ax.plot(-X[:, -1], Z[:, -1], "k-", lw=1)
        ax.set_title(ttl, fontsize=9)
        ax.set_aspect("equal")
        ax.invert_yaxis()
        ax.set_xlabel("r [m]")
        if ax is not axes[0]:
            fig.colorbar(pm, ax=ax, shrink=0.7)
    axes[0].set_ylabel("depth below stock line z [m]")
    handles = [Patch(color=c, label=n) for c, n in zip(colors, ZONE_NAMES)]
    handles += [plt.Line2D([], [], color="k", ls=ls, label=lab) for (_, ls), lab in zip(lines, [
        f"cohesive zone top ({zz['t_soft']:.0f} K)", f"cohesive zone bottom ({zz['t_melt']:.0f} K)",
        f"mixed zone starts ({zz['t_mix']:.0f} K)", f"mixed zone ends ({zz['t_direct']:.0f} K)"])]
    fig.legend(handles=handles, loc="lower center", ncol=3, fontsize=8, frameon=False)
    fig.suptitle(title or f"{field.meta['name']} 2D zones  |  degree of direct reduction rd = {zz['rd']:.2f}",
                 fontsize=10)
    fig.tight_layout(rect=(0, 0.12, 1, 0.96))
    if path:
        fig.savefig(path, dpi=110)
    return fig
