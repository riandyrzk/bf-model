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
