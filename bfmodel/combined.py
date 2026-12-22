"""Combined multi-panel view of a 1D result, laid out like Fig. 5 of Spirin, Yaroshenko & Lavrov,
"Development of heat-transfer circuits in the blast furnace", IOP Conf. Ser.: Mater. Sci. Eng.
150 (2016) 012022.

``derive`` computes the quantities of that figure from a 1D profile; nothing is fitted and no value is
taken from their paper. The assumptions are in README list 3d.
``FRAMES`` describes the layout once, for the matplotlib figure here and the Plotly figure of the app.
"""
from __future__ import annotations

import numpy as np

KCAL_HR_TO_KW = 4.1868 / 3600.0
M = dict(Fe2O3=159.69, Fe3O4=231.53, FeO=71.844, Fe=55.845)      # kg/kgmol
M_C = 12.011
GASIFICATION_START = 0.10    # coke gasification / oxygen removal at the thermal-zone boundary
QCHEM_RANGE = (-100.0, 50.0)   # axis of Q_chem [100 kW/m]; the melting peak lies outside
MIN_HEATING = 10.0           # [K/m] below this dt/dz the apparent m is not defined (division by ~0)


def iron_phases(fs) -> dict[str, np.ndarray]:
    """Mass % of Fe2O3, Fe3O4, FeO and Fe for a fractional reduction fs, reduced one stage at a time.

    Oxygen removed: 1/9 at Fe3O4, 1/3 at FeO, 1 at Fe. Gangue is not counted (sum = 100 %).
    """
    fs = np.clip(np.asarray(fs, float), 0.0, 1.0)
    a = np.clip(9.0 * fs, 0.0, 1.0)                       # Fe2O3 -> Fe3O4
    b = np.clip((fs - 1.0 / 9.0) * 4.5, 0.0, 1.0)         # Fe3O4 -> FeO
    c = np.clip((fs - 1.0 / 3.0) * 1.5, 0.0, 1.0)         # FeO -> Fe
    kg = dict(Fe2O3=(1 - a) * M["Fe2O3"], Fe3O4=(a - b) * M["Fe3O4"] * 2.0 / 3.0,
              FeO=2.0 * (b - c) * M["FeO"], Fe=2.0 * c * M["Fe"])     # per kgmol of Fe2O3 charged
    total = sum(kg.values())
    return {k: 100.0 * v / total for k, v in kg.items()}


def apparent_m(prof) -> np.ndarray:
    """m with the apparent heat capacity of the burden, i.e. with the heat of reaction included.

    From Eq. (67): W_app = W_m - A q_chem / (dt/dz). NaN where the burden is hardly heated.
    """
    g = {k: np.asarray(prof[k], float) for k in ("z", "t", "A", "Wm", "Wg", "qchem")}
    slope = np.gradient(g["t"], g["z"])
    ok = slope >= MIN_HEATING
    return np.where(ok, (g["Wm"] - g["A"] * g["qchem"] / np.where(ok, slope, 1.0)) / g["Wg"], np.nan)


def derive(prof) -> dict[str, np.ndarray]:
    """Columns of the combined figure. ``prof`` is a Profile or a DataFrame of one."""
    g = {k: np.asarray(prof[k], float) for k in ("z", "T", "t", "fs", "x", "y", "w", "v", "A", "Wm", "Wg",
                                                 "qchem", "R1", "R2", "R3", "R5", "R6")}
    z = g["z"]
    carbon = g["A"] * (g["R2"] + g["R3"] + g["R6"]) * M_C / 3600.0         # kg C/s per m of height
    qg = np.concatenate([[0.0], np.cumsum(0.5 * (carbon[1:] + carbon[:-1]) * np.diff(z))])
    out = dict(z=z, tg=g["T"] - 273.15, tm=g["t"] - 273.15, phi=g["fs"],
               Qchem=g["A"] * g["qchem"] * KCAL_HR_TO_KW / 100.0, m=g["Wm"] / g["Wg"], m_app=apparent_m(prof),
               CO=100 * g["x"], CO2=100 * g["y"], H2=100 * g["w"], H2O=100 * g["v"], qg=qg)
    out.update(iron_phases(g["fs"]))
    return out


def thermal_boundary(prof) -> float | None:
    """Depth [m] where coke gasification starts: the boundary between the thermal zones.

    Spirin et al. put it between the level where coke carbon gasification begins and the level below
    which the oxides are reduced directly. Both coincide in the 1D model (CO2 used up).
    """
    r = {k: np.asarray(prof[k], float) for k in ("z", "R1", "R2", "R3", "R5", "R6")}
    idx = np.nonzero(r["R2"] + r["R3"] + r["R6"] >=
                     GASIFICATION_START * np.maximum(r["R1"] + r["R3"] + r["R5"], 1e-12))[0]
    # the first row can have almost no reduction, so skip levels where nothing reacts yet
    idx = idx[(r["R1"] + r["R3"] + r["R5"])[idx] > 1e-3]
    return float(r["z"][idx[0]]) if len(idx) else None


BLUE, ORANGE, AQUA, YELLOW, VIOLET = "#257de0", "#f47230", "#00b894", "#f2a600", "#6a4ce2"

# One dict per frame: relative width, and its axes. Axis: side, title, range, series.
# Series: column, label, colour, dash (Plotly name), depth of the direct label as a fraction of H,
# and optionally its shift from the curve in points (default 7; a shift above 20 gets a leader line).
FRAMES = [
    dict(title="Temperature, reduction, heat of reaction", width=1.5, axes=[
        dict(side="bottom", title="Temperature [°C]", range=(0, 2000),
             series=[("tg", "t_g", ORANGE, "dash", 0.90), ("tm", "t_m", BLUE, "solid", 0.30)]),
        dict(side="top", title="Degree of reduction φ [-]", range=(0, 1),
             series=[("phi", "φ", AQUA, "dash", 0.42, -18)]),
        dict(side="bottom", title="Q_chem [10² kW/m]", range=QCHEM_RANGE,
             series=[("Qchem", "Q_chem", VIOLET, "dashdot", 0.13)])]),
    dict(title="Heat-capacity ratio", width=0.7, axes=[
        dict(side="bottom", title="m = W_m / W_g [-]", range=(0, 2),
             series=[("m", "m", BLUE, "solid", 0.70, -20), ("m_app", "m_app", ORANGE, "dash", 0.42)])]),
    dict(title="Gas composition", width=1.1, axes=[
        dict(side="bottom", title="CO, CO₂, H₂, H₂O [vol %]", range=(0, 45),
             series=[("CO", "CO", BLUE, "solid", 0.45), ("CO2", "CO₂", ORANGE, "dashdot", 0.30),
                     ("H2", "H₂", AQUA, "solid", 0.62), ("H2O", "H₂O", YELLOW, "dash", 0.12, 42)])]),
    dict(title="Iron phases, coke carbon", width=1.1, axes=[
        dict(side="bottom", title="Fe₂O₃, Fe₃O₄, FeO, Fe [mass %]", range=(0, 100),
             series=[("Fe2O3", "Fe₂O₃", BLUE, "dash", 0.15), ("Fe3O4", "Fe₃O₄", ORANGE, "dashdot", 0.32),
                     ("FeO", "FeO", AQUA, "solid", 0.50), ("Fe", "Fe_met", YELLOW, "dash", 0.76)]),
        dict(side="top", title="Coke carbon gasified q_g [kg/s]", range=None,
             series=[("qg", "q_g", VIOLET, "dot", 0.94)])]),
]


def axis_range(axis: dict, d: dict) -> tuple[float, float]:
    """Fixed range, widened when a result leaves it. The peaks of Q_chem and m_app are cut off instead."""
    top = max(float(np.nanmax(d[s[0]])) for s in axis["series"] if s[0] != "m_app")
    if axis["range"] is None:
        return 0.0, float(np.ceil(1.25 * top + 1e-9))
    lo, hi = axis["range"]
    if axis["series"][0][0] == "Qchem":
        return lo, hi
    return lo, max(hi, 1.05 * top)


def clipped_note(d: dict) -> str | None:
    """Text for the part of Q_chem that lies outside its axis (R3 peak in the melting zone)."""
    q = d["Qchem"]
    i = int(np.argmin(q))
    if q[i] >= QCHEM_RANGE[0]:
        return None
    return f"Off scale: Q_chem peak {q[i]:.0f} at {d['z'][i]:.1f} m, and m_app where the burden stops heating up"


def plot(prof, path=None, name: str | None = None, dpi: int = 160):
    """Matplotlib figure; saved to ``path`` if given."""
    import matplotlib.pyplot as plt

    d, zb, H = derive(prof), thermal_boundary(prof), float(prof["z"][-1])
    ink, muted, styles = "#191919", "#666666", {"solid": "-", "dash": (0, (5, 2)), "dashdot": (0, (6, 2, 1, 2)),
                                                "dot": (0, (1, 1.5))}
    sub = {"t_g": "$t_g$", "t_m": "$t_m$", "Q_chem": "$Q_{chem}$", "Fe_met": "$Fe_{met}$", "q_g": "$q_g$", "m_app": "$m_{app}$",
           "W_m": "$W_m$", "W_g": "$W_g$"}

    def tex(s):
        for k, v in sub.items():
            s = s.replace(k, v)
        return s

    fig, axes = plt.subplots(1, len(FRAMES), figsize=(15, 8.2), sharey=True,
                             gridspec_kw=dict(width_ratios=[f["width"] for f in FRAMES], wspace=0.09))
    for ax0, fr in zip(axes, FRAMES):
        n_bottom = 0
        for i, a in enumerate(fr["axes"]):
            ax = ax0 if i == 0 else ax0.twiny()
            col = ink if len(a["series"]) > 1 or len(fr["axes"]) == 1 else a["series"][0][2]
            ax.xaxis.set_ticks_position(a["side"])
            ax.xaxis.set_label_position(a["side"])
            if a["side"] == "bottom":
                ax.spines["bottom"].set_position(("outward", 46 * n_bottom))
                n_bottom += 1
            ax.spines[a["side"]].set_color(col)
            ax.tick_params(axis="x", colors=col, labelsize=9)
            ax.set_xlabel(tex(a["title"]), color=ink, fontsize=10)
            ax.set_xlim(*axis_range(a, d))
            for key, lab, c, dash, frac, *shift in a["series"]:
                ax.plot(d[key], d["z"], color=c, lw=2, ls=styles[dash])
                zl, dx = frac * H, (shift or [7])[0]
                ax.annotate(tex(lab), (np.interp(zl, d["z"], d[key]), zl), xytext=(dx, 0),
                            textcoords="offset points", va="center", fontsize=11, color=ink,
                            bbox=dict(fc="white", ec="none", pad=0.8, alpha=0.85), zorder=5,
                            arrowprops=dict(arrowstyle="-", color=muted, lw=0.8) if dx > 20 else None)
        ax0.grid(alpha=0.25, lw=0.6)
        ax0.text(0.5, 1.105, fr["title"], transform=ax0.transAxes, ha="center", fontsize=11, color=ink)
        if zb is not None:
            ax0.axhline(zb, color=muted, lw=1.1, ls=(0, (7, 4)))
    axes[1].axvline(1.0, color=muted, lw=0.8)
    axes[0].set_ylim(H, 0)
    axes[0].set_ylabel("Distance from the charge level [m]", fontsize=11)
    if zb is not None:
        axes[-1].annotate(f"Boundary\nbetween\nthermal\nzones\n({zb:.1f} m)", (1.02, zb), va="center", fontsize=9,
                          xycoords=axes[-1].get_yaxis_transform(), color=ink, annotation_clip=False)
    note = clipped_note(d)
    fig.suptitle(f"{name or prof.meta.get('name', '')}: heat transfer and reduction along the height (1D model)",
                 fontsize=13, y=1.02, color=ink)
    fig.text(0.125, -0.06, "Layout after Spirin, Yaroshenko & Lavrov (2016), Fig. 5. All curves are calculated by this "
             "model." + (f"  {tex(note)}." if note else ""), fontsize=9, color=muted)
    if path:
        fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor="white")
        plt.close(fig)
    return fig
