"""Plotly figures of the three-panel page: furnace section with a 2D field, and height profiles."""
from __future__ import annotations

import numpy as np
import plotly.graph_objects as go

from bfmodel.combined import iron_phases
from bfmodel.geometry import ShaftGeometry
from bfmodel.zones2d import T_SOFT, ZONE_COLORS, ZONE_NAMES, boundary_depth, classify, reduction_split

INK, MUTED, GRID = "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
FONT = dict(family='system-ui, "Segoe UI", Roboto, sans-serif', size=13, color=INK)
HEAT = [[0, "#fff6e3"], [0.2, "#fddc9c"], [0.4, "#fbb45c"], [0.6, "#ee7a35"], [0.8, "#c43e1c"], [1, "#6e1410"]]
BLUES = [[0, "#eef6ff"], [0.25, "#b6d5f8"], [0.5, "#6aabf1"], [0.75, "#2370cd"], [1, "#0e3d7e"]]
WALL, HEARTH, TOP = 0.6, 2.6, 2.2     # m: drawn wall thickness, hearth and top (schematic, outside the model)
K0 = 273.15


def eta_co(f):
    """Gas utilisation CO2 / (CO + CO2) [%]."""
    x, y = np.asarray(f["x"]), np.asarray(f["y"])
    return 100.0 * y / np.maximum(x + y, 1e-9)


ZONE_SHORT = ["Indirect reduction", "Direct reduction", "Softening", "Softening + melting", "Molten", "Dripping"]
assert len(ZONE_SHORT) == len(ZONE_NAMES)


# view -> title, field, colours, (min, max, step of the lines), unit
VIEWS = {
    "Solid temp.": ("Solid temperature", lambda f: f["t"] - K0, HEAT, (100, 1900, 200), "°C"),
    "Gas temp.": ("Gas temperature", lambda f: f["T"] - K0, HEAT, (100, 1900, 200), "°C"),
    "Gas ηCO": ("Gas utilisation ηCO", eta_co, BLUES, (0, 50, 10), "%"),
    "Reduction": ("Reduction of the ore", lambda f: 100 * f["fs"], BLUES, (0, 100, 20), "%"),
}


def _section_grid(f, values, nx=121, nz=180):
    """Values on a regular grid over the full width; rows keep r/R, points beyond the wall take the wall value."""
    H, rmax = float(f.meta["H"]), float(np.max(f.R))
    zs, xs = np.linspace(0.0, H, nz), np.linspace(-rmax - WALL, rmax + WALL, nx)
    col = np.array([np.interp(zs, f.z, values[:, j]) for j in range(values.shape[1])]).T
    out = np.empty((nz, nx))
    for i, z in enumerate(zs):
        out[i] = np.interp(np.abs(xs) / np.interp(z, f.z, f.R), f.xi, col[i])
    return xs, zs, out


def furnace(f, case: dict, view: str, notes: dict, height: int = 640) -> go.Figure:
    """Furnace section coloured by one 2D field. notes: texts 'charge', 'gas', 'blast'."""
    g = ShaftGeometry.from_dict(case["geometry"])
    H, rmax = g.H, float(np.max(g.Dp)) / 2
    zp, rp = np.asarray(g.zp), np.asarray(g.Dp) / 2
    fig = go.Figure()
    zones_view = view == "Zones"
    if zones_view:
        t_melt = float(f.meta["t_melt"])
        t_sl = float(f.meta["settings"]["t_solution_loss"])
        xs, zs, tt = _section_grid(f, f["t"], 281, 480)
        val = classify(tt, t_sl, T_SOFT, t_melt)
        n = len(ZONE_COLORS)
        scale = [[(k + d) / n, c] for k, c in enumerate(ZONE_COLORS) for d in (0, 1)]
        fig.add_trace(go.Heatmap(x=xs, y=zs, z=val, zmin=-0.5, zmax=n - 0.5, colorscale=scale, showscale=False,
                                 hoverinfo="skip"))
        for k, name in enumerate(ZONE_SHORT):
            fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=name,
                                     marker=dict(symbol="square", size=11, color=ZONE_COLORS[k])))
    else:
        title, fn, colors, (lo, hi, step), unit = VIEWS[view]
        xs, zs, val = _section_grid(f, np.asarray(fn(f)))
        fig.add_trace(go.Contour(
            x=xs, y=zs, z=val, zmin=lo, zmax=hi, colorscale=colors, hoverinfo="skip", line=dict(color="white", width=1.4),
            contours=dict(coloring="heatmap", showlabels=True, start=lo + step, end=hi, size=step,
                          labelfont=dict(size=11, color=INK)),
            colorbar=dict(orientation="h", y=-0.01, yanchor="top", len=0.72, thickness=10, outlinewidth=0,
                          title=dict(text=f"{title} [{unit}]", side="bottom", font=dict(size=12)), tickfont=dict(size=11))))

    # white mask outside the inner profile, then the wall
    big = rmax + 4.0
    for s in (-1, 1):
        fig.add_trace(go.Scatter(x=s * np.r_[rp, big, big], y=np.r_[zp, H, 0.0], fill="toself", fillcolor="white",
                                 mode="lines", line=dict(width=0), hoverinfo="skip", showlegend=False))
        zw, rw = np.r_[-0.9, zp, H + HEARTH], np.r_[rp[0], rp, rp[-1]]
        fig.add_trace(go.Scatter(x=s * np.r_[rw, rw[::-1] + WALL], y=np.r_[zw, zw[::-1]], fill="toself",
                                 fillcolor="#a8745a", mode="lines", line=dict(width=0), hoverinfo="skip", showlegend=False))
    # schematic parts outside the model: top, hearth, tuyeres
    r0, r1 = rp[0], rp[-1]
    poly = lambda x, y, c, line=None: fig.add_trace(go.Scatter(     # noqa: E731
        x=x, y=y, fill="toself", fillcolor=c, mode="lines", line=line or dict(width=0), hoverinfo="skip", showlegend=False))
    poly([-r0 - WALL, r0 + WALL, 1.1, -1.1, -r0 - WALL], [-0.9, -0.9, -TOP, -TOP, -0.9], "#e9edf1", dict(color="#8c97a5", width=1.2))
    zs_ = H + 0.45 * HEARTH
    poly([-r1, r1, r1, -r1], [H, H, zs_, zs_], "#8a5a44")
    poly([-r1, r1, r1, -r1], [zs_, zs_, zs_ + 0.45, zs_ + 0.45], "#e8a24c")
    poly([-r1, r1, r1, -r1], [zs_ + 0.45, zs_ + 0.45, H + HEARTH, H + HEARTH], "#f26a1b")
    poly([-r1 - WALL, r1 + WALL, r1 + WALL, -r1 - WALL], [H + HEARTH] * 2 + [H + HEARTH + 0.5] * 2, "#a8745a")
    for s in (-1, 1):
        poly([s * (r1 - 0.35), s * (r1 + 1.5), s * (r1 + 1.5), s * (r1 - 0.35)], [H - 0.12, H - 0.22, H + 0.22, H + 0.12],
             "#4a5562")
    # hover: every cell, all main values
    xr = np.r_[-f.xi[::-1], f.xi]
    cd = [np.asarray(v) for v in (f["T"] - K0, f["t"] - K0, eta_co(f), 100 * f["fs"], 100 * f["x"], 100 * f["y"])]
    cd = np.stack([np.c_[c[:, ::-1], c] for c in cd], axis=-1)[::2]
    X = (xr[None, :] * f.R[:, None])[::2]
    Z = np.repeat(f.z[:, None], len(xr), axis=1)[::2]
    fig.add_trace(go.Scatter(
        x=X.ravel(), y=Z.ravel(), mode="markers", marker=dict(size=9, color="rgba(0,0,0,0)"), showlegend=False,
        customdata=cd.reshape(-1, cd.shape[-1]),
        hovertemplate="<b>%{y:.1f} m deep, %{x:.1f} m from the axis</b><br>Gas %{customdata[0]:.0f} °C, solid "
                      "%{customdata[1]:.0f} °C<br>ηCO %{customdata[2]:.0f} %, reduction %{customdata[3]:.0f} %<br>"
                      "CO %{customdata[4]:.1f} %, CO2 %{customdata[5]:.1f} %<extra></extra>"))
    # section names and depth scale
    xl = rmax + WALL + 0.9
    names = [(0.5 * (s["z_top"] + s["z_bot"]), s["name"].capitalize(), s["z_bot"] - s["z_top"]) for s in g.sections()]
    names += [(0.0, "Stock line", 9), (H, "Tuyeres", 9), (H + 0.62 * HEARTH, "Hearth", 9)]
    for z, name, size in names:
        if size < 0.8:
            continue
        rz = np.interp(z, zp, rp) + WALL + (0.95 if name == "Tuyeres" else 0.05)
        fig.add_shape(type="line", x0=rz, x1=xl + 0.6, y0=z, y1=z, line=dict(color="#b5bcc4", width=1))
        fig.add_annotation(x=xl + 0.7, y=z, text=name, showarrow=False, xanchor="left", font=dict(size=12, color=MUTED))
    x_ax = -rmax - WALL - 1.0
    for z in np.arange(0, H + 0.01, 5):
        fig.add_shape(type="line", x0=x_ax, x1=x_ax + 0.35, y0=z, y1=z, line=dict(color="#b5bcc4", width=1))
        fig.add_annotation(x=x_ax - 0.1, y=z, text=f"{z:.0f}" + (" m" if z == 0 else ""), showarrow=False,
                           xanchor="right", font=dict(size=11, color=MUTED))
    for x, y, key, anchor in ((-0.6, -TOP - 1.35, "charge", "right"), (0.6, -TOP - 1.35, "gas", "left"),
                              (0, H + HEARTH + 1.25, "blast", "center")):
        fig.add_annotation(x=x, y=y, text=notes[key], showarrow=False, xanchor=anchor, align=anchor,
                           yanchor="middle", font=dict(size=12, color=INK))
    fig.update_xaxes(visible=False, range=[-rmax - 4.6, rmax + 5.4], fixedrange=True, constrain="domain")
    fig.update_yaxes(visible=False, range=[H + HEARTH + 1.9, -TOP - 2.6], fixedrange=True, scaleanchor="x")
    fig.update_layout(height=height, margin=dict(t=2, b=62, l=4, r=4), plot_bgcolor="white", paper_bgcolor="white",
                      font=FONT, hoverlabel=dict(bgcolor="white", font=dict(size=12, color=INK)),
                      legend=dict(orientation="h", y=-0.01, yanchor="top", x=0.5, xanchor="center", font=dict(size=11), entrywidth=130))
    return fig


# ------------------------------------------------------------------ height profiles (cross-section means)
def _p(key, scale=1.0, shift=0.0):
    return lambda d: np.asarray(d[key], float) * scale + shift


def _water(d):
    """H2O of the gas [vol %], with the steam of a wet charge."""
    try:
        return 100 * (np.asarray(d["v"], float) + np.asarray(d["s"], float))
    except KeyError:
        return 100 * np.asarray(d["v"], float)


def _phase(name):
    return lambda d: iron_phases(d["fs"])[name]


# chart -> title, x axis, series (name, colour, dash, function of a profile, paper column, scale, shift)
PROFILES = {
    "temperature": ("Gas and solid temperature", "°C", [
        ("Gas", ORANGE, "solid", _p("T", 1, -K0), "T", 1, -K0), ("Solid", BLUE, "solid", _p("t", 1, -K0), "t", 1, -K0)]),
    "gas": ("Gas composition", "vol %", [
        ("CO", BLUE, "solid", _p("x", 100), "x", 100, 0), ("CO2", ORANGE, "solid", _p("y", 100), "y", 100, 0),
        ("H2", AQUA, "solid", _p("w", 100), "w", 100, 0), ("H2O", YELLOW, "solid", _water, None, 1, 0)]),
    "eta": ("Gas utilisation ηCO", "%", [("ηCO", BLUE, "solid", eta_co, None, 1, 0)]),
    "reduction": ("Reduction of ore, decomposition of limestone", "%", [
        ("Ore reduced", BLUE, "solid", _p("fs", 100), "fs", 100, 0),
        ("Limestone decomposed", ORANGE, "solid", _p("fl", 100), "fl", 100, 0)]),
    "phases": ("Iron phases (from the degree of reduction)", "mass %, without gangue", [
        ("Fe2O3", BLUE, "solid", _phase("Fe2O3"), None, 1, 0), ("Fe3O4", ORANGE, "solid", _phase("Fe3O4"), None, 1, 0),
        ("FeO", AQUA, "solid", _phase("FeO"), None, 1, 0), ("Fe", YELLOW, "solid", _phase("Fe"), None, 1, 0)]),
    "pressure": ("Gas pressure", "kg/cm² abs", [("Pressure", BLUE, "solid", _p("p", 1e-4), "p", 1e-4, 0)]),
}
FOR_VIEW = {"CO": "gas", "Layers": "temperature", "Solid temp.": "temperature", "Gas temp.": "temperature", "Gas ηCO": "gas",
            "Reduction": "reduction", "Zones": "temperature", "Burden flow": "temperature"}


def profile(kind: str, mean, marks: dict, one_d=None, paper: dict | None = None, height: int = 400) -> go.Figure:
    """Height profile of the cross-section means. one_d: 1D profile (dashed); paper: points of the paper's figure."""
    title, unit, series = PROFILES[kind]
    fig = go.Figure()
    for name, col, dash, fn, key, sc, sh in series:
        fig.add_trace(go.Scatter(x=fn(mean), y=mean.z, name=name, mode="lines", line=dict(color=col, width=2.2, dash=dash),
                                 hovertemplate="%{x:.1f}"))
        if one_d is not None:
            fig.add_trace(go.Scatter(x=fn(one_d), y=one_d.z, name=f"{name}, 1D model", mode="lines", opacity=0.8,
                                     line=dict(color=col, width=1.4, dash="dash"), hovertemplate="%{x:.1f}"))
        if paper and key in paper:
            zp, vp = paper[key]
            fig.add_trace(go.Scatter(x=np.asarray(vp) * sc + sh, y=zp, name=f"{name}, paper", mode="markers",
                                     marker=dict(symbol="circle-open", size=8, color=col, line=dict(width=1.6)),
                                     hovertemplate="%{x:.1f}"))
    _depth_layout(fig, title, unit, marks, height)
    return fig


ORE_STYLE = {"sinter": ("Sinter", ORANGE), "lump_ore": ("Lump ore", AQUA), "pellet": ("Pellet", BLUE)}


def ore_reduction(mean, ores, marks: dict, height: int = 400) -> go.Figure:
    """Degree of reduction of every ore along the height, and their mean by iron."""
    fig = go.Figure()
    for k in ores:
        name, col = ORE_STYLE[k]
        fig.add_trace(go.Scatter(x=100 * mean[f"fs_{k}"], y=mean.z, name=name, mode="lines", line=dict(color=col, width=2.2), hovertemplate="%{x:.1f}"))
    fig.add_trace(go.Scatter(x=100 * mean["fs"], y=mean.z, name="All ores", mode="lines", line=dict(color=INK, width=1.6, dash="dot"), hovertemplate="%{x:.1f}"))
    _depth_layout(fig, "Reduction of each ore", "%", marks, height)
    return fig


def reduction_rates(f, marks: dict, height: int = 340) -> go.Figure:
    """Oxygen removed per m of height by gas (indirect) and by carbon (direct)."""
    ind, dr = reduction_split(f)
    dz, V = float(f.meta["dz"]), f["V"]
    fig = go.Figure()
    for name, rate, col in (("Indirect, by CO and H2", ind, BLUE), ("Direct, by carbon", dr, ORANGE)):
        fig.add_trace(go.Scatter(x=np.sum(V * rate, axis=1) / dz * 16.0 / 1e3, y=f.z, name=name, mode="lines",
                                 line=dict(color=col, width=2.2), hovertemplate="%{x:.2f}"))
    _depth_layout(fig, "Where the ore loses its oxygen", "t O per hour and m of height", marks, height)
    return fig


def _depth_layout(fig, title, unit, marks, height):
    n = sum(1 for t in fig.data)
    for label, z in marks.items():
        fig.add_hline(y=z, line=dict(color="#9aa3ad", width=1, dash="dot"), annotation_text=label,
                      annotation_position="top right", annotation_font=dict(size=11, color=MUTED), annotation_bgcolor="rgba(255,255,255,0.8)")
    rows = 1 + (n > 4)
    fig.update_xaxes(title=dict(text=unit, font=dict(size=12)), gridcolor=GRID, zeroline=False, rangemode="tozero", fixedrange=True, title_standoff=6)
    fig.update_yaxes(title=dict(text="Depth below stock line [m]", font=dict(size=12)), autorange="reversed", gridcolor=GRID, zeroline=False,
                     fixedrange=True, title_standoff=6)
    fig.update_layout(title=dict(text=title, font=dict(size=14), x=0, xanchor="left", y=0.985, yanchor="top"), height=height,
                      margin=dict(t=54 + 18 * rows, b=40, l=50, r=10), font=FONT, plot_bgcolor="white", paper_bgcolor="white",
                      hovermode="y unified", hoverlabel=dict(bgcolor="white"), showlegend=n > 1,
                      legend=dict(orientation="h", x=0, y=1.01, yanchor="bottom", font=dict(size=12)))


def heat_sankey(hb: dict, height: int = 400) -> go.Figure:
    """Heat flow through the furnace as a Sankey diagram [GJ/h]; every percentage is a share of the total heat input.

    A stream below 25 °C carries negative sensible heat, which a Sankey cannot draw: it is shown on the other side."""
    split = lambda d: ([(k, v) for k, v in d.items() if v > 1e-9],     # noqa: E731
                       [(f"{k} (below 25 °C)", -v) for k, v in d.items() if v < -1e-9])
    (left, cold_in), (right, cold_out) = split(hb["inputs"]), split(hb["outputs"])
    left, right = left + cold_out, right + cold_in
    text = lambda k, v: f"{k}  <b>{v:,.0f}</b> GJ/h, {100 * v / hb['total_in']:.1f} %"     # noqa: E731
    n, streams = len(left), left + right
    fig = go.Figure(go.Sankey(
        arrangement="fixed",
        node=dict(label=[text(*s) for s in streams] + [""], pad=26, thickness=16, line=dict(width=0),
                  color=[ORANGE] * n + [BLUE] * len(right) + [MUTED], hoverinfo="skip"),
        link=dict(source=[*range(n), *[len(streams)] * len(right)], target=[*[len(streams)] * n, *range(n, len(streams))],
                  value=[v for _, v in streams], color=["rgba(244,114,48,0.28)"] * n + ["rgba(37,125,224,0.24)"] * len(right),
                  customdata=[text(*s) for s in streams], hovertemplate="%{customdata}<extra></extra>")))
    for x, side, col in ((0, "Heat in", ORANGE), (1, "Heat out", BLUE)):
        fig.add_annotation(x=x, y=1.02, xref="paper", yref="paper", xanchor="right" if x else "left", yanchor="bottom", showarrow=False,
                           text=f"<b>{side}</b>", font=dict(color=col, size=14))
    fig.update_layout(height=height, margin=dict(t=36, b=16, l=5, r=5), font={**FONT, "size": 12}, paper_bgcolor="white")
    return fig


def marks(f) -> dict:
    """Depths drawn as thin lines in the profiles: mean start of softening and melting."""
    out = {}
    for name, temp in (("softening", T_SOFT), ("melting", float(f.meta["t_melt"]))):
        z = boundary_depth(f, temp)
        if np.isfinite(z).any():
            out[name] = float(np.average(z[np.isfinite(z)], weights=f.area_frac[np.isfinite(z)]))
    return out
