"""Plotly figures of the three-panel page: furnace section with a 2D field, and height profiles."""
from __future__ import annotations

import numpy as np
import plotly.graph_objects as go

from bfmodel.combined import iron_phases
from bfmodel.gasflow import deadman_top, raceway_edge, speed, streamlines, velocity
from bfmodel.geometry import ShaftGeometry
from bfmodel.zones2d import T_SOFT, ZONE_COLORS, ZONE_NAMES, boundary_depth, classify, reduction_limits, reduction_split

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


ZONE_SHORT = ["Indirect reduction", "Mixed reduction", "Direct reduction", "Softening", "Softening + melting", "Molten", "Dripping"]
assert len(ZONE_SHORT) == len(ZONE_NAMES)


# view -> title, field, colours, (min, max, step of the lines), unit
VIEWS = {
    "Solid temp.": ("Solid temperature", lambda f: f["t"] - K0, HEAT, (100, 1900, 200), "°C"),
    "Gas temp.": ("Gas temperature", lambda f: f["T"] - K0, HEAT, (100, 1900, 200), "°C"),
    "Gas ηCO": ("Gas utilisation ηCO", eta_co, BLUES, (0, 50, 10), "%"),
    "Reduction": ("Reduction of the ore", lambda f: 100 * f["fs"], BLUES, (0, 100, 20), "%"),
    "Gas flow": ("Gas speed between the particles", speed, BLUES, None, "m/s"),       # None: limits from the result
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


def _limits(v) -> tuple[float, float, float]:
    """(0, top, step) for a field that starts at 0; the few fastest cells at the raceway may go beyond the top."""
    top = float(np.percentile(v, 97))
    step = next((s for s in (0.5, 1.0, 2.0, 5.0, 10.0, 20.0) if top / s <= 7), 50.0)
    return 0.0, step * float(np.ceil(top / step)), step


def _gas_lines(fig, f, n: int = 7) -> None:
    """Calculated gas streamlines in both halves, orange below the cohesive zone and blue-green above, with arrows."""
    zl, q = streamlines(f, n)
    R = np.interp(zl, f.z, f.R)
    low = boundary_depth(f, float(f.meta["t_melt"]))
    low = np.where(np.isfinite(low), low, float(f.meta["H"]))
    path = {"#d9480f": ([], []), "#087f8c": ([], [])}
    tip = {c: ([], [], []) for c in path}
    for s in (-1, 1):
        for k in range(n):
            x, hot = s * q[:, k] * R, zl >= np.interp(q[:, k], f.xi, low)
            for c, on in (("#d9480f", hot), ("#087f8c", ~hot | np.r_[hot[1:] != hot[:-1], False] | np.r_[False, hot[1:] != hot[:-1]])):
                path[c][0].extend(np.where(on, x, np.nan)), path[c][1].extend(zl)
                path[c][0].append(None), path[c][1].append(None)
            for d in np.arange(2.0 + 0.9 * (k % 2), zl[-1] - 0.5, 4.2):
                i = int(np.searchsorted(zl, d))
                c = "#d9480f" if hot[i] else "#087f8c"
                tip[c][0].append(x[i]), tip[c][1].append(zl[i])
                a, b = max(i - 2, 0), min(i + 2, len(zl) - 1)
                tip[c][2].append(float(np.degrees(np.arctan2(x[a] - x[b], zl[b] - zl[a]))))
    for c, (x, y) in path.items():
        fig.add_trace(go.Scatter(x=x, y=y, mode="lines", line=dict(color=c, width=1.7), hoverinfo="skip", showlegend=False))
        fig.add_trace(go.Scatter(x=tip[c][0], y=tip[c][1], mode="markers", marker=dict(symbol="arrow", size=11, color=c, angle=tip[c][2]),
                                 hoverinfo="skip", showlegend=False))


def _zone_marks(fig, f, shade: bool) -> list[tuple[float, float, str]]:
    """Cohesive zone (outline, with ``shade`` also filled), raceway and calculated deadman; returns (depth, r, name) for the labels."""
    H, R = float(f.meta["H"]), lambda z: np.interp(z, f.z, f.R)
    up, low = boundary_depth(f, T_SOFT), boundary_depth(f, float(f.meta["t_melt"]))
    names = []
    q = np.r_[-f.xi[::-1], f.xi]
    edge = lambda d: np.minimum(np.where(np.isfinite(d), d, H), H)                         # noqa: E731
    if np.isfinite(up).any():
        a, b = edge(up), edge(low)
        a, b = np.r_[a[::-1], a], np.r_[b[::-1], b]
        a, b, q = np.r_[a[0], a, a[-1]], np.r_[b[0], b, b[-1]], np.r_[-1.0, q, 1.0]        # the outer cells reach to the wall
        fig.add_trace(go.Scatter(x=np.r_[q * R(a), (q * R(b))[::-1]], y=np.r_[a, b[::-1]], mode="lines", fill="toself",
                                 fillcolor="rgba(244,114,48,0.33)" if shade else "rgba(0,0,0,0)", line=dict(color="#7a2e0e" if shade else "white", width=1.5),
                                 hoverinfo="skip", showlegend=False))
        at = lambda d, x: float(np.interp(x, f.xi, edge(d)))                                # noqa: E731
        names += [(0.45 * at(up, 1.0), 1.0, "Lumpy zone"), (0.5 * (at(up, 0.45) + at(low, 0.45)), 0.45, "Cohesive zone")]
        if np.min(edge(low)) < H - 0.3:
            x = 0.35 if at(low, 0.35) < H - 0.3 else float(f.xi[np.argmin(edge(low))])
            names.append((0.5 * (at(low, x) + H), x, "Dripping zone"))
    top, inner = deadman_top(f), raceway_edge(f)
    if top is not None:
        ok = np.isfinite(top)
        half = 1.0 / (2 * len(f.xi))
        qs, zs = np.repeat(f.xi[ok], 2) + np.tile([-half, half], ok.sum()), np.repeat(top[ok], 2)
        qs, zs = np.r_[-qs[::-1], qs], np.r_[zs[::-1], zs]
        fig.add_trace(go.Scatter(x=np.r_[qs * R(zs), qs[-1] * R(H), qs[0] * R(H)], y=np.r_[zs, H, H], mode="lines", fill="toself", fillcolor="rgba(60,64,72,0.82)",
                                 line=dict(width=0), hoverinfo="skip", showlegend=False))
    if inner is not None:
        a, w = np.linspace(0, np.pi, 30), 0.5 * (1.0 - inner) * R(H)
        for s in (-1, 1):
            fig.add_trace(go.Scatter(x=s * (R(H) - w) + w * np.cos(a), y=H - 0.45 * np.sin(a), mode="lines", fill="toself", fillcolor="#ffd43b",
                                     line=dict(color="#e67700", width=1.2), hoverinfo="skip", showlegend=False))
        names.append((H - 0.1, 0.95, "Raceway"))
    names.append((H + 0.2 * HEARTH, 0.6, "Deadman"))                 # below the tuyeres schematic; above them only where calculated
    return names


def furnace(f, case: dict, view: str, notes: dict, height: int = 640, lower: bool = False) -> go.Figure:
    """Furnace section coloured by one 2D field. notes: texts 'charge', 'gas', 'blast'. lower: only the part from the belly down, enlarged."""
    g = ShaftGeometry.from_dict(case["geometry"])
    H, rmax = g.H, float(np.max(g.Dp)) / 2
    zp, rp = np.asarray(g.zp), np.asarray(g.Dp) / 2
    fig = go.Figure()
    zones_view = view == "Zones"
    if zones_view:
        t_melt = float(f.meta["t_melt"])
        xs, zs, tt = _section_grid(f, f["t"], 281, 480)
        val = classify(tt, *reduction_limits(f), T_SOFT, t_melt)
        n = len(ZONE_COLORS)
        scale = [[(k + d) / n, c] for k, c in enumerate(ZONE_COLORS) for d in (0, 1)]
        fig.add_trace(go.Heatmap(x=xs, y=zs, z=val, zmin=-0.5, zmax=n - 0.5, colorscale=scale, showscale=False,
                                 hoverinfo="skip"))
        for k, name in enumerate(ZONE_SHORT):
            fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=name,
                                     marker=dict(symbol="square", size=11, color=ZONE_COLORS[k])))
    else:
        title, fn, colors, limits, unit = VIEWS[view]
        field = np.asarray(fn(f))
        lo, hi, step = limits or _limits(field)
        xs, zs, val = _section_grid(f, field)
        fig.add_trace(go.Contour(
            x=xs, y=zs, z=val, zmin=lo, zmax=hi, colorscale=colors, hoverinfo="skip", line=dict(color="white", width=0 if view == "Gas flow" else 1.4),
            contours=dict(coloring="heatmap", showlabels=view != "Gas flow", showlines=view != "Gas flow", start=lo + step, end=hi, size=step,
                          labelfont=dict(size=11, color=INK)),
            colorbar=dict(orientation="h", y=-0.01, yanchor="top", len=0.72, thickness=10, outlinewidth=0,
                          title=dict(text=f"{title} [{unit}]", side="bottom", font=dict(size=12)), tickfont=dict(size=11))))

    flow_view = view == "Gas flow"
    zone_names = _zone_marks(fig, f, shade=flow_view) if flow_view or zones_view else []
    if flow_view:
        _gas_lines(fig, f)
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
    cd = [np.asarray(v) for v in (f["T"] - K0, f["t"] - K0, eta_co(f), 100 * f["fs"], 100 * f["x"], 100 * f["y"], speed(f), *velocity(f))]
    cd = np.stack([np.c_[c[:, ::-1], c] for c in cd], axis=-1)[::2]
    X = (xr[None, :] * f.R[:, None])[::2]
    Z = np.repeat(f.z[:, None], len(xr), axis=1)[::2]
    fig.add_trace(go.Scatter(
        x=X.ravel(), y=Z.ravel(), mode="markers", marker=dict(size=9, color="rgba(0,0,0,0)"), showlegend=False,
        customdata=cd.reshape(-1, cd.shape[-1]),
        hovertemplate="<b>%{y:.1f} m deep, %{x:.1f} m from the axis</b><br>Gas %{customdata[0]:.0f} °C, solid "
                      "%{customdata[1]:.0f} °C<br>ηCO %{customdata[2]:.0f} %, reduction %{customdata[3]:.0f} %<br>"
                      "CO %{customdata[4]:.1f} %, CO2 %{customdata[5]:.1f} %<br>Gas speed %{customdata[6]:.1f} m/s (up %{customdata[7]:.1f}, "
                      "outward %{customdata[8]:.1f})<extra></extra>"))
    # section names and depth scale
    xl = rmax + WALL + 0.9
    names = [(0.5 * (s["z_top"] + s["z_bot"]), s["name"].capitalize(), s["z_bot"] - s["z_top"]) for s in g.sections()]
    names += [(0.0, "Stock line", 9), (H, "Tuyeres", 9), (H + 0.62 * HEARTH, "Hearth", 9)]
    if flow_view:                                                          # the zones instead of the parts of the furnace
        names, y = [], -9.0
        gap = 0.6 if lower else 0.95                                      # room for one line of text [m]
        zone_names = [(0.0, 1.0, "Stock line"), *zone_names, (H + 0.62 * HEARTH, 1.0, "Slag, hot metal")]
        for z, q, name in sorted(zone_names):
            if lower and z < H - 7.0:
                continue
            y = max(z, y + gap)
            fig.add_shape(type="line", x0=q * np.interp(z, zp, rp), x1=xl + 0.6, y0=z, y1=y, line=dict(color="#7d8792", width=1))
            fig.add_annotation(x=xl + 0.7, y=y, text=name, showarrow=False, xanchor="left", font=dict(size=12, color=INK))
    for z, name, size in names:
        if size < 0.8:
            continue
        rz = np.interp(z, zp, rp) + WALL + (0.95 if name == "Tuyeres" else 0.05)
        fig.add_shape(type="line", x0=rz, x1=xl + 0.6, y0=z, y1=z, line=dict(color="#b5bcc4", width=1))
        fig.add_annotation(x=xl + 0.7, y=z, text=name, showarrow=False, xanchor="left", font=dict(size=12, color=MUTED))
    x_ax = -rmax - WALL - 1.0
    for z in np.arange(0 if not lower else np.ceil(H - 7.0), H + 0.01, 1 if lower else 5):
        fig.add_shape(type="line", x0=x_ax, x1=x_ax + 0.35, y0=z, y1=z, line=dict(color="#b5bcc4", width=1))
        fig.add_annotation(x=x_ax - 0.1, y=z, text=f"{z:.0f}" + (" m" if z == 0 else ""), showarrow=False,
                           xanchor="right", font=dict(size=11, color=MUTED))
    for x, y, key, anchor in ((-0.6, -TOP - 1.35, "charge", "right"), (0.6, -TOP - 1.35, "gas", "left"),
                              (0, H + HEARTH + 1.25, "blast", "center")):
        if lower:
            break
        fig.add_annotation(x=x, y=y, text=notes[key], showarrow=False, xanchor=anchor, align=anchor,
                           yanchor="middle", font=dict(size=12, color=INK))
    fig.update_xaxes(visible=False, range=[-rmax - 4.6, rmax + 5.4], fixedrange=True, constrain="domain")
    fig.update_yaxes(visible=False, range=[H + HEARTH + 0.6, H - 7.2] if lower else [H + HEARTH + 1.9, -TOP - 2.6], fixedrange=True, scaleanchor="x")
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
            "Reduction": "reduction", "Zones": "temperature", "Gas flow": "pressure", "Burden flow": "temperature"}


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
