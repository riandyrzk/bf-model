"""Flow of the solids to the raceway and dripping liquid (burden_flow = "potential"), after Figs. 7, 10 and 12 of Shen et al. (2015)."""
from __future__ import annotations

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from bfmodel.zones2d import T_SOFT, boundary_depth
from furnacefig import BLUES, FONT, HEAT, INK, K0, MUTED


def _grid(f, v, z, r):
    """Cell values on a regular grid (no smoothing); NaN outside the furnace."""
    q = r[None, :] / np.interp(z, np.r_[0.0, f.z], np.r_[f.R[0], f.R])[:, None]
    j = np.clip((q * len(f.xi)).astype(int), 0, len(f.xi) - 1)
    i = np.clip((z / f.meta["dz"]).astype(int), 0, len(f.z) - 1)[:, None]
    return np.where(q > 1, np.nan, v[i, j])


def streamlines(f, starts) -> list[tuple[np.ndarray, np.ndarray]]:
    """Paths (r, z) of the solids from the stock line. Between the cells the speed is interpolated in r/R and z."""
    H, R = float(f.meta["H"]), lambda z: np.interp(z, np.r_[0.0, f.z], np.r_[f.R[0], f.R])
    at = lambda v, q, z: np.interp(q, f.xi, [np.interp(z, f.z, v[:, j]) for j in range(len(f.xi))])       # noqa: E731
    out = []
    for q0 in starts:
        q, z, path = q0, 0.0, [(q0 * R(0.0), 0.0)]
        for _ in range(4000):
            down, side = at(f["solid_down"], q, z), at(f["solid_out"], q, z)
            n = np.hypot(down, side)
            if n <= 0 or z >= H:
                break
            ds = 0.05
            z += ds * down / n
            q = min(max(q + ds * side / n / R(z), 0.0), 1.0)           # the grid lines r/R = const follow the wall
            path.append((q * R(z), z))
        out.append(tuple(np.array(path).T))
    return out


def figure(f, height: int = 700) -> go.Figure:
    H, rmax = float(f.meta["H"]), float(np.max(f.R))
    a = max(H - 0.42 * H, 0.0)
    wide = height >= 700
    fig = make_subplots(rows=1, cols=3, column_widths=[0.28, 0.36, 0.36], horizontal_spacing=0.09 if wide else 0.12, subplot_titles=[
        "<b>Solids</b>, m/h", "<b>Liquid</b>, kg/m² s", "<b>Liquid temp.</b>, °C"])
    r = np.linspace(0.0, rmax, 160)
    area = f["V"] / f.meta["dz"]
    speed = np.hypot(f["solid_down"], f["solid_out"])
    liquid = np.where(f["liquid"] > 1.0, f["liquid"] / area / 3600.0, np.nan)
    whole, low = np.linspace(0.01, H - 0.01, 700), np.linspace(a, H - 0.01, 500)
    hover = "%{y:.1f} m deep, %{x:.1f} m from the axis<extra></extra>"
    for c, z, v, col, name, dec in ((1, whole, speed, BLUES, "Speed %{z:.2f} m/h", 1), (2, low, liquid, BLUES, "Liquid %{z:.2f} kg/m² s", 2),
                                    (3, low, f["tl"] - K0, HEAT, "Liquid %{z:.0f} °C", 0)):
        g = _grid(f, v, z, r)
        top = float(np.nanpercentile(g, 99.0)) if np.isfinite(g).any() else 1.0
        x = fig.get_subplot(1, c).xaxis.domain
        fig.add_trace(go.Heatmap(x=r, y=z, z=g, zmin=float(np.nanmin(g)) if c == 3 and np.isfinite(g).any() else 0.0, zmax=top, colorscale=col, zsmooth=False,
                                 hovertemplate=name + "<br>" + hover,
                                 colorbar=dict(orientation="h", x=(x[0] + x[1]) / 2, len=x[1] - x[0], y=-0.045, yanchor="top", thickness=9, nticks=4 if wide else 3,
                                               tickformat=f".{dec}f", tickfont=dict(size=11))), row=1, col=c)
    for x, z in streamlines(f, np.linspace(0.05, 0.95, 10)):
        fig.add_trace(go.Scatter(x=x, y=z, mode="lines", line=dict(color="#e8590c", width=1.5), hoverinfo="skip", showlegend=False), row=1, col=1)
    dead = _grid(f, f["deadman"], low, r)
    wall = np.interp(np.r_[0.0, f.z, H], np.r_[0.0, f.z], np.r_[f.R[0], f.R])
    for c in (1, 2, 3):
        fig.add_trace(go.Scatter(x=np.r_[0, wall, 0, 0], y=np.r_[0, 0, f.z, H, H, 0], mode="lines", line=dict(color=MUTED, width=1.2),
                                 hoverinfo="skip", showlegend=False), row=1, col=c)
        for temp in (T_SOFT, float(f.meta["t_melt"])):
            d = boundary_depth(f, temp)
            fig.add_trace(go.Scatter(x=f.xi * np.interp(d, f.z, f.R), y=d, mode="lines", line=dict(color=INK, width=2, dash="dash"),
                                     hoverinfo="skip", showlegend=False), row=1, col=c)
        if np.nansum(dead) > 0:
            fig.add_trace(go.Heatmap(x=r, y=low, z=np.where(dead > 0, 1.0, np.nan), colorscale=[[0, "#8d8d8d"], [1, "#8d8d8d"]], opacity=0.55, showscale=False,
                                     hoverinfo="skip"), row=1, col=c)
    for name, mark in (("Path of ore and coke", dict(mode="lines", line=dict(color="#e8590c", width=1.5))),
                       (f"Burden at {T_SOFT - K0:.0f} and {f.meta['t_melt'] - K0:.0f} °C", dict(mode="lines", line=dict(color=INK, width=2, dash="dash"))),
                       ("Deadman", dict(mode="markers", marker=dict(symbol="square", size=12, color="#8d8d8d")))):
        fig.add_trace(go.Scatter(x=[None], y=[None], name=name, **mark), row=1, col=1)
    fig.update_xaxes(range=[-0.05, rmax + 0.1], showgrid=False, zeroline=False, showticklabels=False, ticks="", fixedrange=True)
    fig.update_yaxes(showgrid=False, zeroline=False, fixedrange=True)
    fig.update_yaxes(range=[H + 0.1, -0.1], title=dict(text="Depth below the stock line [m]", font=dict(size=12)), row=1, col=1)
    fig.update_yaxes(range=[H + 0.05, a], row=1, col=2)
    fig.update_yaxes(range=[H + 0.05, a], showticklabels=False, ticks="", row=1, col=3)
    fig.update_annotations(font_size=13)
    fig.update_layout(height=height, margin=dict(t=34, b=100 if wide else 130, l=58, r=10), font=FONT, plot_bgcolor="white", paper_bgcolor="white",
                      legend=dict(orientation="h", x=0, y=-0.11 if wide else -0.14, yanchor="top", font=dict(size=12), entrywidth=165 if wide else 180))
    return fig
