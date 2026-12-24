"""Calculated ore and coke layers (gas_flow = "explicit"), after Fig. 6(d) of Shen et al. (2015), and the gas flow through them."""
from __future__ import annotations

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from bfmodel.zones2d import T_SOFT, boundary_depth
from furnacefig import BLUES, FONT, INK, K0, MUTED

# state of the burden -> colour; coke and ore as in the journal
STATES = [("Coke layer", "#7f9a00"), ("Ore layer", "#b30000"), ("Ore layer, softening", "#ff9a1f"), ("Coke only (ore molten)", "#c9cf9a")]


def _raster(f, z: np.ndarray, r: np.ndarray):
    """(state, gas flow [kg/m2 s]) at depths z and radii r; NaN outside the furnace. The layer edges are exact, not those of the cells."""
    s = f.meta["layer_stack"]
    R = np.interp(z, np.r_[0.0, f.z], np.r_[f.R[0], f.R])[:, None]
    q = r[None, :] / R
    j = np.clip((q * len(f.xi)).astype(int), 0, len(f.xi) - 1)
    i = np.clip((z / f.meta["dz"]).astype(int), 0, len(f.z) - 1)[:, None]
    n = np.interp(z, s["depth"], s["volume"]) / (s["pair_height"] * s["throat_area"]) + s["phase"]
    ore = (n - np.floor(n))[:, None] < np.asarray(s["ore_share"])[j]
    t = np.array([np.interp(z, f.z, f["t"][:, c]) for c in range(len(f.xi))]).T[np.arange(len(z))[:, None], j]
    molten = np.array([np.interp(z, f.z, f["melted"][:, c]) for c in range(len(f.xi))]).T[np.arange(len(z))[:, None], j] >= 0.5
    state = np.where(molten, 3.0, np.where(ore, np.where(t >= T_SOFT, 2.0, 1.0), 0.0))
    return np.where(q > 1, np.nan, state), np.where(q > 1, np.nan, f["G"][i, j] / 3600.0)


def figure(f, height: int = 700) -> go.Figure:
    """Left: the layers from the axis to the wall. Middle and right: the cohesive zone enlarged, layers and gas flow with its direction."""
    H, rmax = float(f.meta["H"]), float(np.max(f.R))
    up, low = boundary_depth(f, T_SOFT), boundary_depth(f, float(f.meta["t_melt"]))
    # enlarged part: around the highest point of the melting line, where the gas enters the cohesive zone
    a = min(max(np.nanmin(low) - 1.8 if np.isfinite(low).any() else H, 0.0), max(H - 4.5, 0.0))
    b = min(a + 4.5, H)
    fig = make_subplots(rows=1, cols=3, column_widths=[0.24, 0.38, 0.38], horizontal_spacing=0.06 if height >= 700 else 0.1, subplot_titles=[
        "<b>Layers</b>", f"<b>Enlarged</b>, {a:.1f}-{b:.1f} m", "<b>Gas flow</b>"])
    k = len(STATES)
    scale = [[(i + d) / k, c] for i, (_, c) in enumerate(STATES) for d in (0, 1)]
    r = np.linspace(0.0, rmax, 160)
    for c, z in ((1, np.linspace(0.005, H - 0.005, 1100)), (2, np.linspace(a + 0.005, b - 0.005, 500))):
        state, G = _raster(f, z, r)
        fig.add_trace(go.Heatmap(x=r, y=z, z=state, zmin=-0.5, zmax=k - 0.5, colorscale=scale, showscale=False, zsmooth=False, hoverinfo="skip"),
                      row=1, col=c)
    fig.add_trace(go.Heatmap(x=r, y=z, z=G, zmin=0, zmax=float(np.nanpercentile(G, 98)), colorscale=BLUES, zsmooth=False,
                             hovertemplate="Gas flow %{z:.2f} kg/m² s<br>%{y:.1f} m deep, %{x:.1f} m from the axis<extra></extra>",
                             colorbar=dict(title=dict(text="kg/m² s", side="top", font=dict(size=12)), x=1.0, xanchor="left", len=0.6, thickness=12, tickfont=dict(size=11))), row=1, col=3)
    # direction of the gas: one stroke per cell, in every second row; the dot is where the gas comes from
    rows = np.nonzero((f.z > a + 0.1) & (f.z < b - 0.1))[0][::2]
    Nz, Nr = f["Nz"][rows], f["Nr"][rows]
    size = np.maximum(np.hypot(Nz, Nr), 1e-9)
    L = 0.32 * rmax / len(f.xi)
    x0, y0 = f.r[rows], np.repeat(f.z[rows][:, None], len(f.xi), 1)
    dx, dy = L * Nr / size, -L * Nz / size
    gap = np.full(x0.size, np.nan)
    fig.add_trace(go.Scatter(x=np.c_[(x0 - dx).ravel(), (x0 + dx).ravel(), gap].ravel(), y=np.c_[(y0 - dy).ravel(), (y0 + dy).ravel(), gap].ravel(),
                             mode="lines", line=dict(color="#e8590c", width=1.3), hoverinfo="skip", showlegend=False), row=1, col=3)
    fig.add_trace(go.Scatter(x=(x0 - dx).ravel(), y=(y0 - dy).ravel(), mode="markers", marker=dict(size=3.4, color="#e8590c"), hoverinfo="skip",
                             showlegend=False), row=1, col=3)
    wall = np.interp(np.r_[0.0, f.z, H], np.r_[0.0, f.z], np.r_[f.R[0], f.R])
    for c in (1, 2, 3):
        fig.add_trace(go.Scatter(x=np.r_[0, wall, 0, 0], y=np.r_[0, 0, f.z, H, H, 0], mode="lines",
                                 line=dict(color=MUTED, width=1.2), hoverinfo="skip", showlegend=False), row=1, col=c)
        for d in (up, low):
            fig.add_trace(go.Scatter(x=f.xi * np.interp(d, f.z, f.R), y=d, mode="lines", line=dict(color=INK, width=2, dash="dash"),
                                     hoverinfo="skip", showlegend=False), row=1, col=c)
    for name, col in STATES:
        fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=name, marker=dict(symbol="square", size=12, color=col)), row=1, col=1)
    fig.add_trace(go.Scatter(x=[None], y=[None], mode="lines", name=f"Burden at {T_SOFT - K0:.0f} and {f.meta['t_melt'] - K0:.0f} °C",
                             line=dict(color=INK, width=2, dash="dash")), row=1, col=1)
    fig.update_xaxes(range=[-0.05, rmax + 0.1], showgrid=False, zeroline=False, ticksuffix=" m", nticks=4, fixedrange=True)
    fig.update_yaxes(showgrid=False, zeroline=False, fixedrange=True)
    fig.update_yaxes(range=[H + 0.1, -0.1], title=dict(text="Depth below the stock line [m]", font=dict(size=12)), row=1, col=1)
    for c in (2, 3):
        fig.update_yaxes(range=[b, a], row=1, col=c)
    fig.update_yaxes(showticklabels=False, ticks="", row=1, col=3)                 # same depths as the middle drawing
    fig.update_annotations(font_size=13)
    fig.update_layout(height=height, margin=dict(t=34, b=96, l=58, r=60), font=FONT, plot_bgcolor="white", paper_bgcolor="white",
                      legend=dict(orientation="h", x=0, y=-0.07, yanchor="top", font=dict(size=12), entrywidth=165 if height >= 700 else 180))
    return fig


def window_ratio(f) -> float | None:
    """Sideways gas flow in the coke layers / in the softening ore layers between them (coke windows). None without such cells."""
    t, fo = f["t"], f["ore_layer"]
    cz = (t >= T_SOFT + 50) & (f["melted"] < 0.05)
    ore, coke = cz & (fo > 0.95), cz & (fo < 0.05)
    if not ore.any() or not coke.any():
        return None
    return float(np.average(np.abs(f["Nr"][coke]), weights=f["V"][coke]) / np.average(np.abs(f["Nr"][ore]), weights=f["V"][ore]))
