"""2D result drawn in the layout of Shen et al., Metall. Mater. Trans. B 46 (2015) 432, Figs. 13-17.

(a) the vertical plane from the axis to the wall, inside the outline of a 30 degree sector; (b) half of the furnace with the same
field on horizontal slices. The two grey surfaces are the limits of the cohesive zone. The 2D model is the same all around the
axis, so the picture is its result turned about the axis, not a 3D calculation.
"""
from __future__ import annotations

import textwrap

import numpy as np
import plotly.graph_objects as go

from bfmodel.zones2d import T_SOFT, boundary_depth
from furnacefig import FONT, INK, K0, MUTED, eta_co

RAINBOW = ["#0000ff", "#0080ff", "#00ffff", "#00ff80", "#00ff00", "#80ff00", "#ffff00", "#ff8000", "#ff0000"]     # scale of the journal
SECTOR = np.radians(15.0)              # half angle of the sector (12 tuyeres)
FLAT = dict(ambient=1.0, diffuse=0.0, specular=0.0, fresnel=0.0, roughness=1.0)

# view -> title, unit, field, (min, max) or None = from the result, number of colour bands or None = smooth, decimals
VIEWS = {
    "Solid temp.": ("Solid temperature", "°C", lambda f: f["t"] - K0, None, 12, 0),
    "Gas temp.": ("Gas temperature", "°C", lambda f: f["T"] - K0, None, 12, 0),
    "CO": ("CO in the gas", "vol %", lambda f: 100 * f["x"], None, None, 1),
    "Gas ηCO": ("Gas utilisation ηCO", "%", eta_co, None, None, 0),
    "Reduction": ("Reduction of the ore", "%", lambda f: 100 * f["fs"], (0, 100), None, 0),
}


def _rgb(c):
    return np.array([int(c[i:i + 2], 16) for i in (1, 3, 5)], float)


def colorscale(bands: int | None) -> list:
    """Journal's rainbow, smooth or in equal bands."""
    if not bands:
        return [[i / (len(RAINBOW) - 1), c] for i, c in enumerate(RAINBOW)]
    pos, cols = np.linspace(0, 1, len(RAINBOW)), np.array([_rgb(c) for c in RAINBOW])
    out = []
    for k in range(bands):
        c = "rgb(%d,%d,%d)" % tuple(np.interp(k / (bands - 1), pos, cols[:, i]) for i in range(3))
        out += [[k / bands, c], [(k + 1) / bands, c]]
    return out


def _sample(f, values, z, q):
    """Values at depths z (n,) and r/R q (m,): (n, m)."""
    col = np.array([np.interp(z, f.z, values[:, j]) for j in range(values.shape[1])])
    return np.array([np.interp(q, f.xi, col[:, i]) for i in range(len(z))])


def figure(f, title: str, unit: str, values: np.ndarray, limits=None, bands: int | None = None, decimals: int = 0,
           height: int = 640, hearth: float = 1.0, slices: int = 9) -> go.Figure:
    """Both drawings for one field ``values`` (nz, nr) of the 2D result ``f``. Drag to turn."""
    H, zg = float(f.meta["H"]), np.r_[0.0, f.z, float(f.meta["H"])]
    zz = np.linspace(0.0, H, 241)
    R = lambda z: np.interp(z, zg, np.r_[f.R[0], f.R, f.R[-1]])                 # noqa: E731
    rmax, q = float(np.max(f.R)), np.linspace(0.0, 1.0, 41)
    lo, hi = limits or (float(np.min(values)), float(np.max(values)))
    if limits is None and unit in ("K", "°C"):
        for step in (50, 100, 150, 200, 250, 300):                                # round limits, at most `bands` bands
            a, b = step * np.floor(lo / step), step * np.ceil(hi / step)
            if (b - a) / step <= (bands or 12):
                break
        lo, hi, bands = a, b, bands and int(round((b - a) / step))
    fmt = f"{{:.{decimals}f}}"
    fig = go.Figure()
    grey = lambda c: [[0, c], [1, c]]                                            # noqa: E731

    def field(x, y, depth, v, scene, bar=False):
        txt = np.array([[f"{title}: {fmt.format(c)} {unit}<br>{d:.1f} m deep, {r:.1f} m from the axis" for c, d, r in zip(*row)]
                        for row in zip(v, np.broadcast_to(depth, v.shape), np.hypot(x, y))])
        n = bands or 4
        ticks = np.linspace(lo, hi, n + 1)
        fig.add_trace(go.Surface(
            x=x, y=y, z=-np.broadcast_to(depth, v.shape), surfacecolor=v, cmin=lo, cmax=hi, colorscale=colorscale(bands), showscale=bar,
            lighting=FLAT, text=txt, hovertemplate="%{text}<extra></extra>", scene=scene, contours=dict(x_highlight=False, y_highlight=False, z_highlight=False),
            colorbar=dict(title=dict(text=f"{textwrap.fill(title, 13)}\n[{unit}]".replace("\n", "<br>"), side="top", font=dict(size=13, color=INK)), tickvals=ticks,
                          ticktext=[fmt.format(t) for t in ticks], thickness=18, len=0.62, x=0.0, xanchor="left", y=0.6, outlinewidth=1,
                          outlinecolor=MUTED, tickfont=dict(size=12, color=INK)) if bar else None))

    def line(x, y, z, scene):
        fig.add_trace(go.Scatter3d(x=x, y=y, z=-np.asarray(z), mode="lines", line=dict(color="#555555", width=1.5), hoverinfo="skip",
                                   showlegend=False, scene=scene))

    def plain(x, y, z, colour, scene, opacity=1.0, light=None):
        fig.add_trace(go.Surface(x=x, y=y, z=-z, surfacecolor=np.zeros_like(x), colorscale=grey(colour), showscale=False, opacity=opacity,
                                 hoverinfo="skip", scene=scene, lighting=light or dict(ambient=0.62, diffuse=0.55, specular=0.02, fresnel=0.0),
                                 contours=dict(x_highlight=False, y_highlight=False, z_highlight=False)))

    # ---- (a) vertical plane in a sector
    rr = q[None, :] * R(zz)[:, None]
    field(rr, np.zeros_like(rr), zz[:, None], _sample(f, values, zz, q), "scene", bar=True)
    zo = np.r_[zz, H + hearth]
    ro = np.r_[R(zz), f.R[-1]]
    for s in (-1, 1):
        line(ro * np.cos(SECTOR), s * ro * np.sin(SECTOR), zo, "scene")
        for d, r in ((0.0, ro[0]), (H + hearth, ro[-1])):
            line([0, r * np.cos(SECTOR)], [0, s * r * np.sin(SECTOR)], [d, d], "scene")
    line([0, 0], [0, 0], [0, H + hearth], "scene")
    arc = np.linspace(-SECTOR, SECTOR, 13)
    for d, r in ((0.0, ro[0]), (H + hearth, ro[-1])):
        line(r * np.cos(arc), r * np.sin(arc), np.full(13, d), "scene")
    a = np.linspace(0, 2 * np.pi, 25)
    line(np.full(25, ro[-1]), 0.16 * np.cos(a), H + 0.22 * np.sin(a), "scene")

    # ---- (b) half of the furnace; the cut faces the viewer (-y)
    th = np.linspace(0.0, np.pi, 61)
    plain(ro[:, None] * np.cos(th), ro[:, None] * np.sin(th), np.repeat(zo[:, None], 61, 1), "#6a6a6a", "scene2")
    for d, r in ((0.0, ro[0]), (H + hearth, ro[-1])):
        p = q[:, None] * r
        plain(p * np.cos(th), p * np.sin(th), np.full((len(q), 61), d), "#565656", "scene2")
    for d in np.linspace(0, H, slices + 2)[1:-1]:
        p = q[:, None] * (R(d) - 0.02)
        field(p * np.cos(th), p * np.sin(th), np.full((len(q), 61), d),
              np.repeat(_sample(f, values, np.array([d]), q).T, 61, 1), "scene2")

    # ---- cohesive zone: where the burden reaches the two temperatures
    for temp in (T_SOFT, float(f.meta["t_melt"])):
        z = boundary_depth(f, temp)
        ok = np.isfinite(z)
        if ok.sum() < 2:
            continue
        qq = np.linspace(0.0 if ok[0] else f.xi[ok][0], 1.0 if ok[-1] else f.xi[ok][-1], 41)
        zq = np.interp(qq, f.xi[ok], z[ok])
        rq = qq * (R(zq) - 0.03)
        for sc, ang in (("scene", np.linspace(-SECTOR, 0, 9)), ("scene2", th)):
            plain(rq[:, None] * np.cos(ang), rq[:, None] * np.sin(ang), np.repeat(zq[:, None], len(ang), 1), "#e6e6e6", sc,
                  0.62 if sc == "scene" else 0.42, dict(ambient=0.8, diffuse=0.4, specular=0.0, fresnel=0.0))

    top = 0.35
    zr, L = [-(H + hearth + top), top], H + hearth + 2 * top
    off = dict(visible=False, showspikes=False)
    cam = lambda x, y, z: dict(eye=dict(x=x, y=y, z=z), projection=dict(type="orthographic"), up=dict(x=0, y=0, z=1),   # noqa: E731
                               center=dict(x=0, y=0, z=0))
    box = lambda x, y: dict(xaxis=dict(range=x, **off), yaxis=dict(range=y, **off), zaxis=dict(range=zr, **off), aspectmode="manual",  # noqa: E731
                            aspectratio=dict(x=(x[1] - x[0]) / L * 2.0, y=(y[1] - y[0]) / L * 2.0, z=2.0), bgcolor="rgba(0,0,0,0)")
    half = 0.25 * rmax
    fig.update_layout(
        height=height, margin=dict(l=4, r=4, t=4, b=26), font=FONT, paper_bgcolor="white", hoverlabel=dict(bgcolor="white", font=dict(size=12, color=INK)),
        scene=dict(domain=dict(x=[0.17, 0.55], y=[0, 1]), camera=cam(0.62, -1.65, 0.42), **box([-0.1, rmax + 0.1], [-half - .3, half + .3])),
        scene2=dict(domain=dict(x=[0.5, 1.0], y=[0, 1]), camera=cam(0.62, -1.65, 0.42), **box([-rmax - .1, rmax + .1], [-0.1, rmax + .1])))
    for x, t in ((0.35, "<b>(a)</b> vertical plane"), (0.76, "<b>(b)</b> horizontal slices")):
        fig.add_annotation(x=x, y=0, yshift=-14, xref="paper", yref="paper", text=t, showarrow=False, font=dict(size=12, color=INK))
    return fig


def furnace(f, view: str, height: int = 640) -> go.Figure:
    title, unit, fn, limits, bands, dec = VIEWS[view]
    return figure(f, title, unit, np.asarray(fn(f)), limits, bands, dec, height)
