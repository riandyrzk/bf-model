"""One combined plot laid out like Fig. 6 (B.F. A) / Fig. 7 (B.F. D) of Muchi (1967).

All profiles share the height axis z (stock line at the top, tuyere level at the bottom).
Every variable gets its own horizontal scale, stacked under the plot as in the paper,
and the gas density rho has its scale on top.
"""
from __future__ import annotations

import plotly.graph_objects as go

# name, column, label, scale factor, paper axis range per furnace, colour
VARS = [
    ("T", "T", "T (gas) [K]", 1.0, {"A": (0, 2200), "D": (0, 2200)}, "#d62728"),
    ("t", "t", "t (solid) [K]", 1.0, None, "#ff7f0e"),            # shares the T axis
    ("rho_b", "rho_b", "ρ_b [kg/m³ bed]", 1.0, {"A": (800, 1200), "D": (900, 1300)}, "#8c564b"),
    ("fs", "fs", "f_s", 1.0, {"A": (0, 1), "D": (0, 1)}, "#2ca02c"),
    ("fl", "fl", "f_l", 1.0, None, "#17becf"),                     # shares the f_s axis
    ("p", "p", "p × 10⁻⁴ [kg/m²]", 1e-4, {"A": (0.8, 3.2), "D": (0.8, 3.2)}, "#7f7f7f"),
    ("w", "w", "w (H₂)", 1.0, {"A": (0.035, 0.08), "D": (0.02, 0.04)}, "#9467bd"),
    ("x", "x", "x (CO)", 1.0, {"A": (0, 0.45), "D": (0, 0.45)}, "#1f77b4"),
    ("y", "y", "y (CO₂)", 1.0, None, "#e377c2"),                   # shares the x axis
    ("F", "F", "F × 10⁻⁵ [Nm³/hr]", 1e-5, {"A": (2.2, 2.64), "D": None}, "#bcbd22"),
    ("v", "v", "v (H₂O)", 1.0, {"A": (0, 0.01), "D": (0, 0.01)}, "#aec7e8"),
    ("rho", "rho", "ρ [kg/Nm³]", 1.0, {"A": (1.16, 1.36), "D": (1.16, 1.36)}, "#000000"),
]
SHARES = {"t": "T", "fl": "fs", "y": "x"}
DEFAULT_ON = ["T", "t", "fs", "fl", "x", "y", "w", "p", "rho_b", "F", "rho"]


def build(df, meta: dict, paper: dict, furnace: str, show: list[str], height: int = 900) -> go.Figure:
    show = [k for k, *_ in VARS if k in show]
    # one axis per "owner" variable (shared variables reuse their owner's axis)
    owners = []
    for k in show:
        o = SHARES.get(k, k)
        if o not in owners:
            owners.append(o)
    bottom = [o for o in owners if o != "rho"]
    n_bot = max(len(bottom), 1)
    step = 0.055
    y0 = min(step * (n_bot - 1), 0.6)
    axis_of = {}
    layout = {}
    info = {k: (col, lab, sc, rng, colr) for k, col, lab, sc, rng, colr in VARS}
    for i, o in enumerate(bottom):
        name = "xaxis" if i == 0 else f"xaxis{i + 1}"
        ref = "x" if i == 0 else f"x{i + 1}"
        axis_of[o] = ref
        col, lab, sc, rng, colr = info[o]
        r = (rng or {}).get(furnace) if rng else None
        title = " / ".join(info[k][1] for k in show if SHARES.get(k, k) == o)
        ax = dict(title=dict(text=title, font=dict(size=11, color=colr), standoff=2),
                  tickfont=dict(size=10, color=colr), showgrid=(i == 0), zeroline=False,
                  ticks="outside", ticklen=3, linecolor=colr, showline=True, tickmode="auto", nticks=8)
        if r:
            ax["range"] = list(r)
        if i == 0:
            ax.update(anchor="y", side="bottom")
        else:
            ax.update(anchor="free", overlaying="x", side="bottom", position=y0 - step * i)
        layout[name] = ax
    if "rho" in owners:
        idx = len(bottom) + 1
        ref = f"x{idx}"
        axis_of["rho"] = ref
        col, lab, sc, rng, colr = info["rho"]
        r = (rng or {}).get(furnace)
        layout[f"xaxis{idx}"] = dict(title=dict(text=lab, font=dict(size=11)), side="top", overlaying="x",
                                     anchor="y", range=list(r) if r else None, showgrid=False,
                                     tickfont=dict(size=10), showline=True, tickmode="auto", nticks=8)
    # bottom axes sit below the plotting area: shrink the y domain
    layout["yaxis"] = dict(domain=[y0 + 0.02, 1.0], autorange="reversed",
                           title="z, distance below stock line [m]", zeroline=False)

    fig = go.Figure()
    for k in show:
        col, lab, sc, rng, colr = info[k]
        ref = axis_of[SHARES.get(k, k)]
        fig.add_trace(go.Scatter(x=df[col] * sc, y=df["z"], name=lab, mode="lines", xaxis=ref,
                                 line=dict(color=colr, width=2.2, dash="dot" if k in ("t", "fl", "y") else "solid"),
                                 hovertemplate=f"{lab}: %{{x:.4g}}<br>z = %{{y:.2f}} m<extra></extra>"))
        if k in paper:
            zp, vp = paper[k]
            fig.add_trace(go.Scatter(x=vp * sc, y=zp, name=f"{lab}, paper", mode="markers", xaxis=ref,
                                     marker=dict(color=colr, size=9, symbol="circle-open", line=dict(width=2)),
                                     hovertemplate=f"paper {lab}: %{{x:.4g}}<br>z = %{{y:.2f}} m<extra></extra>"))
    H = meta.get("H")
    for z_mark, txt in [(0.0, "S.L."), (meta.get("z_melt"), "melting (t = t_melt)"), (H, "T.L. (tuyere)")]:
        if z_mark is not None:
            fig.add_hline(y=z_mark, line_dash="dash", line_color="grey", line_width=1,
                          annotation_text=txt, annotation_position="top left", annotation_font_size=10)
    fig.update_layout(height=height, margin=dict(t=70, l=70, r=30, b=20),
                      legend=dict(orientation="v", x=1.01, y=1, font=dict(size=11)),
                      hovermode="closest", plot_bgcolor="white", **layout)
    return fig
