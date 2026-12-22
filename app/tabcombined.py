"""App view: combined multi-panel figure, laid out like Fig. 5 of Spirin, Yaroshenko & Lavrov (2016)."""
from __future__ import annotations

import plotly.graph_objects as go
import streamlit as st

from bfmodel.combined import FRAMES, axis_range, clipped_note, derive, thermal_boundary


def _html(s: str) -> str:
    for a, b in (("t_g", "t<sub>g</sub>"), ("t_m", "t<sub>m</sub>"), ("Q_chem", "Q<sub>chem</sub>"),
                 ("m_app", "m<sub>app</sub>"), ("Fe_met", "Fe<sub>met</sub>"), ("q_g", "q<sub>g</sub>"),
                 ("W_m", "W<sub>m</sub>"), ("W_g", "W<sub>g</sub>")):
        s = s.replace(a, b)
    return s


def build(df, meta: dict, height: int = 820) -> go.Figure:
    d, zb, H = derive(df), thermal_boundary(df), float(meta["H"])
    fig, layout = go.Figure(), {}
    gap, y_lo, y_hi = 0.025, 0.17, 0.90
    unit = (1.0 - gap * (len(FRAMES) - 1)) / sum(f["width"] for f in FRAMES)
    x0, n = 0.0, 0
    for i, fr in enumerate(FRAMES, start=1):
        dom, first, n_bottom = [x0, x0 + unit * fr["width"]], None, 0
        yref = "y" if i == 1 else f"y{i}"
        for a in fr["axes"]:
            n += 1
            ref = "x" if n == 1 else f"x{n}"
            color = a["series"][0][2] if len(a["series"]) == 1 and len(fr["axes"]) > 1 else None
            ax = dict(domain=dom, range=list(axis_range(a, d)), side=a["side"], tickmode="auto", nticks=6, zeroline=False,
                      title=dict(text=_html(a["title"]), font=dict(size=12), standoff=4), ticks="outside",
                      showline=True, linecolor=color, tickfont=dict(size=11, color=color), showgrid=first is None)
            if first is None:
                first = ref
                ax["anchor"] = yref
            else:
                ax["overlaying"] = first
                if a["side"] == "bottom":
                    ax.update(anchor="free", position=y_lo - 0.09 * n_bottom)
                else:
                    ax["anchor"] = yref
            n_bottom += a["side"] == "bottom"
            layout["xaxis" if n == 1 else f"xaxis{n}"] = ax
            for key, lab, col, dash, *_ in a["series"]:
                fig.add_trace(go.Scatter(
                    x=d[key], y=d["z"], xaxis=ref, yaxis=yref, mode="lines", name=_html(lab),
                    line=dict(color=col, width=2.2, dash=dash), legendgroup=fr["title"],
                    legendgrouptitle_text=fr["title"],
                    hovertemplate=f"{_html(lab)}: %{{x:.3g}}<br>z = %{{y:.2f}} m<extra></extra>"))
        layout["yaxis" if i == 1 else f"yaxis{i}"] = dict(
            domain=[y_lo, y_hi], anchor=first, range=[H, 0], showline=True, mirror=True, zeroline=False,
            showticklabels=i == 1, title="Distance from the charge level [m]" if i == 1 else None,
            **({} if i == 1 else {"matches": "y"}))
        fig.add_annotation(text="<b>" + fr["title"].replace(", ", ",<br>", 1).replace("Heat-", "Heat-<br>") + "</b>",
                           x=sum(dom) / 2, y=1.0, xref="paper", yref="paper", xanchor="center", yanchor="bottom",
                           showarrow=False, font=dict(size=13))
        if zb is not None:
            fig.add_shape(type="line", x0=dom[0], x1=dom[1], xref="paper", y0=zb, y1=zb, yref=yref,
                          line=dict(color="grey", width=1.2, dash="longdash"))
        if any(s[0] == "m" for a in fr["axes"] for s in a["series"]):
            fig.add_shape(type="line", x0=1, x1=1, xref=first, y0=0, y1=1, yref=f"{yref} domain",
                          line=dict(color="grey", width=1))
        x0 = dom[1] + gap
    fig.update_layout(height=height, margin=dict(t=60, l=60, r=10, b=10), hovermode="closest",
                      legend=dict(font=dict(size=11), groupclick="toggleitem"), **layout)
    return fig


def render(df, meta: dict) -> None:
    st.markdown("Heat transfer and reduction along the height, laid out like **Fig. 5** of Spirin, Yaroshenko & "
                "Lavrov, IOP Conf. Ser.: Mater. Sci. Eng. 150 (2016) 012022. Every curve is calculated by this "
                "model and follows the sliders; no values are taken from that paper.")
    st.plotly_chart(build(df, meta), width="stretch", key="combined")
    zb, note = thermal_boundary(df), clipped_note(derive(df))
    st.caption(
        (f"Dashed line: boundary between the thermal zones, {zb:.1f} m (start of coke gasification). " if zb else "")
        + "φ: degree of reduction (f_s). m: ratio of the heat-capacity flows of burden and gas; m_app also "
        "includes the heat of reaction and has a gap where the burden is hardly heated. Q_chem > 0: heat "
        "released. Iron phases follow from f_s, one stage at a time, gangue not counted. q_g: coke carbon "
        "gasified above that level. " + (note + ". " if note else "") + "Assumptions: README list 3d.")
