"""Page Validation, tab Shen et al. (2015): the journal's colour maps next to those of the 2D model."""
from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots
from scipy.interpolate import griddata

import furnace3d as f3
import burdenfig as bf
import layerfig as lf
from bfmodel import gasflow as gf
from bfmodel import shen2015 as sh
from furnacefig import FONT, INK, MUTED

CONFIG = {"displayModeBar": False}
# variable -> name, unit, scale, decimals, limits of the journal's colour scale, bands, figure
VARS = {"Ts": ("Solid temperature", "K", 1, 0, (473, 2240), 12, "13"), "wCO": ("CO in the gas", "mass %", 100, 1, (15.8, 36.2), None, "15"),
        "eta": ("Gas utilisation", "% by mass", 100, 0, (0, 65), None, "16"), "fs": ("Reduction of the ore", "%", 100, 0, (7, 100), None, "17"),
        "MFcoke": ("Coke in the burden", "mass %", 100, 0, (10.7, 100), None, "14a"),
        "MFore": ("Iron oxides and iron", "mass %", 100, 0, (0, 82), None, "14b")}


@st.cache_data(show_spinner="Running the 2D model (up to 1 minute for burden flow)...")
def run(setting: str):
    f = sh.run(setting=setting)
    return f, sh.quantities(f), sh.errors(f)


def _wall(f, z):
    return np.interp(z, np.r_[0.0, f.z], np.r_[f.R[0], f.R])


def maps(f, qs: dict) -> go.Figure:
    """Top row: read from the journal. Bottom row: this model. Same colours and limits in each column."""
    pts = sh.field_points()
    fig = make_subplots(rows=2, cols=len(VARS), horizontal_spacing=0.012, vertical_spacing=0.03,
                        subplot_titles=[f"<b>{v[0]}</b><br>{v[1]}" for v in VARS.values()])
    zz = np.linspace(0.1, float(f.meta["H"]), 200)
    rmax = float(np.max(f.R))
    rr = np.linspace(0.0, rmax, 90)
    q = rr[None, :] / _wall(f, zz)[:, None]
    zg = np.repeat(zz[:, None], len(rr), axis=1)
    for c, (k, (name, unit, sc, dec, lim, bands, _)) in enumerate(VARS.items(), 1):
        p = pts[k]
        qc = np.clip(q, p[:, 0].min(), p[:, 0].max())
        journal = griddata((p[:, 0], p[:, 1] / 25), p[:, 2], (qc, zg / 25))          # between the points read; blank outside them
        if k == "Ts":                                                                # below its last line the journal is above 2240 K
            hot = p[p[:, 2] == 2240]
            journal = np.where(zg > np.interp(q, hot[:, 0], hot[:, 1]), 2240.0, journal)
        model = sh.at(f, qs[k], q.ravel(), zg.ravel()).reshape(q.shape)
        for r, v in ((1, journal), (2, model)):
            v = np.where(q > 1, np.nan, v) * sc
            fig.add_trace(go.Heatmap(x=rr, y=zz, z=v, zmin=lim[0], zmax=lim[1], colorscale=f3.colorscale(bands), showscale=r == 2, zsmooth=False,
                                     hovertemplate=f"{name}, {'journal' if r == 1 else 'model'}: %{{z:.{dec}f}} {unit}<br>%{{y:.1f}} m deep, "
                                                   "%{x:.1f} m from the axis<extra></extra>",
                                     colorbar=dict(orientation="h", x=(c - 0.5) / len(VARS), y=-0.005, yanchor="top", len=0.8 / len(VARS), thickness=9,
                                                   tickvals=[lim[0], sum(lim) / 2, lim[1]], tickformat=f".{0}f", tickfont=dict(size=11))), row=r, col=c)
            zo = np.r_[0.0, zz]
            fig.add_trace(go.Scatter(x=np.r_[0, _wall(f, zo), 0, 0], y=np.r_[0, zo, zo[-1], 0], mode="lines", line=dict(color=MUTED, width=1),
                                     hoverinfo="skip", showlegend=False), row=r, col=c)
    fig.update_xaxes(visible=False, range=[-0.2, rmax + 0.2], fixedrange=True)
    fig.update_yaxes(range=[25, -0.5], showgrid=False, zeroline=False, showticklabels=False, ticks="", fixedrange=True)
    for r, t in ((1, "Journal"), (2, "This model")):
        fig.update_yaxes(title=dict(text=f"<b>{t}</b><br>depth [m]", font=dict(size=13, color=INK)), showticklabels=True, dtick=5, row=r, col=1)
    fig.update_annotations(font_size=12)
    fig.update_layout(height=800, margin=dict(t=46, b=40, l=64, r=8), font=FONT, plot_bgcolor="white", paper_bgcolor="white")
    return fig


def gas_figure(f) -> go.Figure:
    """Left: both gas speeds on the slices of Fig. 9(b), as maps. Right: along the radius at four depths."""
    p, H = sh.gas_speed_points(), float(f.meta["H"])
    depths = np.unique(p[:, 1])
    pick = [2.5, 10.0, 17.5, 20.0, 22.5]
    fig = make_subplots(rows=len(pick), cols=3, column_widths=[0.27, 0.27, 0.46], horizontal_spacing=0.07, vertical_spacing=0.035, shared_xaxes=False,
                        specs=[[{"rowspan": len(pick)}, {"rowspan": len(pick)}, {}]] + [[None, None, {}]] * (len(pick) - 1),
                        subplot_titles=["<b>Journal</b>, Fig. 9(b)", "<b>This model</b>", "<b>Along the radius</b>, m/s"])
    zz, rmax = np.linspace(0.05, H, 240), float(np.max(f.R))
    rr = np.linspace(0.0, rmax, 90)
    q = rr[None, :] / _wall(f, zz)[:, None]
    model = sh.at(f, gf.speed(f), q.ravel(), np.repeat(zz, len(rr))).reshape(q.shape)
    band = np.full(q.shape, np.nan)                                                 # the journal shows slices only: a band around each of them
    for d in depths:
        k = p[p[:, 1] == d]
        rows = np.abs(zz - d) < 0.45
        band[rows] = np.interp(q[rows], k[:, 0], k[:, 2])
    zl, ql = gf.streamlines(f, 7)
    for c, v in ((1, band), (2, model)):
        fig.add_trace(go.Heatmap(x=rr, y=zz, z=np.where(q > 1, np.nan, v), zmin=0.428, zmax=7.182, colorscale=f3.colorscale(None), showscale=c == 2, zsmooth=False,
                                 hovertemplate="%{z:.1f} m/s<br>%{y:.1f} m deep, %{x:.1f} m from the axis<extra></extra>",
                                 colorbar=dict(orientation="h", x=0.23, y=-0.03, yanchor="top", len=0.4, thickness=9, tickvals=[0.428, 2.116, 3.805, 5.493, 7.182],
                                               tickformat=".1f", title=dict(text="Gas speed between the particles [m/s]", side="bottom", font=dict(size=12)))), row=1, col=c)
        zo = np.r_[0.0, zz]
        fig.add_trace(go.Scatter(x=np.r_[0, _wall(f, zo), 0, 0], y=np.r_[0, zo, H, 0], mode="lines", line=dict(color=MUTED, width=1), hoverinfo="skip",
                                 showlegend=False), row=1, col=c)
        fig.update_xaxes(visible=False, range=[-0.1, rmax + 0.1], fixedrange=True, row=1, col=c)
        fig.update_yaxes(range=[H + 0.2, -0.3], showgrid=False, zeroline=False, fixedrange=True, dtick=5, row=1, col=c)
    for k in range(ql.shape[1]):
        fig.add_trace(go.Scatter(x=ql[:, k] * _wall(f, zl), y=zl, mode="lines", line=dict(color="white", width=1.4), hoverinfo="skip", showlegend=False), row=1, col=2)
    fig.update_yaxes(title=dict(text="Depth below the stock line [m]", font=dict(size=12)), row=1, col=1)
    for i, d in enumerate(pick, 1):
        k = p[p[:, 1] == d]
        fig.add_trace(go.Scatter(x=k[:, 0], y=k[:, 2], mode="markers", name="Journal", legendgroup="j", showlegend=i == 1, marker=dict(symbol="circle-open", size=8, color=INK, line=dict(width=1.6)),
                                 hovertemplate="%{y:.1f} m/s"), row=i, col=3)
        fig.add_trace(go.Scatter(x=f.xi, y=gf.slices(f, [d])[0], mode="lines", name="This model", legendgroup="m", showlegend=i == 1, line=dict(color="#257de0", width=2.2),
                                 hovertemplate="%{y:.1f} m/s"), row=i, col=3)
        fig.add_annotation(x=0.99, y=0.06, xref="x domain", yref="y domain", text=f"{d:g} m deep", showarrow=False, xanchor="right", yanchor="bottom",
                           font=dict(size=12, color=MUTED), row=i, col=3)
        fig.update_yaxes(range=[0, 10.5], dtick=5, gridcolor="#e6e6e6", zeroline=False, fixedrange=True, row=i, col=3)
        fig.update_xaxes(range=[0, 1], showticklabels=i == len(pick), gridcolor="#e6e6e6", zeroline=False, fixedrange=True, row=i, col=3)
    fig.update_xaxes(title=dict(text="Distance from the axis / radius", font=dict(size=12)), row=len(pick), col=3)
    fig.update_annotations(font_size=13)
    fig.update_layout(height=700, margin=dict(t=34, b=76, l=58, r=10), font=FONT, plot_bgcolor="white", paper_bgcolor="white",
                      legend=dict(orientation="h", x=0.62, y=-0.09, yanchor="top"))
    return fig


def page() -> None:
    cfg = sh.config()
    c = st.columns([1.3, 1.6, 2], vertical_alignment="bottom")
    views = ["Side by side", "Gas flow", "As in the journal (3D)", "Layers", "Burden and liquid"]
    view = c[0].radio("Show", views, horizontal=True, key="val15_view", help="Layers and Burden and liquid each need the setting that calculates them.")
    setting = c[1].selectbox("Settings", list(cfg["settings"]), format_func=lambda k: cfg["settings"][k]["label"], key="val15_set", help=(
        "**Settings of this journal**: heat transfer and gas flow through layers as printed there; coke gasification by its rate "
        "equation; heat for melting the ore.\n\n**Every layer calculated**: the same, but each ore layer and each coke layer has its own cells. "
        "The journal itself does not do this: it calculates with an average of the layers.\n\n**Burden flow and liquid**: ore and coke flow to "
        "the raceway around the deadman, liquid iron and slag drip down with their own temperature. Only the ore loses heat exchange when it melts, the coke does not. One value is fitted to "
        "this journal: the heat exchange of the liquid.\n\n**Current settings of the simulator**: the equations of Muchi (1967)."))
    f, qs, err = run(setting)
    if not f.meta["converged"]:
        st.error("The model run did not finish normally, so this comparison is not valid.")
    left, right = st.columns([2.3, 1], gap="medium")
    with left:
        if view == "Side by side":
            st.plotly_chart(maps(f, qs), width="stretch", theme=None, config=CONFIG, key="val15_maps")
        elif view == "Gas flow":
            st.plotly_chart(gas_figure(f), width="stretch", theme=None, config=CONFIG, key="val15_gas")
            e = sh.gas_speed_error(f)
            st.caption(f"Typical difference {e['rmse']:.1f} m/s ({e['pct_range']:.0f} % of the journal's range), above the cohesive zone {e['rmse_shaft']:.1f} m/s. White lines: "
                       "calculated gas streamlines." + ("" if setting == "flow" else " The setting \"burden flow and liquid\" agrees best."),
                       help="Read from the colours of nine slices. The journal shows the speed between the particles: its colours carry its own gas volume at a void of "
                            f"{e['void']:.2f}. Nothing was fitted to the gas speed.")
        elif view == "Layers":
            if "ore_layer" not in f.data:
                st.info("Choose the setting \"every layer calculated\" to see the layers.")
            else:
                st.plotly_chart(lf.figure(f), width="stretch", theme=None, config=CONFIG, key="val15_layers")
                ratio = lf.window_ratio(f)
                st.caption(("" if ratio is None else f"In the cohesive zone {ratio:.0f} times more gas flows sideways through the coke layers than through "
                            "the soft ore layers (coke windows). ") + "Strokes: direction of the gas, the dot is where it comes from.",
                           help="Layer thickness: one ore + coke pair of 0.82 m at the stock line, counted from Fig. 6(d) of the journal. The layers "
                                "are shown at one moment; at other moments the errors change by at most 0.3 points.")
        elif view == "Burden and liquid":
            if "liquid" not in f.data:
                st.info("Choose the setting \"burden flow and liquid\" to see this.")
            else:
                st.plotly_chart(bf.figure(f), width="stretch", theme=None, config=CONFIG, key="val15_flow")
                st.caption("Ore and coke slow down below the cohesive zone, because the molten ore leaves the burden, and turn towards the raceway.")
        else:
            k = st.segmented_control("Variable", list(VARS), default="Ts", required=True, key="val15_var", format_func=lambda v: VARS[v][0],
                                     label_visibility="collapsed")
            name, unit, sc, dec, lim, bands, no = VARS[k]
            st.plotly_chart(f3.figure(f, name, unit, qs[k] * sc, lim, bands, dec, 700), width="stretch", theme=None, config=CONFIG, key="val15_3d")
            st.caption(f"This model, drawn like Fig. {no} of the journal with the same colour limits. Drag to turn. Grey surfaces: start (1473 K) and end "
                       "(1673 K) of the cohesive zone.")
    with right:
        st.dataframe(pd.DataFrame([{"Variable": VARS[e["variable"]][0], "Error %": e["pct_range"],
                                    "Typical error": f"{e['rmse'] * VARS[e['variable']][2]:.{VARS[e['variable']][3]}f} {VARS[e['variable']][1]}",
                                    "Points": e["n"]} for e in sorted(err, key=lambda e: list(VARS).index(e["variable"]))]),
                     hide_index=True, width="stretch", column_config={"Error %": st.column_config.NumberColumn(format="%.1f")})
        st.caption("**Error %**: typical difference from the journal, relative to the range of its values.",
                   help="Not relative to the mean as on the other tabs: large parts of these maps are zero. The coke gasification constant and the "
                        "heat of fusion are not printed in the journal and come from two other papers. " + ("The heat exchange of the liquid is fitted (x 0.0005)." if setting == "flow" else "Nothing is fitted."))
        tg, chk = f.meta["top_gas"], sh.journal_checks()
        st.dataframe(pd.DataFrame([
            {"Whole furnace": "Gas utilisation at the top, by volume %", "Journal": f"{100 * chk['mass']['eta_volume_top']:.0f}",
             "Model": f"{100 * tg['y'] / (tg['x'] + tg['y']):.0f}"}]), hide_index=True, width="stretch")
        st.caption("The journal prints 57 %.", help="Its CO map and its utilisation map only agree with each other (constant carbon in the gas "
                   "of the upper shaft) when 57 % is a ratio of masses. By volume that is about 47 %.")
        pts = sh.field_points()
        out = [dict(variable=k, r_over_R=a, depth_m=b, journal=v, model=m) for k, p in pts.items()
               for (a, b, v), m in zip(p, sh.at(f, qs[k], p[:, 0], p[:, 1])) if b <= f.z[-1]]
        st.download_button("Download the comparison (CSV)", pd.DataFrame(out).to_csv(index=False).encode(), "validation_2015.csv", key="val15_dl")
    st.caption("Data: Shen, Guo, Chew, Austin & Yu (2015), Metall. Mater. Trans. B 46, 432, Figs. 13-17, read from the colours. The journal's "
               "figures show the result of the authors' own 3D calculation, not measurements in the furnace.")
