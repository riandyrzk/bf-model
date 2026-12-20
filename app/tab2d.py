"""Streamlit tab for the 2D axisymmetric model."""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

from bfmodel import load_case, simulate2d
from bfmodel.validation import compare

MAPS = [("T", "Gas T [K]", "Inferno", 1.0), ("t", "Solid t [K]", "Inferno", 1.0),
        ("fs", "Reduction f_s", "Viridis", 1.0), ("x", "CO x", "Cividis", 1.0),
        ("y", "CO2 y", "Cividis", 1.0), ("G", "Gas flux |G| [kg/m2 hr]", "Magma", 1.0),
        ("p", "Pressure [kg/cm2]", "Plasma", 1e-4), ("melted", "Melted share", "Greys", 1.0)]


@st.cache_data(show_spinner="Solving the 2D model (about 10-30 s)...")
def run2d(furnace, overrides_repr, kin_repr, settings_repr):
    f = simulate2d(furnace, json.loads(overrides_repr), json.loads(kin_repr), json.loads(settings_repr))
    return f


def regular_grid(f, key, scale, n=121):
    """Values on a regular (x, z) grid in metres over the whole section, NaN outside the furnace."""
    Rmax = float(np.max(f.R))
    xs = np.linspace(-Rmax, Rmax, n)
    vals = np.full((len(f.z), n), np.nan)
    for i, R in enumerate(f.R):
        xi = np.abs(xs) / R
        inside = xi <= 1.0
        vals[i, inside] = np.interp(xi[inside], f.xi, f[key][i] * scale)
    return xs, vals


def render(furnace, overrides, kin_over, paper_prof=None):
    case, _ = load_case(furnace)
    m2 = case.get("model2d", {}) or {}
    st.markdown(
        "**2D axisymmetric model (r, z).** Same reactions and heat transfer as the 1D model, but the gas "
        "finds its own path through the burden (Ergun law in r and z), the wall loses heat only at the "
        "outer ring, and the ore/coke ratio can change with radius. Gas enters at tuyere level with the "
        "blast composition and 2200 K; solids enter at the stock line. The top gas temperature is a "
        "result, not a target. The sidebar values (blast, solids flow, bed) are used here as well.")
    c = st.columns(4)
    nr = c[0].select_slider("Radial columns", [4, 6, 8, 12, 16], value=int(m2.get("nr", 8)))
    dz = c[1].select_slider("Row height dz [m]", [0.4, 0.2, 0.1], value=float(m2.get("dz", 0.2)))
    tsl = c[2].slider("Solution-loss start t [K]", 1150.0, 1400.0, float(m2.get("t_solution_loss", 1273.0)), 5.0,
                      help="Above this solid temperature coke gasifies all CO2 and H2O at once (assumed).")
    kse = c[3].slider("Burden radial conductivity [kcal/m hr K]", 0.0, 30.0, float(m2.get("k_solid_eff", 5.0)), 0.5)
    st.markdown("**Burden distribution**: ore share relative to the furnace average at the centre, half radius "
                "and wall (the total ore charged stays the same; coke fills the rest).")
    c = st.columns(3)
    o_c = c[0].slider("Ore share at centre", 0.2, 1.5, 1.0, 0.05)
    o_m = c[1].slider("Ore share at r/R = 0.5", 0.2, 1.5, 1.0, 0.05)
    o_w = c[2].slider("Ore share at wall", 0.2, 1.5, 1.0, 0.05)
    if not st.toggle("Compute the 2D model (about 10-30 s; recomputed when a slider changes)", value=False,
                     key="run2d"):
        st.info("Switch on to compute. Results are cached, so returning to a setting is instant.")
        return
    settings = dict(nr=nr, dz=dz, t_solution_loss=tsl, k_solid_eff=kse,
                    ore_profile={"r": [0.0, 0.5, 1.0], "rel": [o_c, o_m, o_w]})
    try:
        f = run2d(furnace, json.dumps(overrides, sort_keys=True), json.dumps(kin_over, sort_keys=True),
                  json.dumps(settings, sort_keys=True))
    except Exception as exc:  # noqa: BLE001
        st.error(f"2D model failed: {exc}")
        return
    st.session_state["last2d"] = {"furnace": furnace, "top_gas": dict(f.meta["top_gas"])}
    m, tg = f.meta, f.meta["top_gas"]
    if not m["converged"]:
        st.warning(f"Not converged after {m['iterations']} iterations; results are approximate.")
    c = st.columns(6)
    c[0].metric("Top gas T0 (mean)", f"{tg['T']:.0f} K")
    c[1].metric("Top CO / CO2", f"{tg['x']:.3f} / {tg['y']:.3f}")
    c[2].metric("Top gas flow", f"{tg['F'] / 1e3:.0f}k Nm3/hr")
    c[3].metric("Pressure at tuyeres", f"{m['p_bottom'] * 1e-4:.2f} kg/cm2")
    c[4].metric("Mean f_s at tuyeres", f"{f.mean('fs')[-1]:.3f}")
    c[5].metric("Iterations / time", f"{m['iterations']} / {m['seconds']:.0f} s")

    pick = st.multiselect("Maps", [k for k, *_ in MAPS], default=["T", "fs", "y", "G"],
                          format_func=lambda k: dict((a, b) for a, b, *_ in MAPS)[k])
    if pick:
        spec = {k: (t, cs, s) for k, t, cs, s in MAPS}
        fig = make_subplots(rows=1, cols=len(pick), subplot_titles=[spec[k][0] for k in pick],
                            horizontal_spacing=0.06, shared_yaxes=True)
        for j, k in enumerate(pick, start=1):
            xs, v = regular_grid(f, k, spec[k][2])
            fig.add_trace(go.Heatmap(x=xs, y=f.z, z=v, colorscale=spec[k][1], showscale=True,
                                     colorbar=dict(x=j / len(pick) - 0.02, len=0.9, thickness=10),
                                     hovertemplate="r %{x:.2f} m<br>z %{y:.2f} m<br>%{z:.4g}<extra></extra>"),
                          row=1, col=j)
            fig.add_trace(go.Scatter(x=np.r_[f.R, -f.R[::-1]], y=np.r_[f.z, f.z[::-1]], mode="lines",
                                     line=dict(color="black", width=1), showlegend=False, hoverinfo="skip"),
                          row=1, col=j)
            fig.update_xaxes(title_text="r [m]", row=1, col=j)
        fig.update_yaxes(autorange="reversed", title_text="z below stock line [m]", row=1, col=1)
        fig.update_layout(height=700, margin=dict(t=50, l=60, r=20))
        st.plotly_chart(fig, width="stretch", key="maps2d")

    c1, c2 = st.columns(2)
    with c1:
        var = st.selectbox("Radial profile of", ["T", "t", "fs", "x", "y", "G", "fl"], index=0)
        fig = go.Figure()
        for zz in np.linspace(0.15, 0.95, 5) * f.z[-1]:
            i = int(np.argmin(abs(f.z - zz)))
            fig.add_trace(go.Scatter(x=f.xi, y=f[var][i], mode="lines+markers", name=f"z = {f.z[i]:.1f} m"))
        fig.update_layout(xaxis_title="r / R", yaxis_title=var, height=420, margin=dict(t=30))
        st.plotly_chart(fig, width="stretch", key="radial2d")
    with c2:
        mean = f.mean_profile()
        fig = go.Figure()
        for k, col in (("T", "#d62728"), ("t", "#1f77b4")):
            fig.add_trace(go.Scatter(x=mean[k], y=mean.z, name=f"{k} 2D mean", line=dict(color=col)))
            if paper_prof is not None:
                fig.add_trace(go.Scatter(x=paper_prof[k], y=paper_prof["z"], name=f"{k} 1D",
                                         line=dict(color=col, dash="dash", width=1)))
        fig.update_yaxes(autorange="reversed", title_text="z [m]")
        fig.update_layout(xaxis_title="K", height=420, margin=dict(t=30))
        st.plotly_chart(fig, width="stretch", key="mean2d")
    rows = compare(f.mean_profile(), furnace)
    if rows:
        st.markdown("Cross-section means against points read from the paper's figure (the paper is 1D):")
        st.dataframe(pd.DataFrame([{k: r[k] for k in ("variable", "n", "mae", "max_abs")} for r in rows]),
                     hide_index=True)
    df = f.to_frame()
    st.download_button("Download 2D field CSV (one row per cell)", df.to_csv(index=False).encode(),
                       f"field_{furnace}_2d.csv")
