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
from bfmodel.zones2d import T_SOFT, ZONE_COLORS, ZONE_NAMES, boundary_depth, classify, zones

MAPS = [("T", "Gas T [K]", "Inferno", 1.0), ("t", "Solid t [K]", "Inferno", 1.0),
        ("fs", "Reduction f_s", "Viridis", 1.0), ("x", "CO x", "Cividis", 1.0),
        ("y", "CO2 y", "Cividis", 1.0), ("G", "Gas flux |G| [kg/m2 hr]", "Magma", 1.0),
        ("p", "Pressure [kg/cm2]", "Plasma", 1e-4), ("melted", "Melted share", "Greys", 1.0)]


@st.cache_data(show_spinner="Solving the 2D model (about 2-10 s)...")
def run2d(furnace, overrides_repr, kin_repr, settings_repr, _init=None):
    """_init: earlier result to start from (warm start; not part of the cache key)."""
    args = (furnace, json.loads(overrides_repr), json.loads(kin_repr), json.loads(settings_repr))
    f = simulate2d(*args, init=_init)
    if _init is not None and not f.meta["converged"]:
        f = simulate2d(*args)                       # warm start failed: start again from the 1D solution
    return f


def regular_grid(f, key, scale, n=121):
    """Values on a regular (x, z) grid in metres over the whole section, NaN outside the furnace.
    key: a field name or an (nz, nr) array."""
    arr = f[key] if isinstance(key, str) else key
    Rmax = float(np.max(f.R))
    xs = np.linspace(-Rmax, Rmax, n)
    vals = np.full((len(f.z), n), np.nan)
    for i, R in enumerate(f.R):
        xi = np.abs(xs) / R
        inside = xi <= 1.0
        vals[i, inside] = np.interp(xi[inside], f.xi, arr[i] * scale)
    return xs, vals




def zones_section(f):
    """Cohesive zone, direct and indirect reduction zones of a 2D solution."""
    st.markdown("### Zones: indirect reduction, direct reduction, cohesive zone")
    t_melt = float(f.meta.get("t_melt", 1673.0))
    c = st.columns(2)
    t_soft = c[0].slider("Softening start (top of cohesive zone) [K]", 1300.0, 1600.0, T_SOFT, 5.0,
                         help="1473 K: Dong, Yu, Chew et al., Metall. Mater. Trans. B 41 (2010) 330 and Yu, Li, "
                              "Xu, Shen, Powder Technol. 407 (2022) 117646 (cohesive zone = solid 1473-1673 K). "
                              "For your own burden use its softening-melting test.")
    t_melt = c[1].slider("Melting (bottom of cohesive zone) [K]", 1500.0, 1800.0, t_melt, 5.0,
                         help="1673 K: Dong et al. (2010), Yu et al. (2022); also Muchi's (1967) melting point. "
                              "The model's own switch R1 -> R3 stays at the sidebar melting temperature.")
    zz = zones(f, t_soft=t_soft, t_melt=t_melt)
    m = st.columns(6)
    m[0].metric("Degree of direct reduction rd", f"{zz['rd']:.2f}",
                help="Share of the ore oxygen removed by carbon (R3, and R1/R5 whose CO2/H2O is regasified "
                     "by coke via R2/R6) over all oxygen removed.")
    vs = zz["volume_share"]
    for col, (lab, v) in zip(m[1:], [("Lumpy: indirect reduction", vs[ZONE_NAMES[0]]),
                                     ("Lumpy: mixed", vs[ZONE_NAMES[1]]),
                                     ("Lumpy: direct reduction", vs[ZONE_NAMES[2]]),
                                     ("Cohesive zone (3 layers)", zz["volume_share_cohesive"]),
                                     ("Dripping zone", vs[ZONE_NAMES[6]])]):
        col.metric(lab, f"{100 * v:.0f} % of volume")

    # maps: zone classes from the interpolated solid temperature, rates, with the cohesive-zone boundaries
    xs, tt = regular_grid(f, "t", 1.0)
    code = classify(tt, zz["t_mix"], zz["t_direct"], t_soft, t_melt)
    _, ind = regular_grid(f, zz["indirect"], 1.0)
    _, dr = regular_grid(f, zz["direct"], 1.0)
    fig = make_subplots(rows=1, cols=3, shared_yaxes=True, horizontal_spacing=0.06,
                        subplot_titles=["Zones", "Indirect reduction (gas) [kgmol O/m3 hr]",
                                        "Direct reduction (carbon) [kgmol O/m3 hr]"])
    cs = []
    for k, col in enumerate(ZONE_COLORS):
        cs += [[k / len(ZONE_COLORS), col], [(k + 1) / len(ZONE_COLORS), col]]
    fig.add_trace(go.Heatmap(x=xs, y=f.z, z=code, zmin=-0.5, zmax=len(ZONE_COLORS) - 0.5, colorscale=cs, showscale=False,
                             customdata=np.vectorize(lambda v: "" if np.isnan(v) else ZONE_NAMES[int(v)])(code),
                             hovertemplate="r %{x:.2f} m<br>z %{y:.2f} m<br>%{customdata}<extra></extra>"), 1, 1)
    vmax = float(np.nanpercentile(np.r_[ind[~np.isnan(ind)], dr[~np.isnan(dr)]], 99)) or None
    for j, v in ((2, ind), (3, dr)):
        fig.add_trace(go.Heatmap(x=xs, y=f.z, z=v, zmin=0, zmax=vmax, colorscale="YlOrRd",
                                 showscale=(j == 3), colorbar=dict(thickness=10, len=0.9),
                                 hovertemplate="r %{x:.2f} m<br>z %{y:.2f} m<br>%{z:.3g}<extra></extra>"), 1, j)
    r_col = f.xi[None, :] * f.R[:, None]
    for temp, name, dash in ((t_soft, f"cohesive zone top ({t_soft:.0f} K)", "dash"),
                             (t_melt, f"cohesive zone bottom ({t_melt:.0f} K)", "solid"),
                             (zz["t_mix"], f"mixed zone starts ({zz['t_mix']:.0f} K)", "dot"),
                             (zz["t_direct"], f"mixed zone ends ({zz['t_direct']:.0f} K)", "dashdot")):
        zb = boundary_depth(f, temp)
        rb = np.array([np.interp(z, f.z, r_col[:, j]) if np.isfinite(z) else np.nan for j, z in enumerate(zb)])
        xline, yline = np.r_[-rb[::-1], rb], np.r_[zb[::-1], zb]
        for j in (1, 2, 3):
            fig.add_trace(go.Scatter(x=xline, y=yline, mode="lines", name=name, legendgroup=name,
                                     showlegend=(j == 1), line=dict(color="black", width=2, dash=dash)), 1, j)
    for k, nm in enumerate(ZONE_NAMES):
        fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", name=nm,
                                 marker=dict(size=12, color=ZONE_COLORS[k], symbol="square")), 1, 1)
    for j in (1, 2, 3):
        fig.add_trace(go.Scatter(x=np.r_[f.R, -f.R[::-1]], y=np.r_[f.z, f.z[::-1]], mode="lines",
                                 line=dict(color="grey", width=1), showlegend=False, hoverinfo="skip"), 1, j)
        fig.update_xaxes(title_text="r [m]", row=1, col=j)
    fig.update_yaxes(autorange="reversed", title_text="z below stock line [m]", row=1, col=1)
    fig.update_layout(height=720, margin=dict(t=50, l=60, r=20), legend=dict(orientation="h", y=-0.12))
    st.plotly_chart(fig, width="stretch", key="zones2d")
    st.caption("Zones follow the solid temperature t. Indirect reduction by CO/H2; mixed zone where carbon removes "
               "10 to 90 % of the oxygen (coke regasifies part of the CO2/H2O); direct reduction above it (net FeO + C -> Fe + CO) "
               "and by molten FeO + coke (R3) in the dripping zone. Cohesive zone: 1473-1673 K, split by the normalised "
               "shrinkage Sh* = (t - 1473)/(1673 - 1473) into softening (Sh* <= 0.5), softening + melting "
               "(0.5-0.7) and molten (0.7-1.0), the layered-CZ method of Dong et al. (2010). The model has no "
               "softening physics: the CZ is shown from temperature only (no layer structure or extra pressure "
               "drop). Its shape follows the burden distribution: less ore at the centre gives the inverted-V shape.")
    with st.expander("Sources for the cohesive zone"):
        st.markdown(
            "- **Dong, X., Yu, A., Chew, S., et al.** (2010). Modeling of blast furnace with layered cohesive "
            "zone. *Metall. Mater. Trans. B* 41, 330-349. "
            "[doi:10.1007/s11663-009-9327-y](https://doi.org/10.1007/s11663-009-9327-y): CZ = 1473-1673 K; "
            "shrinkage limits 0.5 and 0.7 for the three layers.\n"
            "- **Yu, X., Li, Y., Xu, H., Shen, Y.** (2022). Effects of shaft angle on the performance of an "
            "ironmaking blast furnace: a CFD study. *Powder Technol.* 407, 117646 "
            "([doi:10.1016/j.powtec.2022.117646](https://doi.org/10.1016/j.powtec.2022.117646)): CZ labelled by "
            "solid 1473-1673 K.\n"
            "- **Muchi, I.** (1967). *Trans. ISIJ* 7, 223: ore melting at 1673 K (this model).\n"
            "- For comparison, dissected furnaces show that the real range depends on the burden: **Fan, X., Jiao, K., "
            "Zhang, J., Wang, R.** (2021), *ISIJ Int.* 61, 1758-1767 "
            "([doi:10.2355/isijinternational.ISIJINT-2020-693](https://doi.org/10.2355/isijinternational.ISIJINT-2020-693)) "
            "report softening at about 1373 K, melting 1473-1523 K and dripping about 1723 K in one furnace. "
            "For an Indonesian burden, set both sliders from its softening-melting (high-temperature) test.")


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
    c = st.columns(2)
    use_rw = c[0].checkbox("Raceway: gas enters only near the wall at tuyere level", value=False,
                           help="Off = gas enters over the whole cross-section (Muchi's model, used for the "
                                "validation). On = gas enters through the annulus of the raceway depth.")
    rw = c[1].slider("Raceway depth [m]", 0.5, 2.5, 1.35, 0.05, disabled=not use_rw,
                     help="1.35 m measured (1.05-1.65 m) with a blowpipe antenna at Baosteel No. 3 BF: "
                          "Wei & Chen, ISIJ Int. 55 (2015) 586-591. Model values 1.66-1.69 m for a 2500 m3 BF: "
                          "Tang et al., ISIJ Int. 62 (2022) 477-486.")
    if not st.toggle("Compute the 2D model (about 2-10 s; recomputed when a slider changes)", value=False,
                     key="run2d"):
        st.info("Switch on to compute. Results are cached, so returning to a setting is instant.")
        return
    c = st.columns(2)
    lay = c[0].checkbox("Ore and coke layers with their own void (Dong et al. 2010)", value=False,
                        help="Ore layer void 0.403(100 d_ore)^0.14, coke layer 0.153 log10(d_coke) + 0.724 "
                             "(Dong, Yu, Chew, Zulli, Metall. Mater. Trans. B 41 (2010) 330, Table V). Layers in "
                             "series for vertical flow, in parallel for radial flow. With a uniform burden the "
                             "result is unchanged (calibrated void 0.30 kept); it matters when the ore share "
                             "changes with radius.")
    czs = c[1].checkbox("Cohesive-zone softening (experimental)", value=False, disabled=not lay,
                        help="Ore layers in the cohesive zone lose void (to 20 %) and size (to 40 %) as in "
                             "Dong et al. (2010); molten ore leaves coke only. Strong feedback: may not converge "
                             "and raises the tuyere pressure well above the paper's (6.3 vs 2.96 kg/cm2 for A).")
    warm = st.checkbox("Warm start: begin from the previous 2D result (faster when moving a slider)", value=True,
                       help="Starts the iteration from the last 2D result of this furnace on the same grid "
                            "instead of from the 1D solution. It converges to the same solution within the "
                            "iteration tolerance: top gas within about 0.1 K, single cells within a few K. "
                            "Switch off for the reference result (always from the 1D solution).")
    settings = dict(nr=nr, dz=dz, t_solution_loss=tsl, k_solid_eff=kse,
                    layered_voids=lay, cz_softening=bool(lay and czs),
                    ore_profile={"r": [0.0, 0.5, 1.0], "rel": [o_c, o_m, o_w]},
                    raceway_depth=rw if use_rw else None)
    try:
        prev = st.session_state.get("last2d_field") if warm else None
        if prev is not None and (prev.meta.get("name") != case.get("name") or prev["T"].shape[1] != nr
                                 or abs(prev.meta.get("dz", 0) - dz) > 0.05 * dz):
            prev = None
        f = run2d(furnace, json.dumps(overrides, sort_keys=True), json.dumps(kin_over, sort_keys=True),
                  json.dumps(dict(settings, warm=bool(warm)), sort_keys=True), _init=prev)
    except Exception as exc:  # noqa: BLE001
        st.error(f"2D model failed: {exc}")
        return
    st.session_state["layers2d"] = {"key": (furnace, json.dumps(overrides, sort_keys=True),
                                            json.dumps(kin_over, sort_keys=True)), "field": f}
    st.session_state["last2d"] = {"furnace": furnace, "top_gas": dict(f.meta["top_gas"])}
    if f.meta["converged"]:
        st.session_state["last2d_field"] = f
    m, tg = f.meta, f.meta["top_gas"]
    if not m["converged"]:
        st.warning(f"Not converged after {m['iterations']} iterations; results are approximate.")
    c = st.columns(6)
    c[0].metric("Top gas T0 (mean)", f"{tg['T']:.0f} K")
    c[1].metric("Top CO / CO2", f"{tg['x']:.3f} / {tg['y']:.3f}")
    c[2].metric("Top gas flow", f"{tg['F'] / 1e3:.0f}k Nm3/hr")
    c[3].metric("Pressure at tuyeres", f"{m['p_bottom'] * 1e-4:.2f} kg/cm2")
    c[4].metric("Mean f_s at tuyeres", f"{f.mean('fs')[-1]:.3f}")
    c[5].metric("Iterations / time", f"{m['iterations']} / {m['seconds']:.1f} s",
                help="Warm start" if m.get("warm_start") else "Started from the 1D solution")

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

    zones_section(f)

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
