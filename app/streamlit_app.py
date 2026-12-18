"""Interactive 1D blast furnace model (Muchi 1967).

Run from the project folder:
    streamlit run app/streamlit_app.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from bfmodel import available_furnaces, load_case, simulate  # noqa: E402
from bfmodel.validation import compare, load_paper_points  # noqa: E402

st.set_page_config(page_title="Blast furnace 1D/2D model (Muchi 1967)", layout="wide")

# ----------------------------------------------------------------------------- sidebar
st.sidebar.title("Inputs")
furnace = st.sidebar.selectbox("Furnace data file", available_furnaces(), index=0,
                               help="data/furnace_<name>.yaml")
base, kin = load_case(furnace)
op, top, asu, bu, opt = base["operation"], base["top"], base["assumed"], base["burden"], base["options"]

closure = st.sidebar.radio(
    "Top boundary closure", ["shoot_T0", "fixed_T0"],
    index=0 if opt.get("closure", "shoot_T0") == "shoot_T0" else 1,
    format_func=lambda c: {"shoot_T0": "Shoot T0 to hit tuyere gas T",
                           "fixed_T0": "Fixed T0 (integrate from top)"}[c])

with st.sidebar.expander("Operation", expanded=True):
    Fb = st.slider("Blast volume Fb [Nm3/min]", 2000.0, 4000.0, float(op["Fb"]), 10.0)
    Fs = st.slider("Solids flow Fs [m3(bed)/hr]", 150.0, 400.0, float(op["Fs"]), 1.0)
    T_tuy = st.slider("Gas T at tuyere level (target) [K]", 1800.0, 2600.0, float(op["T_tuyere_gas"]), 10.0)
    T0 = st.slider("Top gas T0 [K] (fixed mode)", 400.0, 900.0, float(top["T0"]), 0.5,
                   disabled=closure != "fixed_T0")
    t0 = st.slider("Top solid t0 [K]", 300.0, 700.0, float(top["t0"]), 1.0)
    p0 = st.slider("Top pressure [kg/cm2 g]", 0.0, 2.0, float(top["p0_gauge"]), 0.01)

with st.sidebar.expander("Top gas composition"):
    x0 = st.slider("CO  x0", 0.10, 0.40, float(top["x0"]), 0.001)
    y0 = st.slider("CO2 y0", 0.05, 0.30, float(top["y0"]), 0.001)
    w0 = st.slider("H2  w0", 0.0, 0.12, float(top["w0"]), 0.001)

with st.sidebar.expander("Burden and bed"):
    void = st.slider("Bed void fraction", 0.25, 0.55, float(asu["void"]), 0.01)
    dp = st.slider("Mean particle diameter dp [cm]", 1.0, 5.0, float(bu["dp"]) * 100, 0.01) / 100
    N_ore = st.slider("Ore particles N [1/m3 bed]", 1e4, 2e5, float(bu["N_ore"]), 1e3)
    eps_p = st.slider("Ore porosity", 0.05, 0.50, float(asu["eps_p_ore"]), 0.01)
    rho_c = st.slider("Coke apparent density [kg/m3]", 800.0, 1200.0, float(asu["rho_coke"]), 10.0)

with st.sidebar.expander("Kinetics and options"):
    k2_mult = st.select_slider("k2 multiplier (solution loss)",
                               options=[1e-2, 1e-1, 1.0, 1e1, 1e2, 1e4, 1e6, 1e8, 1e10],
                               value=float(kin["R2"]["k2"].get("multiplier", 1.0)))
    n_hi = st.selectbox(
        "CO diffusivity exponent above 848 K (Eq. 12)", [1.78, 2.0],
        index=0 if float(kin["R1"]["D_CO"]["n_high"]) == 1.78 else 1,
        help="1.78 (default) = same law as Eq. 8 below 848 K; brings shaft temperatures close to Figs. 6-7. "
             "2.0 = Eq. 12 as printed (D_CO = 2.592e-6 T^2), likely a misprint.")
    t_melt = st.slider("Melting temperature of ore [K]", 1500.0, 1800.0, float(opt["t_melt"]), 1.0)
    shift_mode = st.selectbox("Water-gas shift (R7)", ["consistent", "paper"],
                              index=0 if opt.get("shift_mode") == "consistent" else 1)
    p_conc = st.checkbox("Use actual pressure in gas concentrations", bool(opt.get("pressure_in_concentration")))
    wus = st.checkbox("Below 848 K: Fe3O4 -> Fe heat (wustite unstable)", bool(opt.get("wustite_unstable_heat", False)))
    plateau = st.checkbox("Hold t at melting point for heat of fusion", bool(opt.get("latent_heat_plateau")))
    dz = st.select_slider("Step dz [m]", options=[0.1, 0.05, 0.02, 0.01], value=0.05)

show_paper = st.sidebar.checkbox("Overlay points read from the paper's figure", True)

overrides = {
    "operation": {"Fb": Fb, "Fs": Fs, "T_tuyere_gas": T_tuy},
    "top": {"T0": T0, "t0": t0, "p0_gauge": p0, "x0": x0, "y0": y0, "w0": w0},
    "assumed": {"void": void, "eps_p_ore": eps_p, "rho_coke": rho_c},
    "burden": {"dp": dp, "N_ore": N_ore},
    "options": {"t_melt": t_melt, "shift_mode": shift_mode, "pressure_in_concentration": p_conc,
                "wustite_unstable_heat": wus, "latent_heat_plateau": plateau},
}


@st.cache_data(show_spinner="Integrating the furnace...")
def _run(furnace, overrides_repr, kin_repr, closure, dz):
    import json
    prof = simulate(furnace, json.loads(overrides_repr),
                    json.loads(kin_repr), closure=closure, dz=dz)
    return prof.to_frame(), prof.meta


import json  # noqa: E402

kin_over = {"R2": {"k2": {"multiplier": k2_mult}}, "R1": {"D_CO": {"n_high": n_hi}}}
df, meta = _run(furnace, json.dumps(overrides, sort_keys=True), json.dumps(kin_over, sort_keys=True),
                closure, dz)

# ----------------------------------------------------------------------------- header
st.title(f"1D blast furnace model: {meta.get('name', furnace)}")
st.caption("After I. Muchi, *Mathematical Model of Blast Furnace*, Trans. ISIJ 7 (1967) 223. "
           "Steady state, stock line (z = 0) to tuyere level, 7 reactions, Runge-Kutta-Gill.")
if meta["status"] != "ok":
    st.warning(f"Integration {meta['status']}. Try the shooting closure or a different T0.")

H = meta["H"]
c = st.columns(6)
c[0].metric("Top gas T0 used", f"{meta['T0_used']:.1f} K")
c[1].metric("Gas T at tuyere", f"{df['T'].iloc[-1]:.0f} K")
c[2].metric("Final reduction fs", f"{df['fs'].iloc[-1]:.3f}")
c[3].metric("Limestone fl", f"{df['fl'].iloc[-1]:.3f}")
c[4].metric("Melting starts at", f"{meta['z_melt']:.1f} m" if meta.get("z_melt") is not None else "not reached")
c[5].metric("Pressure at tuyere", f"{df['p'].iloc[-1] / 1e4:.2f} kg/cm2 abs")

paper = load_paper_points(furnace) if show_paper else {}

COLORS = ["#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#8c564b", "#17becf"]


def panel(fig, col, names, labels, title, xtitle, scale=None):
    for i, (n, lab) in enumerate(zip(names, labels)):
        s = scale or 1.0
        fig.add_trace(go.Scatter(x=df[n] * s, y=df["z"], name=lab, mode="lines",
                                 line=dict(color=COLORS[i % len(COLORS)], width=2),
                                 legendgroup=title, legendgrouptitle_text=title,
                                 hovertemplate=f"{lab}: %{{x:.4g}}<br>z = %{{y:.2f}} m"),
                      row=1, col=col)
        if n in paper:
            zp, vp = paper[n]
            fig.add_trace(go.Scatter(x=vp * s, y=zp, name=f"{lab} (paper)", mode="markers",
                                     marker=dict(color=COLORS[i % len(COLORS)], symbol="circle-open", size=9),
                                     legendgroup=title, showlegend=True), row=1, col=col)
    fig.update_xaxes(title_text=xtitle, row=1, col=col)


def figure(panels, height=650):
    fig = make_subplots(rows=1, cols=len(panels), shared_yaxes=True,
                        subplot_titles=[p[2] for p in panels], horizontal_spacing=0.04)
    for i, p in enumerate(panels, start=1):
        panel(fig, i, *p)
    fig.update_yaxes(autorange="reversed", title_text="z below stock line [m]", row=1, col=1)
    for z_mark, txt in [(meta.get("z_melt"), "melting"), (H, "tuyere")]:
        if z_mark is not None:
            fig.add_hline(y=z_mark, line_dash="dot", line_color="grey", annotation_text=txt)
    fig.update_layout(height=height, legend=dict(groupclick="toggleitem"), margin=dict(t=60, l=60, r=20))
    return fig


fig_tab, *tabs = st.tabs([f"Figure {6 if furnace == 'A' else 7} view",
                "Temperatures and conversion", "Gas composition", "Reaction rates",
                "Pressure, density, flow", "Validation", "Reaction validation (R1-R7)", "Data",
                "2D model (r, z)"])

with fig_tab:
    import figure6
    st.markdown(f"All profiles in one plot, laid out like **Fig. {6 if furnace == 'A' else 7}** of Muchi (1967). "
                "Lines are this model (they follow the sliders); open circles are points read from the paper's "
                "figure. Each variable has its own scale below the plot, the gas density ρ on top.")
    names = {k: lab for k, _, lab, *_ in figure6.VARS}
    show = st.multiselect("Variables to show", list(names), default=figure6.DEFAULT_ON,
                          format_func=lambda k: names[k])
    st.plotly_chart(figure6.build(df, meta, paper, furnace, show), width="stretch", key="fig6")

with tabs[0]:
    st.plotly_chart(figure([
        (["T", "t"], ["Gas T", "Solid t"], "Temperature", "K"),
        (["fs", "fl"], ["Reduction fs", "Limestone fl"], "Conversion", "fraction"),
    ]), width="stretch")

with tabs[1]:
    st.plotly_chart(figure([
        (["x", "y", "N2"], ["CO x", "CO2 y", "N2"], "CO, CO2, N2", "mole fraction"),
        (["w", "v"], ["H2 w", "H2O v"], "H2, H2O", "mole fraction"),
    ]), width="stretch")

with tabs[2]:
    st.plotly_chart(figure([
        (["R1", "R2", "R3"], ["R1 CO reduction", "R2 solution loss", "R3 direct reduction"],
         "Carbon/iron reactions", "kgmol/m3 hr"),
        (["R4", "R5", "R6", "R7"], ["R4 limestone", "R5 H2 reduction", "R6 coke+steam", "R7 shift"],
         "Other reactions", "kgmol/m3 hr"),
    ]), width="stretch")

with tabs[3]:
    st.plotly_chart(figure([
        (["p"], ["p"], "Pressure", "kg/cm2 abs", 1e-4),
        (["rho_b"], ["rho_b"], "Bulk density", "kg/m3 bed"),
        (["rho"], ["rho"], "Gas density (std)", "kg/Nm3"),
        (["F"], ["F"], "Gas flow", "1e5 Nm3/hr", 1e-5),
    ], height=600), width="stretch")

with tabs[4]:
    from bfmodel.model1d import Profile
    prof = Profile({k: df[k].to_numpy() for k in df.columns}, meta)
    rows = compare(prof, furnace)
    if rows:
        st.markdown("Points read by eye from the paper's figure, compared with this run "
                    "(see `validation/` for the source files).")
        st.dataframe(pd.DataFrame([{k: r[k] for k in ("variable", "n", "mae", "max_abs")} for r in rows]),
                     hide_index=True)
        pts = [dict(variable=r["variable"], z=a, paper=b, model=c_) for r in rows for a, b, c_ in r["points"]]
        st.dataframe(pd.DataFrame(pts), hide_index=True)
    else:
        st.info("No digitised paper data for this furnace.")
    st.json({k: v for k, v in meta.items() if k != "shooting"} | {"shooting": meta.get("shooting")})

with tabs[5]:
    from bfmodel.model1d import Furnace1D
    from bfmodel.model1d import Profile as _P
    from bfmodel.reaction_checks import run_all

    st.markdown(
        "Each reaction is checked against whatever the paper offers. **Only R1 (Figs. 1-2) and R4 "
        "(Fig. 3) have laboratory data in the paper.** For R2, R3, R5 and R6 the paper gives constants "
        "only, so the check is the rate constant plus the in-furnace profile the reaction controls. "
        "R7 is an equilibrium, so the check is that the model holds K7. "
        "Profiles use the current sliders.")
    case_now, kin_now = load_case(furnace, overrides, kin_over)
    prof_now = _P({k: df[k].to_numpy() for k in df.columns}, meta)
    checks = run_all({furnace: prof_now}, kin_now, {furnace: Furnace1D(case_now, kin_now).env})

    summary = []
    for chk in checks:
        for m_ in chk.metrics:
            summary.append(dict(reaction=chk.key, check=m_["check"], points=m_["n"],
                                mean_abs_error=round(m_["mean_abs_error"], 4)))
        if not chk.metrics:
            summary.append(dict(reaction=chk.key, check="no paper data for this furnace", points=0,
                                mean_abs_error=None))
    with st.expander("Summary of all checks", expanded=False):
        st.dataframe(pd.DataFrame(summary), hide_index=True)

    pick = st.radio("Reaction", [c_.key for c_ in checks], horizontal=True)
    chk = next(c_ for c_ in checks if c_.key == pick)
    st.subheader(chk.title)
    st.markdown(f"**What the paper provides:** {chk.paper_data}")
    st.markdown(f"**Result:** {chk.verdict}")
    if chk.metrics:
        st.dataframe(pd.DataFrame(chk.metrics), hide_index=True)
    cols = st.columns(2)
    for i_, pan in enumerate(chk.panels):
        fig_ = go.Figure()
        from bfmodel.reaction_checks import color_index
        cidx = color_index(pan)
        for se in pan.series:
            col_ = COLORS[cidx[se.color_key] % len(COLORS)]
            if se.kind == "points":
                fig_.add_trace(go.Scatter(x=se.x, y=se.y, name=se.name, mode="markers",
                                          marker=dict(symbol="circle-open", size=9, color=col_)))
            else:
                fig_.add_trace(go.Scatter(x=se.x, y=se.y, name=se.name, mode="lines",
                                          line=dict(width=2, color=col_, dash="dash" if se.dash else "solid")))
        fig_.update_layout(title=pan.title, xaxis_title=pan.xlabel, yaxis_title=pan.ylabel, height=420,
                           margin=dict(t=50, l=60, r=10, b=40), legend=dict(font=dict(size=10)))
        if pan.logy:
            fig_.update_yaxes(type="log")
        if pan.invert_y:
            fig_.update_yaxes(autorange="reversed")
        cols[i_ % 2].plotly_chart(fig_, width="stretch", key=f"rc_{pick}_{i_}")

with tabs[6]:
    st.dataframe(df, hide_index=True, height=500)
    st.download_button("Download profile CSV", df.to_csv(index=False).encode(), f"profile_{furnace}.csv")

with tabs[7]:
    import tab2d
    tab2d.render(furnace, overrides, kin_over, df)
