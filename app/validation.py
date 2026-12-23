"""Page "Validation": the model against Muchi (1967), Yagi & Muchi (1970), Yagi, Takeda & Omori (1982) and
Shen et al. (2015), variable by variable."""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

import figure6
import shen2015view
from bfmodel import simulate, simulate2d
from bfmodel import yagi1970 as yg
from bfmodel import yagi1970b as yb
from bfmodel import yagi1982 as y82
from bfmodel.validation import assess, load_paper_points, validation_settings
from furnacefig import BLUE, FONT, GRID, ORANGE

st.markdown("""<style>.block-container, [data-testid="stMainBlockContainer"] {padding:3.6rem 1.6rem 1rem; max-width:none}</style>""",
            unsafe_allow_html=True)
CONFIG = {"displayModeBar": False}
VARS = {  # key: name, unit, scale, decimals
    "T": ("Gas temperature", "K", 1, 0), "t": ("Solid temperature", "K", 1, 0),
    "x": ("CO", "vol %", 100, 1), "y": ("CO2", "vol %", 100, 1), "w": ("H2", "vol %", 100, 2),
    "v": ("H2O", "vol %", 100, 2), "fs": ("Ore reduced", "%", 100, 1), "fl": ("Limestone decomposed", "%", 100, 1),
    "p": ("Pressure", "kg/cm²", 1e-4, 2), "rho_b": ("Bulk density", "kg/m³ bed", 1, 0),
    "rho": ("Gas density", "kg/Nm³", 1, 3), "F": ("Gas flow", "1000 Nm³/h", 1e-3, 1),
    "R1": ("R1 ore + CO", "kmol/m³h", 1, 2), "R2": ("R2 coke + CO2", "kmol/m³h", 1, 2), "R3": ("R3 molten ore + C", "kmol/m³h", 1, 2),
    "R4": ("R4 limestone", "kmol/m³h", 1, 3), "R5": ("R5 ore + H2", "kmol/m³h", 1, 2), "R6": ("R6 coke + H2O", "kmol/m³h", 1, 3)}
PANELS = [("T", "t"), ("x", "y"), ("w", "v"), ("fs", "fl"), ("p",), ("rho_b",), ("rho",), ("F",),
          ("R1",), ("R2",), ("R3",), ("R4",), ("R5", "R6")]
SHORT = {"T": "Gas temp.", "t": "Solid temp.", "fl": "Limestone",
         "R1": "R1", "R2": "R2", "R3": "R3", "R4": "R4", "R5": "R5", "R6": "R6"}


@st.cache_data(show_spinner="Running the model...")
def run(furnace: str, model: str, overrides: str, kinetics: str):
    if model == "2D":
        return simulate2d(furnace, json.loads(overrides), json.loads(kinetics)).mean_profile()
    return simulate(furnace, json.loads(overrides), json.loads(kinetics))


@st.cache_data(show_spinner="Running the model...")
def run_1970(case: str, closure: str):
    return yg.in_figure_units(yg.run_case(case, dz=0.04, closure=closure))


def panels_figure(prof, points: dict) -> go.Figure:
    shown = [[k for k in p if k in points and k in prof.data] for p in PANELS]
    shown = [p for p in shown if p]
    cols = 4
    rows = -(-len(shown) // cols)
    colour = lambda i: (BLUE, ORANGE)[i]      # noqa: E731
    titles = [" · ".join(f'<span style="color:{colour(i)}"><b>{SHORT.get(k, VARS[k][0])}</b></span>'
                         for i, k in enumerate(p)) + f" [{VARS[p[0]][1]}]" for p in shown]
    fig = make_subplots(rows=rows, cols=cols, shared_yaxes=True, subplot_titles=titles, horizontal_spacing=0.03,
                        vertical_spacing=0.26 / rows)
    for n, p in enumerate(shown):
        at = dict(row=n // cols + 1, col=n % cols + 1)
        for i, k in enumerate(p):
            name, unit, sc, dec = VARS[k]
            z, v = points[k]
            fig.add_trace(go.Scatter(x=prof[k] * sc, y=prof.z, mode="lines", line=dict(color=colour(i), width=2.2),
                                     hovertemplate=f"{name}, model: %{{x:.{dec}f}} {unit}<br>%{{y:.1f}} m<extra></extra>"), **at)
            fig.add_trace(go.Scatter(x=v * sc, y=z, mode="markers",
                                     marker=dict(symbol="circle-open", size=7, color=colour(i), line=dict(width=1.6)),
                                     hovertemplate=f"{name}, journal: %{{x:.{dec}f}} {unit}<br>%{{y:.1f}} m<extra></extra>"), **at)
    fig.update_xaxes(gridcolor=GRID, zeroline=False, nticks=6)
    fig.update_yaxes(gridcolor=GRID, zeroline=False, range=[float(prof.z[-1]) + 0.5, -0.5])
    fig.update_yaxes(title=dict(text="Depth below stock line [m]", font=dict(size=12)), col=1)
    fig.update_annotations(font_size=13)
    fig.update_layout(height=340 * rows, showlegend=False, margin=dict(t=34, b=30, l=50, r=10), font=FONT,
                      plot_bgcolor="white", paper_bgcolor="white")
    return fig


def comparison(prof, points: dict, furnace: str, two_d: bool = False, note: str = "") -> None:
    """Graphs on the left, error table on the right."""
    rows = sorted(assess(prof, furnace, points=points), key=lambda r: list(VARS).index(r["variable"]))
    left, right = st.columns([1.5, 1], gap="medium")
    with left:
        one, combined = st.tabs(["Each variable", "All in one plot (layout of the journal)"])
        with one:
            st.caption("Line: this model. Circles: read from the journal.")
            st.plotly_chart(panels_figure(prof, points), width="stretch", theme=None, config=CONFIG, key="val_panels")
        with combined:
            df = pd.DataFrame({k: np.asarray(v) for k, v in prof.data.items()})
            show = [k for k, *_ in figure6.VARS if k in points and k in df]
            st.plotly_chart(figure6.build(df, prof.meta, points, furnace, show, 820), width="stretch", key="val_all")
    with right:
        table = []
        for r in rows:
            name, unit, sc, dec = VARS[r["variable"]]
            table.append({"Variable": f"{name} [{unit}]", "Error %": round(r["nrmse"], 1),
                          "Typical error": f"{r['rmse'] * sc:.{dec}f}",
                          "Largest error": f"{r['max_abs'] * sc:.{dec}f} at {r['z_max']:.0f} m",
                          "% of range": round(r["nrmse_range"], 1), "Points": r["n"]})
        st.dataframe(pd.DataFrame(table), hide_index=True, width="stretch", height=35 * len(table) + 38, column_config={
            "Error %": st.column_config.NumberColumn(
                format="%.1f", help="Typical error (RMSE) divided by the mean of the journal's values."),
            "% of range": st.column_config.NumberColumn(
                format="%.1f", help="Typical error divided by the span of the journal's curve. Stricter for curves that hardly "
                                    "change, such as gas flow and H2.")})
        st.caption("**Error %**: typical difference from the journal, relative to its mean value.")
        if two_d:
            st.caption("Gas density and flow are not compared in 2D.")
        if note:
            st.caption(note)
        pts = pd.DataFrame([dict(variable=VARS[r["variable"]][0], unit=VARS[r["variable"]][1], depth_m=a,
                                 journal=b * VARS[r["variable"]][2], model=m * VARS[r["variable"]][2])
                            for r in rows for a, b, m in r["points"]])
        st.download_button("Download the comparison (CSV)", pts.to_csv(index=False).encode(), "validation.csv", key="val_dl")


def muchi_1967() -> None:
    cases = validation_settings()["cases"]
    c = st.columns([1.1, 1.7, 1.7], vertical_alignment="bottom")
    furnace = c[0].selectbox("Furnace", list(cases), format_func=lambda f: cases[f]["label"], key="val_furnace")
    model = c[1].radio("Model", ["1D", "2D"], horizontal=True, key="val_model",
                       format_func={"1D": "1D (same type as the journal)",
                                    "2D": "2D (used by the simulator), mean over the radius"}.get)
    case = cases[furnace]
    variants = [{"label": "Current model"}, *case.get("variants", [])]
    variant = c[2].selectbox("Settings", variants, format_func=lambda v: v["label"], key=f"val_set_{furnace}",
                             help="\n\n".join(["**Current model**: the settings of the simulator. " + case["note"],
                                               *(f"**{v['label']}**: {v['note']}" for v in variants[1:])]))
    over = {b: dict(v) for b, v in case["overrides"].items()}
    for block, v in variant.get("overrides", {}).items():
        over.setdefault(block, {}).update(v)
    prof = run(furnace, model, json.dumps(over), json.dumps(variant.get("kinetics", {})))
    if prof.meta.get("status", "ok") != "ok" or prof.meta.get("converged") is False:
        st.error("The model run did not finish normally, so this comparison is not valid.")
    comparison(prof, load_paper_points(furnace), furnace, model == "2D")
    st.caption(f"Data: Muchi (1967), {case['data']}, Trans. ISIJ 7, 223. The journal's figure shows the result of Muchi's own "
               "calculation, not measurements in the furnace. The void fraction (both furnaces) and the ore size (furnace A) were "
               "calibrated to these figures, so furnace A is not a fully independent check.")


def yagi_1970() -> None:
    cases = yg.cases()["page"]
    c = st.columns([1.1, 1.7, 1.7], vertical_alignment="bottom")
    case = c[0].selectbox("Furnace", list(cases["cases"]), format_func=lambda k: cases["cases"][k]["label"], key="val70_case")
    c[1].radio("Model", ["1D (same type as the journal)"], key="val70_model")
    closure = c[2].selectbox("Top gas temperature set to match", list(cases["closures"]), format_func=cases["closures"].get,
                             key="val70_closure", help=cases["note"])
    prof = run_1970(case, closure)
    if prof.meta["status"] != "ok":
        st.warning(f"The calculation stops at {prof.z[-1]:.1f} m, because the gas overheats below the melting level. "
                   "Only the part above is compared.")
    comparison(prof, yg.page_points(case), "1970", note=cases["rates"])
    st.caption(f"Data: Yagi & Muchi (1970), {cases['cases'][case]['data']}, Trans. ISIJ 10, 181. The journal's figures show the "
               "result of the authors' own calculation, not measurements in the furnace.")


@st.cache_data(show_spinner="Running the model...")
def run_productivity_profile(case: str, setting: str):
    return yb.profile(case, setting)


OUTPUT = {"Wp": ("Pig iron", "t/h"), "Cr": ("Carbon ratio", "kg C/t")}


def productivity_figure(setting: str) -> go.Figure:
    """One panel per figure and output; lines: stored model runs, circles: journal."""
    cfg, paper, model = yb.config(), yb.operation_points(), yb.model_curves(setting)
    figs = list(cfg["figures"].items())
    colour = lambda i: (BLUE, ORANGE)[i]      # noqa: E731
    titles = []
    for f, c in figs:
        names = [f'<span style="color:{colour(i)}">{cfg["series_labels"][s]}</span>' for i, s in enumerate(c["series"])]
        titles.append(f"<b>{c['name']}</b>" + (f"<br>{' · '.join(names)}" if len(names) > 1 else ""))
    fig = make_subplots(rows=4, cols=3, horizontal_spacing=0.06, vertical_spacing=0.085,
                        subplot_titles=titles[:3] + [""] * 3 + titles[3:] + [""] * 3)
    for n, (f, c) in enumerate(figs):
        for k, out in enumerate(OUTPUT):
            at = dict(row=2 * (n // 3) + k + 1, col=n % 3 + 1)
            name, unit = OUTPUT[out]
            for i, s in enumerate(c["series"]):
                for (x, v), who, style in ((model.get((f, s, out), ([], [])), "model", dict(mode="lines", line=dict(color=colour(i), width=2.2))),
                                           (paper[f, s, out], "journal", dict(mode="markers", marker=dict(
                                               symbol="circle-open", size=7, color=colour(i), line=dict(width=1.6))))):
                    fig.add_trace(go.Scatter(x=x, y=v, hovertemplate=f"{name}, {who}: %{{y:.0f}} {unit}<br>%{{x:.5g}} {c['unit']}<extra></extra>",
                                             **style), **at)
            if n % 3 == 0:
                fig.update_yaxes(title=dict(text=f"{name} [{unit}]", font=dict(size=12)), **at)
            if k:
                fig.update_xaxes(title=dict(text=f"{c['name'].split(' with')[0]} [{c['unit']}]", font=dict(size=12), standoff=4), **at)
    fig.update_xaxes(gridcolor=GRID, zeroline=False, nticks=6)
    fig.update_yaxes(gridcolor=GRID, zeroline=False, nticks=6)
    fig.update_annotations(font_size=13)
    fig.update_layout(height=900, showlegend=False, margin=dict(t=48, b=40, l=50, r=10), font=FONT,
                      plot_bgcolor="white", paper_bgcolor="white")
    return fig


def yagi_1970_productivity() -> None:
    cfg = yb.config()
    c = st.columns([1.3, 1.6, 1.6], vertical_alignment="bottom")
    view = c[0].radio("Compare", ["Productivity", "Along the furnace"], horizontal=True, key="val70b_view")
    setting = c[1].selectbox("Settings", list(cfg["settings"]), format_func=lambda s: cfg["settings"][s]["label"], key="val70b_set",
                             help="**Rate equations of this journal**: gas concentration and diffusivity depend on pressure, and coke "
                                  "gasification (R2) follows its rate equation.\n\n**Current settings of the simulator**: neither of these.")
    source = "The journal's figures show the result of the authors' own calculation, not measurements in the furnace."
    if view == "Productivity":
        left, right = st.columns([1.9, 1], gap="medium")
        with left:
            st.caption("Line: this model. Circles: read from the journal.")
            st.plotly_chart(productivity_figure(setting), width="stretch", theme=None, config=CONFIG, key="val70b_fig")
        with right:
            err = {(r["figure"], r["output"]): r for r in yb.errors(setting)}
            st.dataframe(pd.DataFrame([{"Varied": f["name"], "Pig iron, error %": err[k, "Wp"]["nrmse"],
                                        "Carbon ratio, error %": err[k, "Cr"]["nrmse"]} for k, f in cfg["figures"].items()]),
                         hide_index=True, width="stretch", column_config={
                             n: st.column_config.NumberColumn(format="%.1f") for n in ("Pig iron, error %", "Carbon ratio, error %")})
            st.caption("**Error %**: typical difference from the journal, relative to its mean value.",
                       help="The model gets only the blast, pressure and ore size. It finds the ore and coke rates for which the coke "
                            "covers the carbon used and the burden reaches the tuyeres as hot as in Muchi's 1967 operating point. "
                            "Nothing is fitted to this journal.")
            st.download_button("Download the runs (CSV)", yb.RESULTS.read_bytes(), "productivity.csv", key="val70b_dl")
        figs = "Figs. 3-7 and 9"
    else:
        case = c[2].selectbox("Operation", list(cfg["profiles"]), format_func=lambda k: cfg["profiles"][k]["label"], key="val70b_case")
        comparison(run_productivity_profile(case, setting), yb.profile_points(case), "1970b")
        figs = "Figs. 2 and 8"
    st.caption(f"Data: Yagi & Muchi (1970), {figs}, furnace A, Trans. ISIJ 10, 392. {source}")


@st.cache_data(show_spinner="Running the model...")
def run_1982(case: str):
    res = y82.solve(case)
    r, z = np.linspace(0, 7.3, 74), np.linspace(0, 33.5, 336)
    grid = {v: res.at(v, *np.meshgrid(r, z)) for v in (("P", "G") if res.Ts is None else ("P", "G", "Tg", "Ts"))}
    pts = y82.field_points(y82.config()["views"][case]["figure"])
    at = {v: res.at(v, p[:, 0], p[:, 1]) for v, p in pts.items()}
    return res.mesh, grid, (r, z), pts, at, y82.wall_pressure(res), y82.errors(res), bool(res.meta["converged"])


VARS82 = {"P": ("Pressure", "MPa", 4), "G": ("Gas flow", "kg/m²s", 2), "Tg": ("Gas temperature", "K", 0),
          "Ts": ("Solid temperature", "K", 0), "P_wall": ("Pressure at the wall", "MPa", 4)}
BED = [("Ore", "#8a5a44"), ("Coke", "#c9ced4"), ("Cohesive ore", "#191919"), ("Raceway", ORANGE)]
LEVELS82 = {"G": [1.5, 2, 2.5, 3, 4, 5]}        # where the journal gives no points


def fields_1982(case: str) -> go.Figure:
    """Layers of the model, then one map per variable: contour lines of the model and points on the journal's lines."""
    mesh, grid, (r, z), pts, at, wall, _, _ = run_1982(case)
    names = list(grid)
    wide = case in y82.wall_points()
    titles = ["<b>Layers in the model</b>"] + [f"<b>{VARS82[v][0]}</b> [{VARS82[v][1]}]" for v in names]
    n = 1 + len(names) + wide
    fig = make_subplots(rows=1, cols=n, subplot_titles=titles + ["<b>Pressure at the wall</b> [MPa]"] * wide,
                        column_widths=[1] * (n - wide) + [1.7] * wide, horizontal_spacing=0.045)
    edge = np.r_[mesh.wall[:, 0], mesh.wall[-1:, 1]]
    for k, (label, colour) in enumerate(BED):
        tri = mesh.tri[mesh.kind == k]
        if len(tri):
            x, y = (np.c_[q[tri], q[tri[:, 0]], np.full(len(tri), np.nan)].ravel() for q in (mesh.r, mesh.z))
            fig.add_trace(go.Scatter(x=x, y=y, fill="toself", mode="lines", line=dict(width=0.4, color=colour), fillcolor=colour,
                                     name=label, hoverinfo="skip"), row=1, col=1)
    for c, v in enumerate(names, 2):
        name, unit, dec = VARS82[v]
        levels = sorted(set(pts[v][:, 2])) if v in pts else LEVELS82[v]
        for q in levels:
            label = v == "P" or v == "G" or q % 200 == 0 or q > 1600
            fig.add_trace(go.Contour(x=r, y=z, z=grid[v], contours=dict(start=q, end=q, size=1, coloring="none", showlabels=bool(label),
                                                                        labelfont=dict(size=10, color=BLUE), labelformat=f".{3 if v == 'P' else 1 if v == 'G' else 0}f"),
                                     line=dict(color=BLUE, width=1.8), showscale=False, showlegend=False, hoverinfo="skip"), row=1, col=c)
        if v in pts:
            p = pts[v]
            fig.add_trace(go.Scatter(x=p[:, 0], y=p[:, 1], mode="markers", showlegend=False, customdata=np.c_[p[:, 2], at[v]],
                                     marker=dict(symbol="circle-open", size=5, color=ORANGE, line=dict(width=1.3)),
                                     hovertemplate=f"{name} [{unit}]<br>journal %{{customdata[0]:.{dec}f}}, model %{{customdata[1]:.{dec}f}}"
                                                   "<br>r %{x:.1f} m, height %{y:.1f} m<extra></extra>"), row=1, col=c)
    for c in range(1, 2 + len(names)):
        order = np.argsort(mesh.z[edge])
        fig.add_trace(go.Scatter(x=np.r_[0, mesh.r[edge][order], mesh.r[mesh.top][::-1], 0], y=np.r_[0, mesh.z[edge][order], mesh.z[mesh.top][::-1], 0],
                                 mode="lines", line=dict(color="#666666", width=1.2), hoverinfo="skip", showlegend=False), row=1, col=c)
        fig.update_xaxes(range=[-0.3, 7.6], title=dict(text="Radius [m]", font=dict(size=12)), showgrid=False, dtick=2, row=1, col=c)
        fig.update_yaxes(range=[-0.5, 34], showgrid=False, dtick=5, row=1, col=c)
    if wide:
        k, p = y82.wall_points()[case]
        at_wall = dict(row=1, col=n)
        fig.add_trace(go.Scatter(x=k, y=wall[k - 1], mode="lines", line=dict(color=BLUE, width=2.2), showlegend=False,
                                 hovertemplate="model %{y:.4f} MPa<br>layer %{x}<extra></extra>"), **at_wall)
        fig.add_trace(go.Scatter(x=k, y=p, mode="markers", marker=dict(symbol="circle-open", size=6, color=ORANGE, line=dict(width=1.5)), showlegend=False,
                                 hovertemplate="journal %{y:.4f} MPa<br>layer %{x}<extra></extra>"), **at_wall)
        fig.update_xaxes(title=dict(text="Layer number from the top", font=dict(size=12)), gridcolor=GRID, **at_wall)
        fig.update_yaxes(gridcolor=GRID, **at_wall)
    fig.update_xaxes(zeroline=False)
    fig.update_yaxes(zeroline=False)
    fig.update_yaxes(title=dict(text="Height above the hearth bottom [m]", font=dict(size=12)), row=1, col=1)
    fig.update_annotations(font_size=13)
    fig.update_layout(height=640, margin=dict(t=34, b=70, l=50, r=10), font=FONT, plot_bgcolor="white", paper_bgcolor="white",
                      legend=dict(orientation="h", y=-0.11, x=0))
    return fig


def yagi_1982() -> None:
    views = y82.config()["views"]
    case = st.columns([1.5, 3])[0].selectbox(
        "Compare", list(views), index=1, format_func=lambda k: views[k]["label"], key="val82_case",
        help="**Fitted**: the gas flow to Fig. 4; heat transfer and heat capacity of the burden to Fig. 8. "
             "The journal does not print these three values.\n\n**Not fitted**: gas flow in Figs. 8 and 9, the wall pressure in Fig. 5 and "
             "all of Fig. 9.")
    err, ok = run_1982(case)[-2:]
    if not ok:
        st.error("The model run did not finish normally, so this comparison is not valid.")
    left, right = st.columns([2.6, 1], gap="medium")
    with left:
        st.caption("Lines: this model. Circles: points on the journal's lines of the same values. They should lie on the lines.")
        st.plotly_chart(fields_1982(case), width="stretch", theme=None, config=CONFIG, key="val82_fig")
    with right:
        st.dataframe(pd.DataFrame([{"Variable": f"{VARS82[e['variable']][0]} [{VARS82[e['variable']][1]}]", "Error %": e["nrmse"],
                                    "Typical error": f"{e['rmse']:.{VARS82[e['variable']][2]}f}", "Points": e["n"]} for e in err]),
                     hide_index=True, width="stretch", column_config={"Error %": st.column_config.NumberColumn(format="%.1f")})
        st.caption("**Error %**: typical difference from the journal, relative to its mean value. For pressure: relative to the mean "
                   "pressure drop from the top of the bed.")
        st.caption("This is the journal's own model: gas flow through each ore and coke layer, with heat exchange and without "
                   "reactions. In the simulator its layers are an option (Across the radius).")
        out = [dict(variable=v, r_m=a, z_m=b, journal=q, model=m) for v, p in run_1982(case)[3].items()
               for (a, b, q), m in zip(p, run_1982(case)[4][v])]
        st.download_button("Download the comparison (CSV)", pd.DataFrame(out).to_csv(index=False).encode(), "validation_1982.csv", key="val82_dl")
    st.caption("Data: Yagi, Takeda & Omori (1982), Trans. ISIJ 22, 884. The journal's figures show the result of the authors' own "
               "calculation, not measurements in the furnace.")


st.markdown("#### Validation against the journal")
PAGES = {"Muchi (1967)": muchi_1967, "Yagi & Muchi (1970)": yagi_1970,
         "Yagi & Muchi (1970), productivity": yagi_1970_productivity, "Yagi et al. (1982), 2D": yagi_1982,
         "Shen et al. (2015), 2D": shen2015view.page}
paper = st.segmented_control("Journal", list(PAGES), default="Muchi (1967)", required=True, key="val_paper",
                             label_visibility="collapsed")
PAGES[paper]()
