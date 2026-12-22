"""Page "Validation": the model against the curves of Muchi (1967), variable by variable, with a verdict."""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

import figure6
from bfmodel import simulate, simulate2d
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
    "rho": ("Gas density", "kg/Nm³", 1, 3), "F": ("Gas flow", "1000 Nm³/h", 1e-3, 1)}
PANELS = [("T", "t"), ("x", "y"), ("w", "v"), ("fs", "fl"), ("p",), ("rho_b",), ("rho",), ("F",)]
SHORT = {"T": "Gas temp.", "t": "Solid temp.", "fl": "Limestone"}


@st.cache_data(show_spinner="Running the model...")
def run(furnace: str, model: str, overrides: str, kinetics: str):
    if model == "2D":
        return simulate2d(furnace, json.loads(overrides), json.loads(kinetics)).mean_profile()
    return simulate(furnace, json.loads(overrides), json.loads(kinetics))


def panels_figure(prof, points: dict) -> go.Figure:
    shown = [[k for k in p if k in points and k in prof.data] for p in PANELS]
    shown = [p for p in shown if p]
    cols = 4
    rows = -(-len(shown) // cols)
    colour = lambda i: (BLUE, ORANGE)[i]      # noqa: E731
    titles = [" · ".join(f'<span style="color:{colour(i)}"><b>{SHORT.get(k, VARS[k][0])}</b></span>'
                         for i, k in enumerate(p)) + f" [{VARS[p[0]][1]}]" for p in shown]
    fig = make_subplots(rows=rows, cols=cols, shared_yaxes=True, subplot_titles=titles, horizontal_spacing=0.03,
                        vertical_spacing=0.13)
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


cfg = validation_settings()
tol, cases = cfg["tolerance"], cfg["cases"]

st.markdown("#### Validation against the journal")
c = st.columns([1.1, 1.7, 1.7], vertical_alignment="bottom")
furnace = c[0].selectbox("Furnace", list(cases), format_func=lambda f: cases[f]["label"], key="val_furnace")
model = c[1].radio("Model", ["1D", "2D"], horizontal=True, key="val_model",
                   format_func={"1D": "1D (same type as the journal)", "2D": "2D (used by the simulator), mean over the radius"}.get)
case = cases[furnace]
variants = [{"label": "Current model"}, *case.get("variants", [])]
variant = c[2].selectbox("Settings", variants, format_func=lambda v: v["label"], key=f"val_set_{furnace}",
                         help="The proposed settings are only compared here. The simulator keeps the current model.")
over = {b: dict(v) for b, v in case["overrides"].items()}
for block, v in variant.get("overrides", {}).items():
    over.setdefault(block, {}).update(v)
prof = run(furnace, model, json.dumps(over), json.dumps(variant.get("kinetics", {})))
points = load_paper_points(furnace)
rows = assess(prof, furnace, tol)
judged = [r for r in rows if r["ok"] is not None]
good = [r for r in judged if r["ok"]]
bad = [r for r in judged if not r["ok"]]
names = ", ".join(f"{VARS[r['variable']][0]} ({r['nrmse']:.1f} %)" for r in bad)
head = f"**{len(good)} of {len(judged)} variables are within the tolerance** (error below {tol['accept']} %)."
if prof.meta.get("status", "ok") != "ok" or prof.meta.get("converged") is False:
    st.error("The model run did not finish normally, so this comparison is not valid.")
elif bad:
    st.warning(f"{head} Outside: {names}.")
else:
    st.success(head)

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
        mark = {True: "✅", False: "❌", None: "–"}[r["ok"]]
        table.append({"Variable": f"{name} [{unit}]", "Error %": round(r["nrmse"], 1), "Result": f"{mark} {r['grade']}",
                      "Typical error": f"{r['rmse'] * sc:.{dec}f}", "Largest error": f"{r['max_abs'] * sc:.{dec}f} at {r['z_max']:.0f} m",
                      "% of range": round(r["nrmse_range"], 1), "Points": r["n"]})
    st.dataframe(pd.DataFrame(table), hide_index=True, width="stretch", height=35 * len(table) + 38,
                 column_config={"Error %": st.column_config.NumberColumn(format="%.1f"),
                                "% of range": st.column_config.NumberColumn(format="%.1f")})
    st.caption(f"**Error %** = typical error (RMSE) divided by the mean of the journal's values. Below 10 % excellent, 10 to 20 % "
               f"good, 20 to 30 % fair, above 30 % poor ({tol['source']}). Good or better counts as within the tolerance; that "
               "limit is our choice. **% of range** divides by the span of the curve instead: it is stricter for curves that hardly "
               "change, such as gas flow and H2.")
    st.caption(" ".join(filter(None, [variant.get("note"), case["note"] if furnace == "A" or not variant.get("note") else ""])) + (" Gas density and flow are not compared in 2D." if model == "2D" else ""))
    pts = pd.DataFrame([dict(variable=VARS[r["variable"]][0], unit=VARS[r["variable"]][1], depth_m=a, journal=b * VARS[r["variable"]][2],
                             model=m * VARS[r["variable"]][2]) for r in rows for a, b, m in r["points"]])
    st.download_button("Download the comparison (CSV)", pts.to_csv(index=False).encode(), "validation.csv", key="val_dl")
st.caption(f"Data: Muchi (1967), {case['data']}, Trans. ISIJ 7, 223. The journal's figure shows the result of Muchi's own calculation, "
           "not measurements in the furnace. The void fraction (both furnaces) and the ore particle number (furnace D) were "
           "calibrated to these figures, so pressure is not an independent check.")
