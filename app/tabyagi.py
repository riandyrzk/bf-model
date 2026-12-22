"""Streamlit tab: stage-by-stage validation against Yagi & Muchi (1970)."""
from __future__ import annotations

import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

from bfmodel import yagi1970 as yg

COL = ["#257de0", "#f47230", "#00b894", "#f2a600"]
CASES = {"eta42_eq12": ("A, H2 utilisation 0.42, Eq. 12 (Fig. 4)", "4"),
         "eta42_eq13": ("A, H2 utilisation 0.42, Eq. 13 (Fig. 4)", "4"),
         "eta30_eq12": ("A, H2 utilisation 0.30 (Fig. 5)", "5"),
         "eta20_eq12": ("A, H2 utilisation 0.20 (Fig. 2)", "2"), "D": ("D (Fig. 6)", "6")}
PANELS = [("Temperature [K]", [("T", "Gas T"), ("t", "Solid t")]),
          ("Conversion", [("fs", "Ore f_s"), ("fl", "Limestone f_l")]),
          ("CO, CO2, H2", [("x", "CO"), ("y", "CO2"), ("w", "H2")]),
          ("Rates [kgmol/m3 hr]", [("R1", "R1"), ("R2", "R2 (kgmol CO)"), ("R4", "R4"), ("R5", "R5")])]


@st.cache_data(show_spinner="Running the 1970 case...")
def _run(case: str, closure: str):
    p = yg.run_case(case, dz=0.04, closure=closure)
    return p.to_frame(), p.meta


def render() -> None:
    st.markdown("**J. Yagi, I. Muchi, Trans. ISIJ 10 (1970) 181-187.** The cases use the paper's own operating "
                "data (`data/yagi1970.yaml`), not the sidebar. Lines: model. Open circles: paper.")
    c1, c2 = st.columns(2)
    case = c1.selectbox("Case", list(CASES), format_func=lambda k: CASES[k][0], index=2)
    closure = c2.radio("Top gas temperature adjusted to match", ["melt", "tuyere"], horizontal=True,
                       format_func={"melt": "melting level in the figure", "tuyere": "gas T at the tuyeres"}.get)
    df, meta = _run(case, closure)
    if meta["status"] != "ok":
        st.warning(f"The run {meta['status']}: below the melting level this case overheats (see README).")
    from bfmodel.model1d import Profile
    prof = Profile({k: df[k].to_numpy() for k in df.columns}, meta)
    fig = make_subplots(rows=1, cols=4, shared_yaxes=True, subplot_titles=[p[0] for p in PANELS])
    pts = yg.points()
    for j, (_, vs) in enumerate(PANELS, 1):
        for (v, lab), col in zip(vs, COL):
            fig.add_trace(go.Scatter(x=yg.series(prof, v), y=prof.z, name=lab, line=dict(color=col, width=2)),
                          row=1, col=j)
            for f in ("2", CASES[case][1]):
                if (f, case, v) in pts:
                    z, val = pts[(f, case, v)]
                    fig.add_trace(go.Scatter(x=val, y=z, mode="markers", name=f"{lab}, paper", showlegend=False,
                                             marker=dict(symbol="circle-open", size=9, color=col)), row=1, col=j)
                    if f == CASES[case][1]:
                        break
    fig.update_xaxes(range=[300, 3000], row=1, col=1)
    fig.update_xaxes(range=[0, 12], row=1, col=4)
    fig.update_yaxes(autorange="reversed", title_text="z below stock line [m]", row=1, col=1)
    fig.update_layout(height=620, margin=dict(t=50, l=60, r=10))
    st.plotly_chart(fig, width="stretch", key="yagi_fig")
    rows = [r for r in yg.summary({(case, closure): prof})]
    st.dataframe(pd.DataFrame(rows), hide_index=True)
    a, b = st.columns(2)
    a.markdown("**Table 1: heat transfer coefficient** [kcal/m2 hr C]")
    a.dataframe(pd.DataFrame(yg.table1()).rename(columns={"eq": "Eq.", "hp": "model"}), hide_index=True)
    b.markdown("**Fig. 1: silica reduction at tuyere level**")
    s = {t: yg.silica(t) for t in (1822, 1872, 1922)}
    b.dataframe(pd.DataFrame([{"melt T [K]": t, "f_Si": q["fSi"][-1], "f_Si paper": pts[("1", f"t{t}", "fSi")][1][-1],
                               "Si [%]": q["Si"][-1], "Si paper [%]": pts[("1", f"t{t}", "Si")][1][-1]}
                              for t, q in s.items()]), hide_index=True)
