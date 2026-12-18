"""Streamlit tab: overall mass balance (Sankey diagram, top gas and slag composition)."""
from __future__ import annotations

import pandas as pd
import streamlit as st

from bfmodel import load_case
from bfmodel.massbalance import compute
from bfmodel.plotmass import pies_figure, sankey_figure

def render(furnace: str):
    case, _ = load_case(furnace)
    if "mass_balance" not in case:
        st.info(f"No `mass_balance:` block in data/furnace_{furnace}.yaml. Copy it from furnace_A.yaml and fill in "
                "your plant data.")
        return
    st.markdown(
        "Overall mass balance in **t/hr**, from the operating data of Muchi (1967) Tables 1, 3, 4 and 5 "
        "(values and sources in the `mass_balance:` block of the data file). Nothing is fitted: if outputs "
        "and inputs differ, the difference is shown as **Unaccounted (closure)**, so both sides read 100 %.")
    last = st.session_state.get("last2d")
    options = ["Table 4, calculated", "Table 4, observed"]
    if last and last["furnace"] == furnace:
        options.append("2D model run (top gas), Table 4 rest")
    src = st.radio("Outputs from", options, horizontal=True,
                   help="Observed: Table 4 values in brackets (top gas composition, pig iron, slag). The 2D option "
                        "appears after the 2D tab has been computed for this furnace.")
    b = compute(case, top_gas=last["top_gas"] if src.startswith("2D") else None, observed=src.endswith("observed"))

    c = st.columns(4)
    c[0].metric("Inputs", f"{b.total_in / 1e3:.1f} t/hr")
    c[1].metric("Outputs", f"{b.total_out / 1e3:.1f} t/hr")
    c[2].metric("Closure (out / in)", f"{100 * b.closure:.2f} %")
    c[3].metric("Unaccounted", f"{(b.total_out - b.total_in) / 1e3:+.2f} t/hr")

    st.plotly_chart(sankey_figure(b), width="stretch", key="sankey")
    st.plotly_chart(pies_figure(b), width="stretch", key="pies")

    c1, c2 = st.columns(2)
    with c1:
        st.markdown("**Streams**")
        st.dataframe(pd.DataFrame(b.table()).round(3), hide_index=True)
    with c2:
        st.markdown("**Element balance** (outputs / inputs)")
        st.dataframe(pd.DataFrame(b.element_table()).round(1), hide_index=True)
        st.caption("Fe, C, N and H check the main flows. Ca, Si, Al, Mn, Mg, Ti, P and S depend on the "
                   "parts of coke, ore and slag the paper did not analyse (coke ash about 5.6 %, slag about 6 %), "
                   "so they do not close and are shown only for completeness.")
    st.caption(f"Source: {b.source}. Assumption: the ore W_o is split into sinter / lump ore / pellet in the "
               "per-charge proportions of Table 1; all of them carry the ore analysis of Table 5.")
