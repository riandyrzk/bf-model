"""Streamlit tab: ore (sinter, lump ore, pellet) and coke layers in the furnace. Display only."""
from __future__ import annotations

import json

import streamlit as st

from bfmodel import load_case
from bfmodel.layers import build_html, charge_layers, payload


def _show(page: str, height: int = 1040):
    if hasattr(st, "iframe"):
        st.iframe(page, height=height)
    else:                                   # older Streamlit
        import streamlit.components.v1 as components
        components.html(page, height=height, scrolling=True)


def render(furnace, overrides, kin_over, df):
    case, _ = load_case(furnace, overrides)
    if "charge" not in case:
        st.info("Add a `charge:` block (materials per charge) to this furnace file to draw the layers; "
                "see data/furnace_A.yaml.")
        return
    paper = charge_layers(case)
    share = {k: 100 * v / paper["v_ore"] for k, v in paper["vol"].items()}
    c = st.columns([1.2, 1.2, 2])
    source = c[0].radio("Temperatures from", ["1D model", "2D model"], horizontal=True, key="lay_src",
                        help="The 2D model gives a cohesive zone that changes with radius. "
                             "Compute it first in the tab '2D model (r, z)'.")
    use_mix = c[1].radio("Ore mix", ["Paper (Table 1)", "My own mix"], horizontal=True, key="lay_mix",
                         help="Drawing only: the model keeps its own particle size, N and ore composition.") != "Paper (Table 1)"
    mix = None
    if use_mix:
        with c[2]:
            m = st.columns(3)
            mix = {"sinter": m[0].slider("Sinter [vol %]", 0, 100, 70, 5, key="lay_s"),
                   "lump_ore": m[1].slider("Lump ore [vol %]", 0, 100, 0, 5, key="lay_l"),
                   "pellet": m[2].slider("Pellet [vol %]", 0, 100, 30, 5, key="lay_p")}
        if sum(mix.values()) == 0:
            st.warning("Give at least one ore type a share above 0.")
            return
        if sum(mix.values()) != 100:
            st.caption(f"The shares add up to {sum(mix.values())} and are scaled to 100 %.")
    else:
        c[2].info(f"Table 1 charges {share['sinter']:.0f} % sinter, {share['lump_ore']:.0f} % lump ore and "
                  f"{share['pellet']:.1f} % pellet (volume of the ore). Choose *My own mix* to see a pellet layer.")

    result = df
    if source == "2D model":
        last = st.session_state.get("layers2d")
        key = (furnace, json.dumps(overrides, sort_keys=True), json.dumps(kin_over, sort_keys=True))
        if last is None or last["key"] != key:
            st.warning("No 2D result for the current inputs. Switch on the calculation in the tab "
                       "'2D model (r, z)'. The 1D temperatures are shown for now.")
        else:
            result = last["field"]
    _show(build_html(payload(case, result, mix)))

    st.markdown(
        f"**Does this fit the papers?** Muchi (1967) and Yagi & Muchi (1970) calculate with a uniform mixture of ore "
        f"and coke at each depth, so the layers are a drawing and do not change any result. The amounts do come from "
        f"Muchi: one charge is {paper['v_charge']:.2f} m³ (Table 1), charged {paper['per_day']:.0f} times a day. "
        f"At the stock line that is {100 * paper['h_coke']:.0f} cm of coke and {100 * paper['h_ore']:.0f} cm of ore. "
        f"The solids volume flow Fs is constant in the paper, so the layers get thinner where the furnace widens.")
    with st.expander("What is assumed in this drawing"):
        st.markdown(
            "- Coke and ore are charged as separate, flat layers; within the ore layer the order is sinter, lump ore, "
            "pellet. Table 1 gives amounts only, not the charging order.\n"
            "- Limestone, Mn ore and silica are mixed into the ore layer.\n"
            "- Pellet diameter 1.2 cm (Table 1 gives none). It only sets the size of the drawn particles.\n"
            "- Cohesive zone: solid temperature from 1473 K to the melting point, in three stages, after Dong, Yu, "
            "Chew, Zulli, *Metall. Mater. Trans. B* 41 (2010) 330-349.\n"
            "- Below the melting level only coke is drawn, with dripping iron and slag.\n"
            "- Bell, tuyeres, raceway and hearth are schematic and outside the model.")
