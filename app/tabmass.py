"""Streamlit tab: overall mass balance (Sankey diagram, top gas and slag composition)."""
from __future__ import annotations

import copy

import pandas as pd
import streamlit as st

from bfmodel import load_case
from bfmodel.massbalance import DOLOMITE, basicity, compute, solve_flux
from bfmodel.plotmass import pies_figure, sankey_figure

INPUTS = [  # key, label, unit, scale (file value * scale = shown value)
    ("Fb", "Dry blast", "Nm3/min", 1.0), ("O2_blast", "O2 in blast", "%", 100.0),
    ("Vb", "Blast moisture", "g/Nm3", 1.0), ("coke", "Coke", "t/hr", 1e-3),
    ("ore", "Ore burden (sinter + lump + pellet)", "t/hr", 1e-3), ("limestone", "Limestone", "t/hr", 1e-3),
    ("dolomite", "Dolomite", "t/hr", 1e-3),
    ("mn_ore", "Mn ore", "t/hr", 1e-3), ("silica", "Silica", "t/hr", 1e-3), ("scrap", "Scrap (Fe)", "t/hr", 1e-3),
    ("oil", "Injected oil", "t/hr", 1e-3), ("pci", "PCI (coal)", "t/hr", 1e-3)]
SPECIES = ["TFe", "FeO", "SiO2", "CaO", "MgO", "MnO", "Al2O3", "TiO2", "C", "H", "O", "N", "S"]
BURDEN = ["sinter", "lump_ore", "pellet", "coke", "pci", "limestone", "dolomite"]
ORES = ["sinter", "lump_ore", "pellet"]


def _vary_inputs(case: dict, furnace: str) -> tuple[dict, bool, float]:
    """Sidebar-like panel to change the inputs; returns (case copy, changed?, eta_H2)."""
    mb = case["mass_balance"]
    inp, comp = mb["inputs"], mb["compositions"]
    k = f"mb_{furnace}_"
    changed = False
    with st.expander("Vary the inputs (charge, burden mix, blast, compositions)", expanded=False):
        st.caption("Start values are the paper's (Tables 1, 3, 5). Values you type are your own data; when you "
                   "change them, choose **Computed from the inputs** above so that hot metal, slag and top gas "
                   "follow from the element balances.")
        if st.button("Reset to the paper's values", key=k + "reset"):
            for key in list(st.session_state):
                if key.startswith(k):
                    del st.session_state[key]
            st.rerun()
        cols = st.columns(3)
        new = dict(inp)
        for i, (key, lab, unit, sc) in enumerate(INPUTS):
            v0 = float(inp.get(key, 0.0)) * sc
            v = cols[i % 3].number_input(f"{lab} [{unit}]", min_value=0.0, value=v0, key=k + key,
                                         format="%.3f" if sc != 1.0 or v0 < 10 else "%.1f")
            new[key] = v / sc
            changed |= abs(v - v0) > 1e-9
        split0 = mb.get("ore_split") or {}
        tot0 = sum(split0.values()) or 1.0
        st.markdown("**Ore burden mix** (% of the ore burden; paper: Table 1 charge proportions)")
        c3 = st.columns(3)
        split = {}
        for j, nm in enumerate(["sinter", "lump_ore", "pellet"]):
            v0 = 100 * split0.get(nm, 0.0) / tot0
            split[nm] = c3[j].number_input(f"{nm} [%]", 0.0, 100.0, round(v0, 2), key=k + "split_" + nm)
            changed |= abs(split[nm] - round(v0, 2)) > 1e-9
        if abs(sum(split.values()) - 100) > 0.5:
            st.warning(f"The mix adds up to {sum(split.values()):.1f} %; it is scaled to 100 %.")
        st.markdown("**Analyses** (mass %). Sinter, lump ore and pellet start with the ore analysis of Table 5; "
                    "PCI starts empty: type your coal analysis (C, H, O, N, S, ash oxides). "
                    "For limestone and dolomite, CaO and MgO are taken as carbonates; dolomite starts as pure "
                    "CaMg(CO3)2 (the paper charges none).")
        base = {nm: comp.get(nm, comp["ore"]) for nm in ["sinter", "lump_ore", "pellet"]}
        base["coke"], base["pci"] = comp["coke"], comp.get("pci", {})
        base["limestone"], base["dolomite"] = comp["limestone"], comp.get("dolomite", DOLOMITE)
        df0 = pd.DataFrame({nm: [100 * base[nm].get(sp, 0.0) for sp in SPECIES] for nm in BURDEN}, index=SPECIES)
        df = st.data_editor(df0, key=k + "comp", width="stretch")
        changed |= not df.equals(df0)
        hm0 = comp["hot_metal"]
        st.markdown("**Hot metal analysis** (mass %, paper: Table 3 alpha and Table 1)")
        hdf0 = pd.DataFrame({"mass %": [100 * hm0[e] for e in hm0]}, index=list(hm0))
        hdf = st.data_editor(hdf0, key=k + "hm", width="stretch")
        changed |= not hdf.equals(hdf0)
        eta = st.slider("Share of H leaving the top as H2O (computed mode)", 0.0, 1.0, 0.0, 0.05, key=k + "eta",
                        help="0 = all hydrogen leaves as H2, as in the dry top-gas analysis of Table 4.")
    if not changed:
        return case, False, eta
    case = copy.deepcopy(case)
    mb = case["mass_balance"]
    mb["inputs"] = new
    mb["ore_split"] = split
    for nm in BURDEN:
        d = {sp: df.loc[sp, nm] / 100 for sp in SPECIES if df.loc[sp, nm] > 0}
        if nm not in ORES or d != {sp: v for sp, v in comp["ore"].items() if v > 0}:
            mb["compositions"][nm] = d
    mb["compositions"]["hot_metal"] = {e: hdf.loc[e, "mass %"] / 100 for e in hdf.index}
    return case, True, eta


def _target_basicity(case: dict, b, furnace: str, eta: float):
    """Optional: solve the flux rate that gives a target slag basicity (computed mode)."""
    k = f"mb_{furnace}_tb_"
    with st.expander("Target slag basicity: compute the flux rate needed", expanded=False):
        on = st.checkbox("Use a target basicity", key=k + "on")
        c = st.columns(3)
        idx = c[0].selectbox("Basicity", ["B2", "B3"], key=k + "idx",
                             help="B2 = CaO/SiO2, B3 = (CaO+MgO)/SiO2 (mass ratio)")
        b0 = basicity(case["mass_balance"]["compositions"]["slag"])[idx]
        tgt = c[1].number_input("Target", 0.5, 3.0, round(b0, 2), 0.01, key=k + "tgt",
                                help="Start value: the slag analysis of the paper (Table 1)")
        flux = c[2].selectbox("Flux to adjust", ["limestone", "dolomite"], key=k + "flux")
        st.caption("Typical modern practice: B2 about 1.0-1.2 (Harvey, ISIJ Int. 60 (2020) 1159 uses 1.10; "
                   "Chang et al., ISIJ Int. 59 (2019) 39 find 1.10-1.15 with MgO >= 8 % suitable). "
                   "Paper's slag (Table 1): B2 1.18 (A), 1.25 (D).")
        if not on:
            return b
        try:
            rate, b2 = solve_flux(case, tgt, idx, flux, eta_H2=eta)
        except ValueError as e:
            st.error(str(e))
            return b
        st.success(f"{flux.capitalize()} needed for {idx} = {tgt:.2f}: **{rate / 1e3:.2f} t/hr** "
                   f"(input was {case['mass_balance']['inputs'].get(flux, 0.0) / 1e3:.2f} t/hr). "
                   "The balance below uses this rate.")
        return b2


def _show_basicity(case: dict, b, pred: bool):
    bs = basicity(b.slag_comp)
    paper = basicity(case["mass_balance"]["compositions"]["slag"])
    st.markdown("**Slag basicity** (mass ratios)" + (" computed from the inputs" if pred else
                                                       ", from the slag analysis of Table 1"))
    c = st.columns(3)
    for col, (key, lab) in zip(c, [("B2", "B2 = CaO/SiO2"), ("B3", "B3 = (CaO+MgO)/SiO2"),
                                   ("B4", "B4 = (CaO+MgO)/(SiO2+Al2O3)")]):
        col.metric(lab, f"{bs[key]:.2f}", f"{bs[key] - paper[key]:+.2f} vs Table 1" if pred else None,
                   delta_color="off")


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
    case, changed, eta = _vary_inputs(case, furnace)
    last = st.session_state.get("last2d")
    options = ["Table 4, calculated", "Table 4, observed", "Computed from the inputs (element balance)"]
    if last and last["furnace"] == furnace:
        options.append("2D model run (top gas), Table 4 rest")
    src = st.radio("Outputs from", options, horizontal=True,
                   help="Observed: Table 4 values in brackets (top gas composition, pig iron, slag). The 2D option "
                        "appears after the 2D tab has been computed for this furnace.")
    pred = src.startswith("Computed")
    if changed and not pred:
        st.warning("You changed the inputs, but the outputs are still the paper's Table 4, so the gap shows up as "
                   "Unaccounted. Choose **Computed from the inputs** to recompute the outputs.")
    b = compute(case, top_gas=last["top_gas"] if src.startswith("2D") else None, observed=src.endswith("observed"),
                predicted=pred, eta_H2=eta)
    if pred:
        st.info("Outputs computed from the inputs: hot metal from the Fe balance (hot metal analysis fixed), slag "
                "from the oxide balances plus the unanalysed part of the charge, top gas from the C, O, N and H "
                f"balances; dust fixed (Table 3). Top gas {b.meta['F0']:.0f} Nm3/hr dry. With the paper's inputs "
                "this reproduces Table 4 within 1 % (hot metal) and 0.004 (CO, CO2).")
        for w in b.meta.get("warnings", []):
            st.error(w)

    if pred:
        b = _target_basicity(case, b, furnace, eta)
    _show_basicity(case, b, pred)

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
