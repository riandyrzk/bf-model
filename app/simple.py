"""Page "Model": one screen in three parts. Left the inputs, middle the 2D furnace, right the results."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

import burdenfig as bf
import furnace3d as f3
import furnacefig as ff
import layerfig as lf
from bfmodel import available_furnaces, load_case, simulate, simulate2d
from bfmodel.cokefactors import FACTORS, literature, solve_factor
from bfmodel.cokerate import CokeRate, solve_coke_rate
from bfmodel.composition import assumed_point, charge_impurities, composition, limestone_for_basicity, modern_data
from bfmodel.compounds import IRON, compound_balance, measured_check
from bfmodel.config import deep_merge, display_name
from bfmodel.energy import IPCC_IRON, energy_and_co2, journal_co2, model2d_co2
from bfmodel.gasflow import raceway_edge
from bfmodel.geometry import ShaftGeometry
from bfmodel.directreduction import ROUTES, iron_reduction
from bfmodel.heatbalance import furnace_balance, heat_balance
from bfmodel.layers import build_html, charge_layers, payload
from bfmodel.operating import CORRECTED_2D, CORRECTED_KINETICS, ORES, START_ORE_SHARE, carbon_check, corrected_overrides, default_inputs, model_overrides, ore_profile
from bfmodel.massbalance import oxide_elements
from bfmodel.moisture import moisture_data, water_of
from bfmodel.ores import ore_data, rate_factor, separate
from bfmodel.production import blast_from_gas, distribution, heat_use, iron_loss, measured_state, model_state
from bfmodel.plotmass import sankey_figure
from bfmodel.raceway import summary as raceway_summary
from bfmodel.shen2015 import burden_flow_settings, simulator_options
from bfmodel.validation import load_paper_points
from bfmodel.zones2d import T_SOFT, reduction_limits, zones

K0 = 273.15
TOP_GAS_MEASURED = 209.0      # °C, furnaces A and D: Muchi (1967)
CONFIG = {"displayModeBar": False}
BEDS = ["Mixed", "Sloping layers, averaged", "Every layer", "Burden flow and liquid"]
st.markdown("""<style>
.block-container, [data-testid="stMainBlockContainer"] {padding:3.6rem 1.2rem .5rem; max-width:none}
.st-key-p_in, .st-key-p_mid, .st-key-p_out {height:calc(100vh - 8.4rem) !important; flex:0 0 auto !important; min-height:520px}
.st-key-p_in [data-testid="stNumberInput"] label p {font-size:.82rem}
.st-key-ore_table [data-testid="stNumberInput"] button {display:none} .st-key-ore_table [data-testid="stVerticalBlock"] {gap:.3rem}
.st-key-ore_table input {padding:.2rem .5rem; font-size:.84rem} .st-key-ore_table p {font-size:.82rem; margin:0}
.cards {display:grid; grid-template-columns:repeat(auto-fit,minmax(118px,1fr)); gap:8px; margin:2px 0 10px}
.card {border:1px solid #e1e4e8; border-radius:8px; padding:6px 10px; line-height:1.3}
.card .l {font-size:.8rem; color:#666} .card .v {font-size:1.3rem; font-weight:600; color:#191919; white-space:nowrap}
.card .u {font-size:.76rem; font-weight:400; color:#666} .card .d {font-size:.76rem; color:#666}
.st-key-in_view button {padding:.2rem .6rem; min-height:2rem} .st-key-in_view button p {font-size:.84rem}
@media (max-width:900px) {.st-key-p_in, .st-key-p_mid, .st-key-p_out {height:auto !important}}
</style>""", unsafe_allow_html=True)


@st.cache_data(show_spinner=False, max_entries=40)
def solve(furnace: str, overrides: str, settings: str, kinetics: str = "{}", _start=None):
    """2D run. Always started from the furnace file's own case, so a result does not depend on what was shown before."""
    args = (furnace, json.loads(overrides), json.loads(kinetics), json.loads(settings))
    f = simulate2d(*args, init=_start)
    if _start is not None and not f.meta["converged"] and not all(
            math.isfinite(v) for v in f.meta["top_gas"].values()):
        f = simulate2d(*args)
    return f


@st.cache_data(show_spinner=False, max_entries=20)
def coke_rate(furnace: str, key: str, _build, _metal, _prepare, _start, _callback):
    """Coke and blast from the 2D model. ``key``: everything typed in that the functions depend on."""
    q = json.loads(key)
    r = solve_coke_rate(furnace, q["inputs"], q["loss"], build=_build, metal=_metal, prepare=_prepare, init=_start, callback=_callback)
    return dict(coke=r.inputs["coke"], Fb=r.inputs["Fb"], field=r.field, converged=r.converged, loss=r.loss, history=r.history)


@st.cache_data(show_spinner=False, max_entries=60)
def coke_factor(furnace: str, key: str, factor: str, _base, _case_hm, _kw, _build, _prepare):
    """One factor on the calculated coke rate; ``key`` as for coke_rate. A factor that cannot be changed here gives its reason."""
    try:
        return solve_factor(furnace, factor, _base, _case_hm, _kw, _build, _prepare)
    except ValueError as exc:
        return dict(factor=factor, error=str(exc))


@st.cache_data(show_spinner="Running the 1D model...", max_entries=20)
def solve1d(furnace: str, overrides: str):
    return simulate(furnace, json.loads(overrides), dz=0.05)


def cards(items):
    """items: (label, value, unit, note)."""
    st.markdown('<div class="cards">' + "".join(
        f'<div class="card"><div class="l">{lab}</div><div class="v">{val} <span class="u">{unit}</span></div>'
        + (f'<div class="d">{note}</div>' if note else "") + "</div>" for lab, val, unit, note in items) + "</div>",
        unsafe_allow_html=True)


left, mid, right = st.columns([1.0, 1.75, 1.95], gap="small")

# ----------------------------------------------------------------------------- 1. inputs
with left, st.container(border=True, height=760, key="p_in"):
    heads = {n: load_case(n)[0] for n in available_furnaces()}
    files = [n for n, h in heads.items() if "mass_balance" in h and h.get("simulator", True)]
    c = st.columns([1.5, 1], vertical_alignment="bottom")
    if len(files) > 1:
        furnace = c[0].selectbox("Start values", files, key="in_furnace", format_func=lambda n: display_name(heads[n]))
    else:
        furnace = files[0]
        c[0].markdown(f"**{display_name(heads[furnace])}**", help="Start values: operating data from Muchi (1967). "
                      "Change any number below. The check against the journal is on the page Validation.")
    pre = f"in_{furnace}_"
    if c[1].button("Reset", width="stretch", help="Back to the values of the furnace file"):
        for k in [k for k in st.session_state if str(k).startswith(pre)]:
            del st.session_state[k]
    case0, _ = load_case(furnace)
    base = default_inputs(case0)
    ek = pre + "eq"
    st.session_state.setdefault(ek, "Muchi (1967)")
    shen = st.segmented_control("Equations", ["Muchi (1967)", "Shen et al. (2015)"], key=ek, required=True, help=(
        "**Muchi (1967)**: the start setting; fits the profiles of that journal best.\n\n**Shen et al. (2015)**: the settings of the "
        "2D validation against that journal: gas flow through ore and coke layers and a raceway, slower heat transfer, "
        "coke gasification by its rate equation, reaction rates that depend on pressure, and heat for melting the ore.")) != "Muchi (1967)"

    hk_ = pre + "heat"
    st.session_state.setdefault(hk_, "Corrected")
    true_heat = st.segmented_control("Heat data", ["Muchi (1967)", "Corrected"], key=hk_, required=True, help=(
        "**Corrected**: the start setting. Heat contents of gas, coke, ore, metal and slag each by itself, with melting, and a heat balance of the whole "
        "furnace. The ore has its measured size and the FeO of its analysis. Coke gasifies CO2 at the speed of its rate equation (Yagi & Muchi 1970), and the water-gas shift runs at its speed on iron and iron oxides. The CO made in the hearth is part of the gas. Closest to the measured top gas.\n\n**Muchi (1967)**: specific heats as printed, "
        "to compare with the curves of that journal. It gives the tuyere gas about 19 % too much heat and leaves out the melting of the ore; all CO2 turns into CO above 1000 °C at once. README list 3l.")) != "Muchi (1967)"

    def num(col, key, label, v0, lo, hi, step, fmt="%.1f", help=None, hide=False, off=False):
        """Number box; returns the exact file value until the user changes the (rounded) number shown."""
        shown = float(fmt % v0)
        if pre + key not in st.session_state:
            st.session_state[pre + key] = shown
        v = col.number_input(label, float(lo), float(hi), step=float(step), format=fmt, key=pre + key, help=help, disabled=off,
                             label_visibility="collapsed" if hide else "visible")
        return v0 if abs(v - shown) < 1e-9 else v

    mk_ = pre + "ores"
    st.session_state.setdefault(mk_, "One ore (1967)")
    three = st.segmented_control("Ores", ["One ore (1967)", "Separate ores"], key=mk_, required=True, help=(
        "**One ore (1967)**: sinter, lump ore and pellet share the one analysis and size of Muchi (1967).\n\n**Separate ores**: each has its own "
        "analysis, size, porosity and reducibility, and is reduced at its own speed. The start values are assumed, from the literature: "
        "data/ores.yaml, README list 3i.")) != "One ore (1967)"
    materials = None
    if three:
        with st.expander("Analysis and properties of the ores", expanded=True), st.container(key="ore_table"):
            rows = {"TFe": "Fe total (%)", "FeO": "FeO (%)", "SiO2": "SiO2 (%)", "CaO": "CaO (%)", "MgO": "MgO (%)", "Al2O3": "Al2O3 (%)",
                    "RI": "Reducibility RI (%)", "porosity": "Porosity (%)", "size": "Size (mm)"}
            heads_ = {"sinter": "Sinter", "lump_ore": "Lump ore", "pellet": "Pellet"}
            od = ore_data()
            val = lambda k, r: (1000 if r == "size" else 100) * (od[k][r] if r in od[k] else od[k]["composition"][r])     # noqa: E731
            head = st.columns([1.35, 1, 1, 1])
            for c_, h in zip(head[1:], heads_.values()):
                c_.markdown(f"**{h}**")
            cell = {}
            for r, lab in rows.items():
                c = st.columns([1.35, 1, 1, 1], vertical_alignment="center")
                c[0].markdown(lab)
                for c_, k in zip(c[1:], heads_):
                    with c_:
                        cell[k, r] = num(st, f"ore_{k}_{r}", f"{heads_[k]}: {lab}", val(k, r), 0.0, 100.0, 1.0 if r in ("RI", "porosity", "size") else 0.1,
                                         "%.1f" if r in ("RI", "porosity", "size") else "%.2f", hide=True) / (1000 if r == "size" else 100)
            materials = separate({k: {"composition": {r: cell[k, r] for r in list(rows)[:6]}, **{r: cell[k, r] for r in ("RI", "porosity", "size")}}
                                  for k in heads_})
            st.caption("RI: reduction after 180 min at 900 °C in 30 % CO (GB/T 13241, ISO 7215).",
                       help="RI, sinter and lump ore: Zeng et al., ISIJ Int. 65 (2025) 1803; their FeO: Guo et al., Metals 16 (2026) 12; pellet: Deng et al., Metalurgija 60 (2021) 185; porosity: Barustan et al., "
                            "ISIJ Int. 64 (2024) 1517; size of sinter and lump ore: Muchi (1967). All assumed for this furnace: replace with plant data.")

    ck = pre + "coke_by"
    st.session_state.setdefault(ck, "Typed in")
    calc = st.segmented_control("Coke and blast", ["Typed in", "Calculated"], key=ck, required=True, help=(
        "**Typed in**: the boxes Coke and Dry blast below; the page warns when they do not fit the ore.\n\n**Calculated**: the 2D model looks for the coke and the "
        "blast this ore needs, so that carbon balance and heat balance of the whole furnace both close. The boxes Coke and Dry blast are then not "
        "used. It takes 3 to 5 runs, usually about half a minute, one to two minutes with calculated layers, and needs the corrected heat data. README list 3n.")) == "Calculated"
    loss = None
    if calc:
        g_ = case0["geometry"]
        eq106 = (400.0 * g_["Db"] + 1000.0 * g_["D1"] + 100.0) * 4.1868e-3 if g_.get("Db") and g_.get("D1") else 55.0
        loss = num(st, "loss", "Heat losses of the furnace (GJ/h)", eq106, 0, 500, 5, help=(
            "Wall and hearth together. Start value: Eq. (106) of Muchi (1967) for this furnace size. 10 GJ/h more costs about 6 kg/t of coke. "
            "Replace it with the cooling water data of a plant."))
        size_ = [st.session_state.get(pre + k, g_.get(k)) for k in ("Db", "D1")]
        if all(size_) and abs((own_ := (400.0 * size_[0] + 1000.0 * size_[1] + 100.0) * 4.1868e-3) - eq106) > 0.5:
            st.caption(f"Eq. (106) gives {own_:.0f} GJ/h for the furnace size you typed in.")
        if not true_heat:
            true_heat = True
            st.caption("Calculated with *Heat data: Corrected*: with the data of 1967 the furnace gets about 19 % too much heat.")
    st.markdown("**Charge** (t/h, dry)")
    c = st.columns(2)
    inp = {}
    for i, (k, lab, step) in enumerate([("sinter", "Sinter", 5), ("lump_ore", "Lump ore", 5), ("pellet", "Pellet", 5),
                                        ("coke", "Coke", 1), ("limestone", "Limestone", 1)]):
        inp[k] = num(c[i % 2], k, lab, base[k], 0.0 if k != "coke" else 1.0, 2000, step, off=calc and k == "coke")
    hold = None
    if three:
        inp["materials"] = materials
        c2 = st.columns([1.6, 1], vertical_alignment="bottom")
        hk = pre + "hold"
        st.session_state.setdefault(hk, True)
        if c2[0].checkbox("Limestone from slag CaO/SiO2", key=hk, help="The limestone is calculated so that the slag gets this CaO/SiO2; the box Limestone is then "
                          "not used. Sinter already brings CaO and acid pellet brings SiO2, so the need changes with the mix."):
            hold = num(c2[1], "b2", "CaO/SiO2", 1.24, 0.6, 2.0, 0.05, "%.2f")
    t0 = num(c[1], "t0", "Charge temp. (°C)", case0["top"]["t0"] - K0, 20, 400, 10, "%.0f",
             help="Burden temperature at the stock line")
    wk = pre + "wet"
    st.session_state.setdefault(wk, "Dry (1967)")
    wet = st.segmented_control("Moisture of the charge", ["Dry (1967)", "Wet"], key=wk, required=True, help=(
        "**Dry (1967)**: no free water, as in Muchi (1967).\n\n**Wet**: free water evaporates at the top of the furnace. It takes heat from the "
        "burden, cools the top gas and leaves with it as steam. The start values are typical ones from the literature, assumed for this furnace: "
        "data/moisture.yaml, README list 3j.")) == "Wet"
    if wet:
        c = st.columns(2)
        names = {"sinter": "Sinter", "lump_ore": "Lump ore", "pellet": "Pellet", "coke": "Coke", "limestone": "Limestone"}
        inp["moisture"] = {k: num(c[i % 2], f"h2o_{k}", f"{names[k]} moisture (%)", 100 * v, 0.0, 30.0, 0.5) / 100
                           for i, (k, v) in enumerate((k, moisture_data()[k]) for k in names)}
        st.caption("Water in % of the wet material; the t/h above are without water. A wet charge usually comes in at about 25 to 30 °C: set the "
                   "charge temperature too.")
    st.markdown("**Blast**")
    c = st.columns(2)
    inp["Fb"] = num(c[0], "Fb", "Dry blast (Nm³/min)", base["Fb"], 200, 12000, 50, "%.0f", off=calc)
    inp["humidity"] = num(c[1], "hum", "Moisture (g/Nm³)", base["humidity"], 0, 100, 1)
    inp["T_blast"] = K0 + num(c[0], "Tb", "Hot blast temp. (°C)", base["T_blast"] - K0, 700, 1400, 10, "%.0f")
    inp["O2_enrichment"] = num(c[1], "o2", "Added oxygen (%)", base["O2_enrichment"], 0, 15, 0.5,
                               help="Percentage points above the 21 % of air: 3 means blast with 24 % O2. "
                                    "The dry blast above includes the added oxygen.")
    inp["pci"] = num(c[0], "pci", "PCI, coal (t/h)", base["pci"], 0, 300, 1,
                     help="Dry pulverised coal. Analysis: raceway block of the furnace file; replace it with plant data. "
                          "All of it is assumed to burn at the tuyeres.")
    inp["oil"] = num(c[1], "oil", "Oil (t/h)", base["oil"], 0, 50, 1,
                     help="The start case injects oil. Set it to 0 when coal replaces it.")
    p0 = num(c[0], "p0", "Top pressure (kg/cm²)", case0["top"]["p0_gauge"], 0, 3, 0.05, "%.2f",
             help="Gas pressure at the top of the furnace, above atmospheric")

    with st.expander("Hot metal and sulphur"):
        sk = pre + "set"
        st.session_state.setdefault(sk, "Journal (1967)")
        modern = st.segmented_control("Data", ["Journal (1967)", "Modern (assumed)"], key=sk, required=True, help=(
            "Where the hot metal and slag relations start from, and the S, P and ash of the charge.\n\n**Journal (1967)**: measured hot metal "
            "of the start case.\n\n**Modern (assumed)**: typical values of today's furnaces from the literature, because no Indonesian "
            "plant data are public. Sources: data/modern_assumed.yaml. The furnace calculation itself does not change.")) != "Journal (1967)"
        if modern:
            case_hm, ref_hm, chem0 = assumed_point(case0)
        else:
            imp = charge_impurities(case0)
            case_hm, ref_hm, chem0 = case0, None, dict(imp, coal_S=imp["coke_S"])
        sfx = "_m" if modern else ""
        note = "Start value: assumed, from the literature. Replace it with plant data." if modern else (
            "Start value: calculated from the hot metal and slag of the journal, all assigned to this material.")
        ok = pre + "ownT"
        st.session_state.setdefault(ok, False)
        own_T = st.checkbox("Use a measured hot metal temperature", key=ok, help=(
            "Off: the tapping temperature of the data chosen above plus the change of the gas temperature at the tuyeres."))
        c = st.columns(2)
        T_hm = num(c[0], "T_hm" + sfx, "Hot metal temp. (°C)", case_hm["hearth"]["T_hot_metal"] - K0, 1310, 1600, 10, "%.0f") if own_T else None
        chem = dict(coke_S=num(c[1], "cokeS" + sfx, "S in coke (%)", 100 * chem0["coke_S"], 0.05, 3, 0.05, "%.2f", help=note) / 100,
                    ore_P=num(c[0], "oreP" + sfx, "P in ore (%)", 100 * chem0["ore_P"], 0, 2, 0.01, "%.3f", help=note) / 100,
                    coal_S=num(c[1], "coalS" + sfx, "S in coal (%)", 100 * chem0["coal_S"], 0, 3, 0.05, "%.2f", help=(
                        "Only used with PCI. " + (note if modern else "Start value: the same as the coke."))) / 100)
        feo = num(c[0], "feo", "FeO in slag (%)", 0.0, 0, 20, 0.1, "%.2f", help=(
            "Iron lost to the slag. 0: none, as in the journal, which does not analyse it. Example of a modern furnace: 0.41 % (Song et al., High Temp. Mater. Processes 39 "
            "(2020) 10, Table 4). It changes hot metal and slag, not the 2D furnace.")) / 100
        if feo:
            inp["slag_FeO"] = feo

    geo0 = case0["geometry"]
    geo = {}
    with st.expander("Furnace size (m)"):
        if geo0.get("profile"):
            st.caption("This furnace file gives its shape point by point. Change it on the details page.")
        else:
            c = st.columns(2)
            for i, (k, lab) in enumerate([("D0", "Throat diameter"), ("Ls", "Shaft height"), ("Db", "Belly diameter"),
                                          ("Lb", "Belly height"), ("D1", "Hearth diameter"), ("Lbosh", "Bosh height")]):
                geo[k] = num(c[i % 2], k, lab, geo0[k], 0.5, 40, 0.1, "%.2f")
    with st.expander("Across the radius"):
        sloping = st.session_state.get(pre + "bed") == BEDS[1]               # the layer angles then set the ore share themselves
        st.caption("Ore share relative to the average. The total ore stays the same." + (
            " On top of what the layer angles below give." if sloping else ""), help=(
            "Start values: less ore in the centre, after Shen et al., Metall. Mater. Trans. B 46 (2015) 432, Fig. 4 (ore 40 % of the bed in the centre, "
            "80 % at the wall). Assumed for this furnace: Muchi (1967) gives no distribution. 1, 1, 1 is his even burden. With *Sloping layers* "
            "the start is 1, 1, 1, because the layer angles already put less ore in the centre."))
        c = st.columns(3)
        rel = [num(c[i], f"rel{i}" + ("_s" if sloping else ""), lab, 1.0 if sloping else START_ORE_SHARE[i], 0.2, 1.5, 0.1)
               for i, lab in enumerate(["Centre", "Middle", "Wall"])]
        rk = pre + "race"
        st.session_state.setdefault(rk, False)
        race = st.checkbox("Gas enters only near the wall (raceway 1.35 m)", key=rk,
                           help="Depth measured at Baosteel No. 3 BF: Wei & Chen, ISIJ Int. 55 (2015) 586. "
                                "Off: gas enters over the whole section, as in Muchi (1967).")
        lk = pre + "bed"
        st.session_state.setdefault(lk, BEDS[3])
        bed = st.selectbox("Ore and coke in the calculation", BEDS, key=lk,
                           help="**Mixed**: one uniform bed, as in Muchi (1967); gas enters over the whole section. With the equations of Shen et al. "
                                "(2015): the average of flat layers, as in that journal.\n\n**Sloping layers, averaged**: Yagi et al., Trans. ISIJ 22 "
                                "(1982) 884.\n\n**Every layer**: each ore layer and coke layer calculated by itself; thickness from the charge. "
                                "The cohesive zone forms in the ore layers and gas passes through the coke between them, as in Dong et al., "
                                "Metall. Mater. Trans. B 41 (2010) 330.\n\n**Burden flow and liquid**: averaged flat layers; ore and coke flow to the raceway "
                                "around the deadman, liquid iron and slag drip down with their own temperature, after Shen et al. (2015). Always with "
                                "the raceway. The start setting: with the heat data of 1967 it fits the profiles of 1967 as well as *Mixed*.\n\nVoids of the layers: Ichikawa et al., ISIJ Int. 57 (2017) 254. Both "
                                "layer options work best together with the raceway.")
        layered, explicit = bed == BEDS[1], bed == BEDS[2]
        flowing = bed == BEDS[3]
        angles = None
        if layered:
            c = st.columns(2)
            angles = {k: num(c[i], f"ang_{k}", f"{lab} angle (°)", v, 0, 45, 1, "%.0f",
                             help="Slope of the layer surface at the stock line. The larger the ore angle against the coke "
                                  "angle, the less ore in the centre. Start values: Yagi et al. (1982), Table 3.")
                      for i, (k, lab, v) in enumerate([("ore", "Ore", 35.0), ("coke", "Coke", 30.0)])}

# ----------------------------------------------------------------------------- model
heat_set, start_kin = (CORRECTED_2D, CORRECTED_KINETICS) if true_heat else ({}, {})
start = {**ore_profile(), **heat_set}
if flowing:
    start = burden_flow_settings(start)
start_over = corrected_overrides(case0, raceway=flowing) if true_heat else {}
settings = {**ore_profile(rel), **heat_set}
if race:
    settings["raceway_depth"] = 1.35
if layered:
    settings.update(gas_flow="layers", layer_angles=angles)
kin_over = start_kin
if shen:
    eq_over, kin_over, eq_set = simulator_options(case0)
    settings = {**eq_set, **settings}
error = None
try:
    if three:
        for k, h in heads_.items():
            a_ = materials["compositions"][k]
            if not 0.2 <= a_["TFe"] <= 0.7 or oxide_elements(a_)[1] > 1.02:
                raise ValueError(f"the analysis of {h.lower()} is not possible: Fe must be 20 to 70 % and all oxides together at most 100 %")
            if inp[k] > 0 and not (materials["ores"][k]["size"] > 0 and 0.02 <= materials["ores"][k]["porosity"] <= 0.7):
                raise ValueError(f"size or porosity of {h.lower()} is out of range")
    changed_geo = {k: v for k, v in geo.items() if v != float(geo0[k])}
    if changed_geo:
        g = {**geo0, **changed_geo}
        if g["Db"] < max(g["D0"], g["D1"]):
            raise ValueError("the belly must be at least as wide as the throat and the hearth")

    def prepare(i):
        """Limestone that follows the slag."""
        return i if hold is None else {**i, "limestone": limestone_for_basicity(case_hm, i, hold, ref=ref_hm, **chem)}

    def metal_of(i):
        return composition(case_hm, i, None if T_hm is None else T_hm + K0, ref=ref_hm, **chem)

    def build(i):
        """Inputs -> overrides and settings of the 2D run, without those of the equations of Shen et al."""
        o, s_ = corrected_overrides(case0, i, raceway=flowing or "raceway_depth" in settings) if true_heat else model_overrides(case0, i), dict(settings)
        if changed_geo:
            o["geometry"] = changed_geo
        for block, key, v, v0 in (("top", "t0", t0 + K0, case0["top"]["t0"]), ("top", "p0_gauge", p0, case0["top"]["p0_gauge"])):
            if abs(v - v0) > 1e-6:
                o.setdefault(block, {})[key] = v
        if explicit:
            ch = charge_layers(deep_merge(case0, o))
            s_.update(gas_flow="explicit", dz=0.1, layer_stack=dict(pair_height=round(ch["h_ore"] + ch["h_coke"], 4)))
        return o, burden_flow_settings(s_) if flowing else s_

    def with_equations(i):
        o, s_ = build(i)
        return (deep_merge(o, eq_over) if shen else o), kin_over, s_

    comp0 = composition(case_hm, base, ref=ref_hm, **chem0)
    with mid, st.spinner("Calculating the furnace (usually 2 to 15 s)..."):
        f0 = solve(furnace, json.dumps(start_over, sort_keys=True), json.dumps(start, sort_keys=True), json.dumps(start_kin))
    found = None
    if calc:
        asked = {k: v for k, v in inp.items() if k not in ("coke", "Fb")}
        coke_key = json.dumps(dict(inputs={**asked, "coke": base["coke"], "Fb": base["Fb"]}, loss=loss, settings=settings, geo=changed_geo, t0=t0, p0=p0, shen=shen,
                              explicit=explicit, hold=hold, T_hm=T_hm, chem=chem, modern=modern), sort_keys=True)
        with mid, st.spinner("Looking for the coke rate: 3 to 5 runs of the 2D model, about half a minute..."):
            found = coke_rate(furnace, coke_key, with_equations, metal_of, prepare, f0, None)
        inp.update(coke=found["coke"], Fb=found["Fb"])
    inp = prepare(inp)
    comp = metal_of(inp)
    over, settings = build(inp)
    same_run = over == start_over and settings == start and kin_over == start_kin
    is_base = same_run and not inp.get("slag_FeO")
    if shen:
        over = deep_merge(over, eq_over)
    over_s, set_s = json.dumps(over, sort_keys=True), json.dumps(settings, sort_keys=True)
    if found:
        f = found["field"]
    else:
        with mid, st.spinner("Calculating the furnace (usually 2 to 15 s)..."):
            f = f0 if same_run else solve(furnace, over_s, set_s, json.dumps(kin_over), _start=f0)
    if not all(math.isfinite(v) for v in f.meta["top_gas"].values()):
        raise ValueError("the calculation did not find a stable furnace state")
except Exception as exc:  # noqa: BLE001  (any failure of the solver is shown, not raised)
    error = str(exc) or type(exc).__name__
if error:
    with mid:
        st.error(f"These inputs cannot be calculated: {error}. Change them, or press Reset.")
    st.stop()

case, kin = load_case(furnace, over, kin_over)
bal, metal = comp.balance, comp
stream = lambda b, n: next(s.mass for s in b.streams if s.name == n)     # noqa: E731
tg, mean, mk = f.meta["top_gas"], f.mean_profile(), ff.marks(f)
water = sum(water_of(inp).values()) / 1e3                                  # t/h
charge = sum(inp[k] for k in (*ORES, "coke", "limestone")) + water
dry_gas = 1.0 - tg["v"] - tg.get("s", 0.0)                                 # gas analyses are given without steam

# ----------------------------------------------------------------------------- 2. furnace
with mid, st.container(border=True, height=760, key="p_mid"):
    views = ["Layers", "Gas flow", *f3.VIEWS, "Zones"] + (["Burden flow"] if flowing else [])
    if st.session_state.get("in_view") not in views:
        st.session_state["in_view"] = "Solid temp."
    st.session_state.setdefault("in_view", "Solid temp.")
    view = st.segmented_control("View", views, key="in_view", label_visibility="collapsed", required=True)
    st.session_state.setdefault("in_flat", False)
    solid = view in f3.VIEWS and not (view in ff.VIEWS and st.toggle("Flat section with values", key="in_flat"))
    if solid:
        st.plotly_chart(f3.furnace(f, view, height=600), width="stretch", theme=None, config=CONFIG, key="furnace3d")
        st.caption("Drag to turn, point to read the values. Grey surfaces: start (1200 °C) and end (1400 °C) of the cohesive zone.",
                   help="Layout of Shen et al., Metall. Mater. Trans. B 46 (2015) 432, Figs. 13-17. The 2D model is the same all around "
                        "the axis; the picture is its result turned about the axis. The part below the tuyeres is not calculated.")
    elif view == "Burden flow":
        st.plotly_chart(bf.figure(f, 620), width="stretch", theme=None, config=CONFIG, key="furnace_flow")
        st.caption("Ore and coke turn towards the raceway; molten iron and slag drip straight down.",
                   help="Contact surface of the liquid after Niu et al. (1996); its heat exchange is not fitted.")
    elif view == "Layers":
        if explicit:
            st.plotly_chart(lf.figure(f, 620), width="stretch", theme=None, config=CONFIG, key="furnace_layers")
        else:
            st.iframe(build_html(payload(case, f), compact=600), height=650)
        st.caption("These are the layers of the calculation, at one moment. Strokes: direction of the gas, the dot is where it comes from."
                   if explicit else "Layer heights follow the charge. " + (
                       "" if layered else "The slope is a drawing: the model calculates with " + (
                           "the average of flat layers. " if flowing or shen else "a mixed bed. ")) + "Gas lines are calculated. Yellow drops: iron, pink: slag.",
                       help="Slope at the stock line: mean of ore 35° and coke 30°, Yagi et al. (1982), Table 3. The hearth below the tuyeres is schematic.")
    else:
        lower = view == "Gas flow" and st.toggle("Enlarge the lower furnace", key="in_lower")
        notes = dict(charge=f"Charge<br>{charge:,.0f} t/h" + (f", water {water:.1f}" if water else ""),
                     gas=f"Top gas {tg['T'] - K0:.0f} °C<br>CO {100 * tg['x'] / dry_gas:.1f} %, CO2 {100 * tg['y'] / dry_gas:.1f} %"
                         + (f"<br>H2O {100 * (tg['v'] + tg['s']):.1f} %" if water else ""),
                     blast=f"Blast {inp['Fb']:,.0f} Nm³/min, {inp['T_blast'] - K0:.0f} °C, {21 + inp['O2_enrichment']:.1f} % O2"
                           + (f", coal {inp['pci']:,.0f} t/h" if inp["pci"] > 0 else ""))
        st.plotly_chart(ff.furnace(f, case, view, notes, height=560 if view == "Gas flow" else 640, lower=lower), width="stretch", theme=None, config=CONFIG, key="furnace")
        t1, t2 = (T - K0 for T in reduction_limits(f)) if view == "Zones" else (math.inf, math.inf)
        if view == "Gas flow":
            st.caption("Calculated gas streamlines, drawn evenly over the radius; the colour shows the speed. " + (
                "Gas enters from the raceway." if raceway_edge(f) is not None else "Here gas enters over the whole section, as in Muchi (1967); for a raceway choose "
                "*Burden flow and liquid* under *Across the radius*."), help="Speed between the particles at the local temperature and pressure. "
                "Compared with Fig. 9(b) of Shen et al. (2015) on the page Validation. The part below the tuyeres is schematic.")
        elif not math.isfinite(t1):
            st.caption("Calculated from the stock line to the tuyeres; top and hearth are schematic. "
                       "Point at the furnace to read the values.")
        else:
            st.caption(f"Mixed reduction, by gas and by carbon side by side: solid from {t1:.0f} " + (
                f"to {t2:.0f} °C" if math.isfinite(t2) else "°C") + (", so it goes on inside the cohesive zone." if t2 > T_SOFT - K0 else "."),
                help="Calculated: from where carbon removes 10 % of the oxygen until it removes 90 %." + ("" if settings.get("t_solution_loss") or shen else
                     " With the equations and heat data of Muchi (1967) the model gasifies all CO2 above 1000 °C at once, so the mixed zone is only a thin band."))
    if not f.meta["converged"]:
        h = f.meta["history"][-1]
        st.caption(f"Not fully settled: the temperature still moves by up to {max(h['dT'], h['dt']):.0f} K per step in one "
                   "cell. Read the results as approximate.")

# ----------------------------------------------------------------------------- 3. results
with right, st.container(border=True, height=760, key="p_out"):
    tabs = st.tabs(["Overview", "Temperature", "Composition", "Reduction", "Metal and slag", "Mass balance", "Heat balance", "Energy and CO2", "Production", "Coke rate"] + (["Ores"] if three else []))
    paper = load_paper_points(furnace) if is_base else None
    hb, zz = heat_balance(case, kin, f), zones(f)
    carbon = carbon_check(case0, inp, f)

    def compare(key):
        """Optional extra curves of one tab: (1D profile, paper points)."""
        c = st.columns(2)
        one = c[0].checkbox("1D model", key=f"cmp1_{key}", help="Dashed: the 1D model with the same inputs.")
        pts = c[1].checkbox("Points from the paper", key=f"cmpp_{key}", disabled=not paper,
                            help="Muchi (1967): calculated curves, not measured, for an even burden and with the heat data of 1967. "
                                                                                                "Only with the start values of this page.")
        prof = None
        if one:
            try:
                prof = solve1d(furnace, over_s)
                if prof.meta["status"] != "ok":
                    prof = None
            except Exception:  # noqa: BLE001
                prof = None
            if prof is None:
                st.caption("The 1D model finds no solution for these inputs.")
        return prof, (paper if pts else None)

    def chart(fig, key):
        st.plotly_chart(fig, width="stretch", theme=None, config=CONFIG, key=key)

    with tabs[0]:
        def values(q, fld, i, heat, zn, cs):
            b, rw = q.balance, raceway_summary(cs)
            hm, t = stream(b, "Hot metal"), fld.meta["top_gas"]
            return dict(hm=hm / 1e3, coke=1e6 * i["coke"] / hm, pci=1e6 * i["pci"] / hm,
                        flame=rw["T_flame"] - K0, Tm=cs["operation"]["T_tuyere_gas"] - K0, slag=1e3 * stream(b, "Slag") / hm,
                        eta=100 * t["y"] / (t["x"] + t["y"]), T=t["T"] - K0, fs=100 * float(fld.mean("fs")[-1]),
                        rd=100 * zn["rd"], dp=(fld.meta["p_bottom"] - float(case["top"]["p0_gauge"] + 1.0332) * 1e4) / 1e4,
                        wall=100 * heat["wall_share"], b2=q.basicity["B2"], Si=100 * q.hot_metal["Si"])
        now = values(comp, f, inp, hb, zz, case)
        if found:
            hm_, dc_ = stream(bal, "Hot metal"), 1e6 * base["coke"] / stream(comp0.balance, "Hot metal")
            st.markdown(f"**Calculated coke rate: {now['coke']:.0f} kg/t hot metal** ({inp['coke']:.1f} t/h) with {inp['Fb']:,.0f} Nm³/min of dry blast "
                        f"({6e4 * inp['Fb'] / hm_:,.0f} Nm³/t). Start case, from the journal: {dc_:.0f} kg/t.", help=(
                            "Both balances of the furnace, carbon and heat, close with these numbers. Nothing is fitted. Test on the two furnaces of Muchi (1967): within 2 % of the "
                            "measured coke with an even burden, 3 to 4 % too high with the settings of this page. Use it to compare cases more than as an exact number. The model "
                            "overrates what oil and coal replace and underrates the hot blast: README list 3n."))
            if not found["converged"]:
                h_ = found["history"][-1]
                st.warning(f"The search did not settle fully: carbon {100 * h_['carbon']:+.1f} %, heat {100 * h_['heat']:+.1f} %. Read the coke rate as approximate.")
        ref = None
        if not is_base:
            case_s, kin_s = load_case(furnace, start_over, start_kin)
            ref = values(comp0, f0, base, heat_balance(case_s, kin_s, f0), zones(f0), case_s)
            ref["dp"] = (f0.meta["p_bottom"] - (case0["top"]["p0_gauge"] + 1.0332) * 1e4) / 1e4
        spec = [("hm", "Hot metal", "t/h", 1), ("coke", "Coke rate", "kg/t", 0), ("pci", "PCI rate", "kg/t", 0),
                ("flame", "Flame temp.", "°C", 0), ("Tm", "Gas at tuyeres", "°C", 0), ("eta", "Gas use ηCO", "%", 1),
                ("T", "Top gas", "°C", 0), ("fs", "Ore reduced", "%", 1),
                ("rd", "Direct reduction", "%", 0), ("Si", "Si in hot metal", "%", 2), ("slag", "Slag rate", "kg/t", 0),
                ("b2", "Slag CaO/SiO2", "", 2), ("dp", "Pressure drop", "kg/cm²", 2),
                ("wall", "Wall heat loss", "%", 1)]
        if water:
            now.update(water=1e3 * water / now["hm"], h2o=100 * (tg["v"] + tg["s"]))
            ref.update(water=0.0, h2o=100 * f0.meta["top_gas"]["v"])
            spec += [("water", "Water in charge", "kg/t", 0), ("h2o", "H2O in top gas", "%", 1)]
        cards([(lab, f"{now[k]:,.{n}f}", u, f"start {ref[k]:,.{n}f}" if ref else "") for k, lab, u, n in spec])
        if water and not f.meta["converged"]:
            st.error("The calculation with this wet charge did not settle: do not use these numbers. Lower the moisture or raise "
                     "the charge temperature.")
        elif water and now["T"] < 100:
            st.warning(f"The top gas leaves at {now['T']:.0f} °C. Below about 100 °C water can condense in the gas cleaning; plants keep it above 100 to "
                       "150 °C (Rustagi et al., Tata Steel). The model does not calculate condensation.")
        c0 = carbon_check(case0, base, f0)["ratio"]
        rr = carbon["ratio"] / c0
        if found:
            pass                                    # coke and blast fit the ore by construction
        elif rr > 1.05:
            st.warning(f"Too little coke for this blast and ore: the furnace would burn {carbon['used'] / 1e3:.0f} t/h of "
                       f"carbon, coke and injected fuel supply {carbon['supplied'] / 1e3:.0f} t/h. Add coke or lower the blast.")
        elif rr < 0.95:
            st.warning(f"More coke than this blast burns: the furnace uses {carbon['used'] / 1e3:.0f} t/h of carbon, coke "
                       f"and injected fuel supply {carbon['supplied'] / 1e3:.0f} t/h. Lower the coke or raise the blast.")
        if not 2000 <= now["flame"] <= 2300:
            st.warning(f"The flame temperature is {now['flame']:.0f} °C; furnaces usually run at 2000 to 2300 °C. " + (
                "Raise the hot blast or oxygen, or lower the coal or moisture." if now["flame"] < 2000 else
                "Lower the hot blast or oxygen, or raise the coal or moisture."))
        chart(ff.profile(ff.FOR_VIEW[view], mean, mk, height=380), "ov")
        st.caption("The graph follows the view chosen in the middle. Hot metal, slag and basicity come from the element "
                   "balance of the inputs; the other values from the 2D model. Flame temperature and gas at the tuyeres: heat balance of the "
                   "burning zone. Direct reduction: share of the ore oxygen, above the tuyeres; per iron see tab Heat balance. Ore reduced: at tuyere level. Wall loss: % of the heat input." +
                   (" \"start\" is the value with the start values of this page." if ref else ""))
    with tabs[1]:
        o, p = compare("t")
        chart(ff.profile("temperature", mean, mk, o, p, 420), "t")
        chart(ff.profile("pressure", mean, {}, o, p, 300), "p")
    with tabs[2]:
        o, p = compare("g")
        chart(ff.profile("gas", mean, mk, o, p, 420), "g")
        if water:
            st.caption("H2O includes the steam of the charge, which thins the other gases at the top.")
        chart(ff.profile("phases", mean, mk, o, None, 360), "ph")
    with tabs[3]:
        o, p = compare("r")
        chart(ff.profile("reduction", mean, mk, o, p, 400), "r")
        chart(ff.reduction_rates(f, mk), "rr")
    with tabs[4]:
        changed = not is_base or any(not math.isclose(chem[k], chem0[k]) for k in chem) or T_hm is not None
        spec = [("Temperature", lambda q: q.T - K0, "°C", 0), ("Hot metal", lambda q: stream(q.balance, "Hot metal") / 1e3, "t/h", 1),
                ("Slag", lambda q: stream(q.balance, "Slag") / 1e3, "t/h", 1), ("CaO/SiO2", lambda q: q.basicity["B2"], "", 2),
                ("(CaO+MgO)/SiO2", lambda q: q.basicity["B3"], "", 2),
                ("(CaO+MgO)/ (SiO2+Al2O3)", lambda q: q.basicity["B4"], "", 2), ("S slag / hot metal", lambda q: q.LS, "", 0)]
        cards([(lab, f"{g(comp):,.{n}f}", u, f"start {g(comp0):,.{n}f}" if changed else "") for lab, g, u, n in spec])
        journal = case0["mass_balance"]["compositions"]
        if modern:
            d = modern_data()
            journal = dict(hot_metal={"Fe": 1 - sum(d["hot_metal"].values()), **d["hot_metal"]}, slag=d["slag"])

        def analysis(head, now_, start, paper_, digits):
            """One table: calculated now, start case, measured in the journal [mass %]."""
            cols = {"Calculated": now_, **({"Start": start} if changed else {}), ("Literature" if modern else "Journal"): paper_}
            return pd.DataFrame([{head: k, **{n: f"{100 * d[k]:.{digits}f}" if k in d else "–" for n, d in cols.items()}} for k in now_])
        c = st.columns(2)
        c[0].markdown("**Hot metal** (mass %)")
        c[0].dataframe(analysis("Element", comp.hot_metal, comp0.hot_metal, journal["hot_metal"], 3), hide_index=True, width="stretch")
        c[1].markdown("**Slag** (mass % of the analysed part)")
        c[1].dataframe(analysis("Oxide", comp.slag_analysed, comp0.slag_analysed, journal["slag"], 1), hide_index=True, width="stretch")
        for w in bal.meta.get("warnings", []):
            st.error(w)
        methods = ("Si: SiO gas from the ash of coke and coal, faster with a hotter flame. C: saturation. S: partition between slag and metal, "
                   "from slag composition, temperature and carbon. Mn: constant recovery. P: all of it. Slag: what remains of the charge. The analysed part is "
                   f"{100 * sum(comp.slag.values()):.0f} % of the slag; the rest is ash and losses the journal does not analyse. ")
        limits = ("How far to trust Si and S: README, list 3g. With a measured slag analysis, S of four furnaces is met within 16 %; with the "
                  "calculated slag the error is larger, up to 2 times for furnace D. Si of furnace D is met within 3 %. The Si level of a "
                  "furnace cannot be predicted, only its change. Slag basicity has no effect on Si here.")
        if modern:
            st.caption("**All start data here are assumed**: typical values of modern furnaces from several papers, not one real plant. " + methods +
                       "Literature: the modern furnaces themselves, which charge other ore, so the slag is not expected to match.", help=limits)
        else:
            st.caption("Hot metal: at the start values it equals the journal's analysis, because the relations are set to that point; only "
                       "the changes are calculated. " + methods + "Journal: Muchi (1967), Table 1, for the start case; for the slag this is "
                       "a real comparison.", help=limits)
    with tabs[5]:
        cards([("In", f"{bal.total_in / 1e3:,.1f}", "t/h", ""), ("Out", f"{bal.total_out / 1e3:,.1f}", "t/h", ""),
               ("Closure", f"{100 * bal.closure:.2f}", "%", "")])
        for w in bal.meta.get("warnings", []):
            st.error(w)
        fig = sankey_figure(bal)
        fig.update_layout(height=400, title=None, margin=dict(t=10, l=5, r=5, b=10), font=dict(size=12))
        chart(fig, "sk")
        st.markdown("**Balance of each compound** (t/h)")
        fk = pre + "iron"
        st.session_state.setdefault(fk, "Fe3O4 (mineral)")
        magnetite = st.segmented_control("FeO of the ores shown as", ["Fe3O4 (mineral)", "FeO (laboratory)"], key=fk, required=True, help=(
            "An ore analysis gives total iron and FeO.\n\n**Fe3O4**: all FeO is counted as part of magnetite (Fe3O4 = FeO + Fe2O3), an assumption: in "
            "sinter some of it sits in calcium ferrite.\n\n**FeO**: as the laboratory reports it. The iron is the same in both.")) != "FeO (laboratory)"
        rows_ = compound_balance(bal, magnetite)
        t_h = lambda v: "–" if v is None or abs(v) < 0.5 else f"{v / 1e3:,.2f}"     # noqa: E731
        short = {"Coke": "Coke ash", "PCI (coal)": "PCI ash", "Scrap (Fe)": "Scrap", "Dust": "Top gas dust"}
        st.dataframe(pd.DataFrame([{"In": q["compound"], "Total in": t_h(q["total_in"]), **{short.get(n, n): t_h(v) for n, v in q["inputs"].items()}}
                                   for q in rows_]), hide_index=True, width="stretch", height=388)
        zero = lambda v: "" if v is None else "0.00" if abs(v) < 0.5 else f"{v / 1e3:+,.2f}"     # noqa: E731
        st.dataframe(pd.DataFrame([{"Out": q["compound"], "Total out": t_h(q["total_out"]), **{short.get(n, n): t_h(v) for n, v in q["outputs"].items()},
                                    "Out - in": zero(q["difference"]), "Out / in %": "" if q["closure"] is None else f"{100 * q['closure']:.1f}",
                                    "Used up / formed": zero(q["converted"])} for q in rows_]), hide_index=True, width="stretch", height=388)
        used_up = -sum(q["converted"] for q in rows_ if q["compound"] in IRON[:3]) / 1e3
        formed = next(q["converted"] for q in rows_ if q["compound"] == "Fe") / 1e3
        st.caption(f"The furnace turns {used_up:,.1f} t/h of iron oxides into {formed:,.1f} t/h of iron; the rest is oxygen that leaves with the gas. "
                   "So the iron compounds do not balance one by one, total iron does. FeO forms and disappears inside the furnace: tab Reduction. "
                   "Hot metal: its Si and Mn are given as SiO2 and MnO. The top gas carries these compounds only as dust.",
                   help="CaO and MgO of the limestone are charged as carbonates; here only the oxide counts. Iron goes to the slag only if FeO in slag is typed in on the left. The dust is fixed at the "
                        "value of the journal. Assumptions: README, list 3k.")
        if is_base:
            st.markdown("**The same inputs against the measured hot metal and slag of the journal** (t/h)")
            st.dataframe(pd.DataFrame([{"Compound": q["compound"], "In": t_h(q["total_in"]), "Out, measured": t_h(q["total_out"]),
                                        "Out - in": zero(q["difference"]), "Out / in %": f"{100 * q['closure']:.1f}"}
                                       for q in measured_check(case0, bal)]), hide_index=True, width="stretch")
            st.caption("The table above closes because the slag is calculated as what remains. This one is the real test: Muchi (1967), Table 4, observed, with "
                       "the slag analysis of Table 1. MnO of the slag is not analysed there. "
                       "MgO is 0.4 t/h short: about the same tonnes as SiO2 and CaO, but of a much smaller total.", help="The ore and slag analyses of the "
                       "journal do not agree in MgO. Slag rate, limestone, coke ash and dust cannot explain it: README, list 3k.")
        c = st.columns(2)
        slag = {**bal.slag_comp, "not analysed": max(1 - sum(bal.slag_comp.values()), 0)}
        for col, name, comp in ((c[0], "Top gas, dry [vol %]", bal.top_gas), (c[1], "Slag [mass %]", slag)):
            col.dataframe(pd.DataFrame([{name: k, "%": round(100 * v, 1)} for k, v in comp.items()]), hide_index=True,
                          width="stretch")
        st.dataframe(pd.DataFrame(bal.table())[["stream", "side", "t_per_h", "pct_of_side"]].round(2).rename(columns={
            "stream": "Stream", "side": "In/out", "t_per_h": "t/h", "pct_of_side": "%"}), hide_index=True, width="stretch")
        st.caption("Outputs are calculated from the inputs by element balances, so the total closes. The top gas here can "
                   "differ from the 2D model when coke, ore and blast do not fit together.")
    with tabs[6]:
        cards([("Heat in", f"{hb['total_in']:,.0f}", "GJ/h", ""), ("Heat out", f"{hb['total_out']:,.0f}", "GJ/h", ""),
               ("Closure", f"{100 * hb['closure']:.2f}", "%", "")])
        if true_heat:
            whole = furnace_balance(case, kin, f, {k: v * stream(bal, "Hot metal") for k, v in metal.hot_metal.items()}, metal.T, slag=stream(bal, "Slag"))
            st.markdown("**From the stock line to the tuyeres**")
        chart(ff.heat_sankey(hb), "hb")
        st.dataframe(pd.DataFrame([{"Reaction": k, "Heat absorbed [GJ/h]": round(v, 1),
                                    "% of heat in": round(100 * v / hb["total_in"], 1)}
                                   for k, v in hb["reactions"].items()]), hide_index=True, width="stretch")
        st.caption("Percentages are shares of the total heat input. Between stock line and tuyere level, above 25 °C. "
                   "Negative: the reaction releases heat. Combustion at "
                   "the tuyeres and the hearth are outside the model" + ("." if shen or true_heat else ", and so is the heat of fusion."))
        st.markdown("**Iron reduced directly by carbon or indirectly by gas**")
        dr = iron_reduction(case, kin, f, stream(bal, "Hot metal"))
        t_ = stream(bal, "Hot metal") / 1e3
        cards([("Iron reduced directly", f"{100 * dr['share']:.0f}", "% of the iron", ""), ("Heat it absorbs", f"{dr['heat'] / t_:,.2f}", "GJ/t", ""),
               ("Carbon it uses", f"{dr['carbon'] / t_:,.0f}", "kg/t", ""), ("10 % more of the iron", f"{dr['per_10']:+.2f}", "GJ/t", "")])
        st.dataframe(pd.DataFrame([{"FeO to Fe": ROUTES[k], "% of iron": f"{100 * v['iron']:.1f}", "Heat [GJ/h]": f"{v['heat']:,.1f}",
                                    "Heat [GJ/t]": f"{v['heat'] / t_:,.2f}", "Carbon [kg/t]": f"{v['carbon'] / t_:,.0f}"} for k, v in dr["routes"].items()]),
                     hide_index=True, width="stretch")
        st.caption("Direct reduction absorbs heat (2.89 GJ per t of iron), reduction by CO releases a little (0.20). The last card: heat for the reactions when another "
                   "10 % of the iron is reduced by carbon instead of CO. The furnace needs more than that, because the extra coke also makes more and hotter top gas.",
                   help=f"Counted per iron, with the FeO that is reduced in the hearth. *Direct reduction* in Overview is another number, {now['rd']:.0f} %: per ore oxygen, "
                        "above the tuyeres only. Heats at 25 °C, so they differ from the reaction table above. Literature: about 45 % typical, 35 to 40 % the practical "
                        "minimum (Processes 13 (2025) 1702; basis not stated there). The heat data of 1967 give a higher share than the setting *Corrected*. Ratio, heat and coke rate together: README, list 3o.")
        if true_heat:
            st.markdown("**The whole furnace, from blast and charge to the tap hole**")
            rest, lost = whole["remainder"], whole["outputs"]["Wall loss above the tuyeres"]
            cards([("Heat in", f"{whole['total_in']:,.0f}", "GJ/h", ""), ("Left for losses below the tuyeres", f"{rest:,.0f}", "GJ/h", ""),
                   ("All heat losses", f"{100 * (rest + lost) / whole['total_in']:.1f}", "% of heat in", "")])
            rows_ = [{"": side, "Heat": k, "GJ/h": round(v, 1), "MJ/t hot metal": round(1e6 * v / whole["hot_metal"]), "% of heat in": round(100 * v / whole["total_in"], 1)}
                     for side, d in (("In", whole["inputs"]), ("Out", {**whole["outputs"], "Left for losses below the tuyeres": rest})) for k, v in d.items()]
            st.dataframe(pd.DataFrame(rows_), hide_index=True, width="stretch", height=36 * len(rows_) + 38)
            if rest < -0.06 * whole["total_in"]:
                st.warning(f"This furnace is {-rest:,.0f} GJ/h short of heat: the coke, blast and gas use calculated here cannot bring metal and slag to tapping "
                           "temperature. More coke, a hotter blast or a better use of the gas would be needed.")
            st.caption("What is left is a result, not an input. It should be positive and a few % of the heat in; a shortage of up to about 5 % is within the accuracy of the data.",
                       help="With the operating data of Muchi (1967) it is slightly negative: his own data leave less heat for losses than his formula for the wall "
                            "loss, Eq. (106), asks for. README, list 3l.")
    with tabs[7]:
        en_, en0 = energy_and_co2(case, bal), energy_and_co2(case0, comp0.balance)
        moved = any(abs(en_[k] - en0[k]) > 1e-6 for k in ("gross", "net", "direct", "total"))
        cards([(lab, f"{en_[k]:,.{n}f}", u, f"start {en0[k]:,.{n}f}" if moved else "") for lab, k, u, n in (
            ("CO2 in top gas", "direct", "kg/t", 0), ("CO2 if the CO is burnt too", "total", "kg/t", 0), ("Energy in", "gross", "GJ/t", 1),
            ("Left in top gas", "top_gas_energy", "GJ/t", 1), ("Net energy use", "net", "GJ/t", 1))])
        st.caption("Per t of hot metal, blast furnace only. Net energy use = energy in - heating value of the top gas.", help=(
            "Calculated from the inputs by the element balance (tab Mass balance): all coke, coal and oil charged is counted as used. Coke making, "
            "sintering, stoves, oxygen making and electricity are not counted. Assumptions: README, list 3m."))
        if not found and not 0.95 <= carbon["ratio"] / carbon_check(case0, base, f0)["ratio"] <= 1.05:
            st.warning("Coke, blast and ore do not fit together here (see Overview), so do not compare the net energy or the CO2 in the top gas with the "
                       "start. More coke with the same blast makes more CO instead of CO2: both numbers then fall although more fuel is used.")
        c = st.columns(2)
        t_ = en_["hot_metal"] / 1e3
        c[0].markdown("**Energy**")
        c[0].dataframe(pd.DataFrame([{"": k, "GJ/t": f"{v:,.2f}", "GJ/h": f"{v * t_:,.0f}"} for k, v in (
            *en_["energy"].items(), ("Energy in", en_["gross"]), ("Left in top gas (CO, H2)", -en_["top_gas_energy"]), ("Net energy use", en_["net"]))]),
            hide_index=True, width="stretch")
        c[1].markdown("**Where the CO2 comes from**")
        c[1].dataframe(pd.DataFrame([{"Carbon of": k, "kg CO2/t": f"{v:,.0f}", "t CO2/h": f"{v * t_ / 1e3:,.1f}"} for k, v in (
            *en_["sources"].items(), ("Total, CO burnt too", en_["total"]))]), hide_index=True, width="stretch")
        st.markdown("**CO2 against the journal** (kg CO2 per t of hot metal)")
        ref_ = journal_co2(case0, observed=True)
        rows_ = [("Journal, measured", ref_), ("Journal, calculated", journal_co2(case0)), ("Element balance, these inputs", en_),
                 ("2D model, these inputs", model2d_co2(f, en_["hot_metal"]))]
        gap_ = lambda v, k: "" if v is ref_ else f"{100 * (v[k] / ref_[k] - 1):+.1f} %"     # noqa: E731
        st.dataframe(pd.DataFrame([{"": n, "CO2 in top gas": f"{v['direct']:,.0f}", "Difference": gap_(v, "direct"), "If the CO is burnt too": f"{v['total']:,.0f}",
                                    "Difference ": gap_(v, "total"), "Gas use ηCO %": f"{100 * v['eta']:.1f}"} for n, v in rows_]), hide_index=True, width="stretch")
        st.caption(("The inputs are no longer those of the journal, so the differences also show the effect of your changes. " if inp != base else "") +
                   f"Journal: Muchi (1967), Table 4. For comparison, the IPCC (2006) default for blast furnace iron is {1000 * IPCC_IRON:,.0f} kg/t.",
                   help="Measured: the top gas analysis is from the table; the gas flow follows from the nitrogen of the blast. The IPCC value is Table 4.1 of Vol. 3, "
                        "an average of plants, not of this furnace.")
    with tabs[8]:
        st.caption("What a plant works out from its own weights and top gas analysis. No result of the 2D furnace changes.")
        st.markdown("**Measured top gas** (dry)")
        go_ = case0["mass_balance"]["outputs"]["top_gas_observed"]
        c = st.columns(4)
        lab_gas = {k: num(c[i], f"pg_{k}", f"{k} (%)", 100 * go_[k], 0, 100, 0.1) / 100 for i, k in enumerate(("CO", "CO2", "H2"))}
        T_gas = K0 + num(c[3], "pg_T", "Temp. (°C)", TOP_GAS_MEASURED, 25, 900, 10, "%.0f")
        st.caption("Start values: measured in the journal for the start inputs. If you change the charge or the blast, type in the gas measured with them.")
        try:
            o2_ = 0.21 + inp["O2_enrichment"] / 100
            air = blast_from_gas(bal, lab_gas, inp["Fb"], o2_)
            use = {"Measured gas": heat_use(case, bal, measured_state(bal, lab_gas, T_gas, inp["Fb"], o2_), metal.T, t0 + K0),
                   "Gas of the 2D model": heat_use(case, bal, model_state(bal, tg), metal.T, t0 + K0)}
        except ValueError as exc:
            st.error(f"This gas cannot be calculated: {exc}.")
        else:
            loss_, t_ = iron_loss(bal), stream(bal, "Hot metal") / 1e3
            meas = use["Measured gas"]
            st.markdown("**Blast that really enters**")
            cards([("Blast typed in" if not found else "Blast calculated", f"{inp['Fb']:,.0f}", "Nm³/min", ""), ("Blast from the gas", f"{air['blast']:,.0f}", "Nm³/min", ""),
                   *([] if found else [("Air leakage", f"{100 * air['leak']:+.1f}", "% of the blast", "")]),
                   ("Top gas, dry", f"{air['gas'] / t_:,.0f}", "Nm³/t", "")])
            if found:
                st.caption("Air leakage needs the blast of the blower: set *Coke and blast* to *Typed in*.")
            elif air["leak"] < -0.05:
                st.warning("The gas holds clearly more nitrogen than the blast typed in can bring. Check the gas analysis, the blast and the coke.")
            elif air["leak"] < 0:
                st.caption("Below zero: the gas holds slightly more nitrogen than the blast brings, so these data show no leakage.")
            st.caption("From the carbon and nitrogen balance. Small results mean little: 0.5 points more or less CO2 move the leakage by about 2 points.")
            st.markdown("**Use of heat, carbon and hydrogen**")
            st.dataframe(pd.DataFrame([{"%": lab, **{n: "–" if u[k] is None else f"{100 * u[k]:.1f}" for n, u in use.items()}} for lab, k in (
                ("Heat used", "K_heat"), ("Heat of the carbon used", "K_carbon"), ("Gas use ηCO", "eta_CO"), ("Hydrogen use ηH2", "eta_H2"))]), hide_index=True, width="stretch")
            st.caption("Heat used: share of the heat in that does not leave with the top gas or as heat loss. Heat of the carbon: what the burnt carbon gave, compared with burning all of "
                       "it to CO2. Hydrogen use follows from a small difference: 0.5 points of H2 move it by 9 to 16 points.", help=(
                           "Heat used is defined as in the Chinese heat balance of the blast furnace, which gives about 90 % by this method. Definitions and assumptions: README, list 3p."))
            if not meas["H2_fits"]:
                st.warning("The gas holds more hydrogen than blast moisture, oil and coal bring in: check H2.")
            if meas["losses"] < 0:
                st.warning(f"The measured gas leaves {-meas['losses']:,.0f} GJ/h too little heat for metal, slag and reactions. These data do not fit together.")
            short = -use["Gas of the 2D model"]["losses"]
            if short > 0:
                st.caption(f"2D model: its top gas is so hot or so rich in CO that {short:,.0f} GJ/h are missing for the needs of the furnace, so *Heat used* has no meaning." + (
                    "" if true_heat else " The heat data of 1967 give the furnace about 19 % heat from nowhere; *Heat data: Corrected* comes closer."))
            rows_ = [(side, k, [u[d][k] for u in use.values()]) for side, d in (("In", "inputs"), ("Used", "useful")) for k in meas[d]]
            rows_ += [("Lost", lab, [u[k] for u in use.values()]) for lab, k in (("Top gas", "top_gas"), ("Heat losses", "losses"))]
            st.dataframe(pd.DataFrame([{"": side, "Heat [GJ/h]": k, **{n: f"{v:,.1f}" for n, v in zip(use, vs)}} for side, k, vs in rows_]),
                         hide_index=True, width="stretch", height=36 * len(rows_) + 38)
            st.markdown("**Where the elements go** (% of each element)")
            cards([("Iron in hot metal", f"{100 * loss_['recovery']:.1f}", "%", ""), ("Lost to slag", f"{loss_['slag']:.1f}", "kg Fe/t", ""),
                   ("Lost to dust", f"{loss_['dust']:.1f}", "kg Fe/t", "")])
            st.dataframe(pd.DataFrame([{"Element": e, **{n: "–" if v < 5e-5 else f"{100 * v:.1f}" for n, v in q.items()}} for e, q in distribution(bal).items()]),
                         hide_index=True, width="stretch")
            st.caption("Dust: amount and analysis of the journal, fixed." + ("" if inp.get("slag_FeO") else " Iron in the slag is zero until you type in *FeO in slag* (left, Hot metal and sulphur)."))
    with tabs[9]:
        st.markdown("**What moves the coke rate**")
        st.caption("One factor changed at a time; the 2D model then looks again for the coke and the blast that close the carbon and the heat balance.")
        lit = literature()

        def factor_table(rows, coke0):
            """rows: results of solve_factor; coke0: coke rate they are compared with [kg/t]."""
            kg = lambda v: f"{v:+.0f}" if abs(v) >= 0.5 else "0"      # noqa: E731
            out = []
            for q in sorted(rows, key=lambda q: -abs(q.get("change", 0.0))):
                e = lit.get(q["factor"])
                ref_kg = sorted(v * (coke0 / 100 if e["unit"] == "%" else 1.0) for v in e["range"]) if e else None
                out.append({"Factor": FACTORS[q["factor"]][0], "Change": FACTORS[q["factor"]][1],
                            "Coke, model (kg/t)": "not possible here" if "error" in q else kg(q["change"]) + ("" if q["converged"] else " (not settled)"),
                            "%": "" if "error" in q else f"{q['percent']:+.1f}",
                            "Literature (kg/t)": "–" if e is None else " to ".join(dict.fromkeys(kg(v) for v in ref_kg))})
            st.dataframe(pd.DataFrame(out), hide_index=True, width="stretch", height=36 * len(out) + 38)

        file_ = Path(__file__).resolve().parent.parent / "results" / "coke_factors.csv"
        if found:
            st.markdown(f"**Your inputs**, {now['coke']:.0f} kg/t")
            wk_, tag = pre + "factors", coke_key
            if st.button("Calculate for these inputs", key="go_factors", help="11 factors, each a new search with the 2D model: about 3 to 4 minutes, much longer with "
                         "calculated layers. The results stay until you change an input."):
                st.session_state[wk_] = tag
            if st.session_state.get(wk_) == tag:
                own = CokeRate(inp, case, kin, f, metal, {}, found["loss"], found["converged"])
                kw_ = dict(ref=ref_hm, T_hot_metal=None if T_hm is None else T_hm + K0, **chem)
                bar, rows_ = st.progress(0.0, "Starting..."), []
                for n_, k in enumerate(FACTORS):
                    bar.progress(n_ / len(FACTORS), f"{FACTORS[k][0]} ({n_ + 1} of {len(FACTORS)})")
                    rows_.append(coke_factor(furnace, tag, k, own, case_hm, kw_, with_equations, prepare))
                bar.empty()
                factor_table(rows_, now["coke"])
        else:
            st.caption("For your own inputs: set *Coke and blast* to *Calculated* on the left, then press the button that appears here.")
        if file_.exists():
            d = pd.read_csv(file_)
            d = d[d.furnace == furnace]
            if len(d):
                st.markdown(f"**Start case**, {d.base.iloc[0]:.0f} kg/t" + (" (calculated before, with one mixed bed" + (", not from your inputs)" if not is_base or found else ")")))
                factor_table(d.to_dict("records"), d.base.iloc[0])
        st.caption("Fe of the ore and ash of the coke: limestone follows, so the slag keeps its CaO/SiO2. Slag: more of the same slag, without more limestone. Limestone: "
                   "raw stone instead of the same CaO in the ore. Top pressure has no effect because the reaction rates of this setting do not depend on pressure.",
                   help="Literature: rules of thumb for other furnaces, IspatGuru (S. K. Sarna); slag and limestone: Bhagat, EESI-2011; hot blast also, and heat losses: Kornilov et al. "
                        "(2026). Assumptions: README, list 3q.")
        st.markdown("**Trust the direction and rough size, not the exact numbers.** The model underrates the hot blast and overrates coal and raw limestone, so do not use it to decide on PCI.")
        st.caption("Direct reduction is a result, not an input. When a less reducible ore raises it by 10 % of the iron, the coke rate rises by 57 (furnace A) to 66 kg/t (furnace D): README, list 3o.")
    if three:
        with tabs[10]:
            used = [k for k in ORES if k in f.meta["ores"]]
            chart(ff.ore_reduction(mean, used, mk, 420), "ores")
            at_ = lambda name, T: 100 * float(np.interp(T + K0, mean["t"], mean[name]))     # noqa: E731
            total = sum(inp[k] for k in ORES)
            ore_rows = {"Share of the ore (%)": lambda k: 100 * inp[k] / total, "Share of the iron (%)": lambda k: 100 * f.meta["ores"][k],
                        "Reduced at 800 °C (%)": lambda k: at_(f"fs_{k}", 800), "Reduced at 1000 °C (%)": lambda k: at_(f"fs_{k}", 1000),
                        "CaO brought in (t/h)": lambda k: inp[k] * materials["compositions"][k]["CaO"],
                        "SiO2 brought in (t/h)": lambda k: inp[k] * materials["compositions"][k]["SiO2"],
                        "Factor on the rate constant": lambda k: rate_factor(materials["compositions"][k], materials["ores"][k]["porosity"], materials["ores"][k]["RI"])}
            st.dataframe(pd.DataFrame({heads_[k]: [f"{g(k):.2f}" if "Factor" in lab else f"{g(k):.1f}" for lab, g in ore_rows.items()] for k in used},
                                      index=list(ore_rows)), width="stretch")
            if hold is not None:
                st.caption(f"Limestone for CaO/SiO2 {hold:.2f}: **{inp['limestone']:.1f} t/h**" + (
                    ". The charge is already more basic than that." if inp["limestone"] == 0 else "."))
            st.caption("The factor makes the calculated laboratory test agree with the RI; 1 is the rate constant of Muchi (1967). "
                       "All ores melt at the same temperature.", help="Assumptions and limits: README, list 3i. No furnace data confirm the separate reduction of the ores.")
    st.download_button("Download 2D results (CSV)", lambda: f.to_frame().to_csv(index=False).encode(),
                       "field_2d.csv", key="dl")
