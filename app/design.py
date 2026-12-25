"""Page "Design": burden, flux, blast, gas, slag and coke rate for the hot metal asked for (bfmodel/design.py).

Only element and heat balances, no 2D model, so the results follow every change at once. It has its own inputs.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd
import plotly.graph_objects as go
import streamlit as st

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from bfmodel.design import design, gas_limit, start_values, with_process  # noqa: E402
from bfmodel.massbalance import basicity  # noqa: E402
from bfmodel.moisture import moisture_data  # noqa: E402
from bfmodel.flows import balance_table  # noqa: E402
from bfmodel.operating import ORES  # noqa: E402
from bfmodel.plotmass import flow_figure, sankey_figure  # noqa: E402

PRE = "in_design_"
NAMES = {"sinter": "Sinter", "lump_ore": "Lump ore", "pellet": "Pellet", "scrap": "Scrap", "limestone": "Limestone", "coke": "Coke (dry)", "pci": "Coal (PCI)", "oil": "Oil", "water": "Water in the charge"}
case, start = start_values()
p0 = start["process"]


@st.cache_data(show_spinner=False, max_entries=20)
def rd_curve(spec: str):
    """Coke rate against r_d: from the heat balance, and the least coke that gives enough gas."""
    s, out = json.loads(spec), []
    for i in range(7):
        r = 0.30 + 0.05 * i
        q = with_process(s, r_d=r)
        row = [r, None, None]
        for j, f in ((1, lambda: design(case, q).rates["coke"]), (2, lambda: gas_limit(case, q))):
            try:
                row[j] = f()
            except ValueError:
                pass
        out.append(row)
    return out


def num(where, label, key, value, lo, hi, step, fmt="%.0f", help=None):
    st.session_state.setdefault(PRE + key, float(value))
    return where.number_input(label, float(lo), float(hi), step=float(step), format=fmt, key=PRE + key, help=help)


def table(rows, head):
    st.dataframe(pd.DataFrame(rows, columns=head), hide_index=True, width="stretch", height=35 * (len(rows) + 1) + 3)


left, right = st.columns([1.0, 1.9], gap="small")
with left, st.container(border=True, key="d_in"):
    c = st.columns([2, 1], vertical_alignment="center")
    c[0].markdown("**Design for 1 t of hot metal**", help="You give the hot metal and the materials; the page calculates how much of each is needed. "
                  "The start values are typical values from the literature, not a real furnace.")
    if c[1].button("Reset", key="design_reset", width="stretch"):
        for k in [k for k in st.session_state if str(k).startswith((PRE, "design_table"))]:
            del st.session_state[k]
    c = st.columns(2)
    output = num(c[0], "Hot metal (t/day)", "production", start["production"], 1, 20000, 100)
    st.session_state.setdefault(PRE + "mode", "Calculated")
    typed = c[1].segmented_control("Coke rate", ["Calculated", "Typed in"], key=PRE + "mode", required=True, help=(
        "**Calculated**: the coke rate at which the heat balance leaves exactly the heat losses given below.\n\n"
        "**Typed in**: your coke rate from experience; the heat balance then shows if it fits.")) == "Typed in"
    coke = num(st, "Coke rate (kg dry coke/t)", "coke", 400, 100, 1500, 5) if typed else None

    st.markdown("**From experience**")
    c = st.columns(2)
    r_d = num(c[0], "Direct reduction r_d (%)", "r_d", 100 * p0["r_d"], 0, 100, 1, help="Share of the iron whose last oxygen is taken by carbon, hearth included. Typical 45 %, "
              "practical minimum 35 to 40 % (Processes 13 (2025) 1702).") / 100
    basic = num(c[1], "Slag CaO/SiO2", "basicity", p0["basicity"], 0.5, 2.0, 0.01, "%.2f")
    eta = num(c[0], "Hydrogen use (%)", "eta_H2", 100 * p0["eta_H2"], 0, 90, 1, help="Share of the hydrogen that leaves as steam. Yagi & Muchi (1970) use 20, 30 and 42 %.") / 100
    loss = num(c[1], "Heat losses (MJ/t)", "loss", p0["heat_loss"], 0, 3000, 10, help="Wall and hearth. Eq. (106) of Muchi (1967) gives 377 (furnace A) and 477 (D).") if not typed else p0["heat_loss"]
    T_top = num(c[0], "Top gas (°C)", "T_top", p0["T_top"] - 273.15, 50, 500, 5)
    T_hm = num(c[1], "Hot metal (°C)", "T_hm", p0["T_hot_metal"] - 273.15, 1350, 1600, 5)

    st.markdown("**Blast and injection**")
    c, b0 = st.columns(2), start["blast"]
    blast = dict(T=num(c[0], "Hot blast (°C)", "T_blast", b0["T"] - 273.15, 600, 1350, 10) + 273.15, humidity=num(c[1], "Moisture (g/Nm³)", "humidity", b0["humidity"], 0, 80, 1),
                 pci=num(c[0], "Coal, PCI (kg/t)", "pci", b0["pci"], 0, 300, 5), oil=num(c[1], "Oil (kg/t)", "oil", b0["oil"], 0, 150, 5),
                 O2_enrichment=num(c[0], "Added oxygen (points)", "O2", b0["O2_enrichment"], 0, 15, 0.5, "%.1f"))

    with st.expander("Hot metal"):
        c, h = st.columns(3), start["hot_metal"]
        metal = dict(C=num(c[0], "C (%)", "C", 100 * h["C"], 3, 6, 0.05, "%.2f") / 100, Si=num(c[1], "Si (%)", "Si", 100 * h["Si"], 0, 3, 0.05, "%.2f") / 100,
                     S=num(c[2], "S (%)", "S", 100 * h["S"], 0, 0.3, 0.005, "%.3f") / 100)
        st.caption("Mn, P, V, Ti and Nb follow from the charge and the element distribution below. Fe is the rest.")
    with st.expander("Ores, scrap, coke and limestone"):
        c = st.columns(3)
        mix = {k: num(c[j], f"{NAMES[k]} (%)", "mix_" + k, start["mix"][k], 0, 100, 5) for j, k in enumerate(ORES)}
        scrap = num(st, "Scrap (kg/t)", "scrap", start["scrap"], 0, 500, 5, help="Counted as pure iron. It needs no reduction, only heat to melt.")
        st.caption("Shares of the ore burden, scaled to 100 %. Analyses in % of the dry material:")
        a = start["analyses"]
        cols = list(dict.fromkeys(e for k in (*ORES, "coke", "limestone") for e in a[k]))
        if "design_table" not in st.session_state:          # first visit, or back from another page: show the last numbers again
            st.session_state["design_base"] = st.session_state.get("design_table_last", pd.DataFrame(
                {NAMES[k]: {e: 100 * a[k][e] if e in a[k] else None for e in cols} for k in (*ORES, "coke", "limestone")}))
        edited = st.data_editor(st.session_state["design_base"], key="design_table", width="stretch")
        st.session_state["design_table_last"] = edited
        analyses = {k: {e: float(v) / 100 for e, v in edited[NAMES[k]].items() if pd.notna(v)} for k in (*ORES, "coke", "limestone")}
        st.session_state.setdefault(PRE + "wet", False)
        wet = st.checkbox("Typical moisture of the charge (assumed)", key=PRE + "wet", help="Amounts stay dry; the water is added and has to be evaporated.")
    with st.expander("Element distribution and dust"):
        st.caption("Share that goes to the hot metal, after the dust. The rest goes to the slag. All are assumptions; V and Nb count only if the ores hold V2O5 and Nb2O5 (table above).")
        c, shares = st.columns(3), start["to_metal"]
        to_metal = {e: num(c[j % 3], f"{e} (%)", "to_" + e, 100 * v, 90 if e == "Fe" else 0, 100, 0.05 if e == "Fe" else 1, "%.2f" if e == "Fe" else "%.1f") / 100
                    for j, (e, v) in enumerate(shares.items())}
        c = st.columns(2)
        S_gas = num(c[0], "S to the top gas (%)", "S_gas", 100 * p0["S_to_gas"], 0, 50, 1, help="The S of the hot metal is given above; what is left goes to the slag.") / 100
        dust = num(c[1], "Dust (kg/t)", "dust", p0["dust"], 0, 100, 1)

spec = {**start, "production": output, "mix": mix, "scrap": scrap, "hot_metal": metal, "blast": blast, "analyses": analyses, "to_metal": to_metal, "moisture": moisture_data() if wet else {},
        "process": {**p0, "r_d": r_d, "eta_H2": eta, "basicity": basic, "heat_loss": loss, "T_top": T_top + 273.15, "T_hot_metal": T_hm + 273.15, "S_to_gas": S_gas, "dust": dust}}

with right, st.container(border=True, key="d_out"):
    try:
        if not sum(mix.values()):
            raise ValueError("give at least one ore")
        d = design(case, spec, coke)
    except (ValueError, ZeroDivisionError) as exc:
        st.error(f"No design for these inputs: {exc}.")
        st.stop()
    b, u = d.balance, d.heat
    day = output / 1000.0                                    # kg/t -> t/day
    gas_nm3 = b.meta["F0"]
    c = st.columns(5)
    c[0].metric("Coke rate (kg/t)", f"{d.rates['coke']:.0f}")
    c[1].metric("Ore (kg/t)", f"{sum(d.rates[k] for k in ORES):.0f}")
    c[2].metric("Dry blast (Nm³/t)", f"{d.blast:.0f}")
    c[3].metric("Top gas (Nm³/t)", f"{gas_nm3:.0f}", help="Dry")
    c[4].metric("Slag (kg/t)", f"{d.slag:.0f}")

    notes = []
    if d.eta_w > d.eta_eq:
        notes.append(f"**r_d is too low for this coke rate.** The indirect reduction would need {100 * d.eta_w:.1f} % of the CO and hydrogen, but at 950 °C at most "
                     f"{100 * d.eta_eq:.1f} % can react. Raise r_d or the coke rate.")
    if typed and d.losses < 0:
        notes.append(f"**Not enough heat:** {-d.losses:.0f} MJ/t is missing even without heat losses. Raise the coke rate or lower r_d.")
    if d.lime_free:
        notes.append(f"**The ores are already too basic:** without any limestone the slag has CaO/SiO2 {basicity(d.balance.slag_comp)['B2']:.2f}. Use less sinter for {basic:.2f}.")
    for n in notes:
        st.warning(n)
    if not notes:
        text = f"Coke rate and r_d fit together: the indirect reduction needs {100 * d.eta_w:.1f} % of the CO and hydrogen, at 950 °C {100 * d.eta_eq:.1f} % can react."
        st.markdown(text + (f" Heat left for the losses: {d.losses:.0f} MJ/t (furnaces A and D of Muchi 1967: 377 and 477)." if typed else ""))

    t1, t2, t6, t5, t3, t4 = st.tabs(["Materials", "Products", "Material balance", "Elements", "Heat and carbon", "Coke rate and r_d"])
    with t1:
        table([(NAMES[k], round(v, 1), round(v * day)) for k, v in d.rates.items() if v > 0], ["Material", "kg/t hot metal", "t/day"])
        st.markdown(f"Dry blast **{d.blast * output / 1440:.0f} Nm³/min** at {blast['T'] - 273.15:.0f} °C. Flame temperature about {d.T_flame - 273.15:.0f} °C.")
    with t2:
        c = st.columns(3)
        with c[0]:
            st.markdown(f"**Hot metal**, {output:.0f} t/day")
            table([(k, round(100 * v, 3)) for k, v in d.hot_metal.items()], ["Element", "%"])
        with c[1]:
            st.markdown(f"**Slag**, {d.slag * day:.0f} t/day")
            table([(k, round(100 * v, 2)) for k, v in b.slag_comp.items() if v > 0] + [("CaO/SiO2", round(basicity(b.slag_comp)["B2"], 2))], ["Compound", "%"])
        with c[2]:
            st.markdown(f"**Top gas**, {gas_nm3 * output / 24:,.0f} Nm³/h dry")
            table([(k, round(100 * v, 1)) for k, v in b.top_gas.items()], ["Gas", "% dry"])
            st.markdown(f"CO use {100 * u['eta_CO']:.1f} %, dust {dust:.0f} kg/t.")
        lost = next((s.mass for s in b.streams if s.name == "Not analysed"), 0.0)
        st.caption(f"Slag counts only the analysed oxides and sulphur. {lost:.0f} kg/t of the charge has no analysis (loss on ignition and others) and is left out.")
    with t6:
        st.session_state.setdefault(PRE + "view", "Through the furnace")
        view = st.segmented_control("Diagram", ["Through the furnace", "Material to product"], key=PRE + "view", required=True, label_visibility="collapsed")
        if view == "Through the furnace":
            fig = sankey_figure(b, unit="kg/t")
            fig.update_layout(title=None, height=420, margin=dict(t=10, l=5, r=5, b=10), font=dict(size=12))
        else:
            fig = flow_figure(b)
            fig.update_layout(height=420)
        st.plotly_chart(fig, width="stretch", key="design_sankey_" + view[:3])
        if view != "Through the furnace":
            st.caption("Point at a band to see its elements. An element that several materials bring is shared in proportion to what each brings (an assumption). Carbon of the dust comes from the coke.")
        q = balance_table(b, d.gas["H2O"] * 18.015)
        c = st.columns(2)
        with c[0]:
            table([(k, f"{v:.1f}") for k, v in q["inputs"].items() if v > 0 or k in ("Scrap", "Oil")] + [("Total", f"{q['total_in']:.1f}")], ["Input", "kg/t hot metal"])
        with c[1]:
            table([(k, f"{v:.1f}") for k, v in q["outputs"].items()] + [("Total", f"{q['total_out']:.1f}")], ["Output", "kg/t hot metal"])
        zero = lambda v: v if abs(v) > 1e-6 else 0.0      # noqa: E731
        st.markdown(f"Absolute error **{zero(q['error']):.2f} kg/t**, relative error **{zero(100 * q['relative']):.3f} %** (a result by software should stay under 0.1 %).")
        st.caption("The error is almost zero by construction, because gas and slag are what remains of the elements. It shows that nothing was lost, not that the inputs are right. "
                   "With the measured products of Muchi (1967) it is -0.7 % (furnace A) and -1.5 % (D). Not analysed: loss on ignition and other parts without an analysis.")
    with t5:
        rows, share = d.distribution(), lambda v, r: round(100 * v / r["charge"], 1) if r["charge"] else None
        table([(r["element"], round(r["charge"], 2), round(r["metal"], 2), round(r["slag"], 2), round(r["gas"], 2), round(r["dust"], 2), share(r["metal"], r), share(r["slag"], r))
               for r in rows], ["Element", "Charge (kg/t)", "Hot metal", "Slag", "Top gas", "Dust", "To metal (%)", "To slag (%)"])
        S, S_slag = d.hot_metal["S"], b.slag_comp.get("S", 0.0)
        st.markdown((f"Sulphur in slag / hot metal: **{S_slag / S:.0f}**. " if S else "") + "Shares are of the charge, so the dust is included.")
    with t3:
        c = st.columns(2)
        with c[0]:
            st.markdown("**Heat balance** (MJ/t)")
            table([(k, "in", round(1e3 * v)) for k, v in u["inputs"].items() if abs(v) > 5e-4] + [(k, "used", round(1e3 * v)) for k, v in u["useful"].items() if abs(v) > 5e-4]
                  + [("Top gas", "used", round(1e3 * u["top_gas"])), ("Heat losses", "rest", round(d.losses))], ["Item", "", "MJ/t"])
        with c[1]:
            st.markdown("**Carbon** (kg/t)")
            table([(k, round(v, 1)) for k, v in d.carbon.items()], ["Used for", "kg/t"])
    with t4:
        pts = rd_curve(json.dumps(spec))
        fig = go.Figure()
        for j, name, colour in ((1, "Heat balance: coke needed", "#c0392b"), (2, "Gas: least coke for the reduction", "#2c6fbb")):
            fig.add_scatter(x=[100 * q[0] for q in pts], y=[q[j] for q in pts], name=name, mode="lines", line=dict(color=colour, width=2.5))
        fig.add_scatter(x=[100 * r_d], y=[d.rates["coke"]], name="This design", mode="markers", marker=dict(color="#222", size=11))
        fig.update_layout(height=380, margin=dict(l=10, r=10, t=10, b=10), xaxis_title="Direct reduction r_d (%)", yaxis_title="Coke rate (kg/t)",
                          legend=dict(orientation="h", y=1.12), template="plotly_white")
        st.plotly_chart(fig, width="stretch")
        st.caption("A design must lie on or above both lines. Where they cross is the lowest coke rate for these inputs."
                   + (f" Red line: heat losses of {loss:.0f} MJ/t." if typed else ""))
    st.caption("Element and heat balances only, basis 1 t of hot metal. For furnaces A and D of Muchi (1967) the coke rate comes out 9 % too low and 3 % too high (README list 3r).")
