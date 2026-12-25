"""Plotly figures for the overall mass balance (Sankey and composition pies)."""
from __future__ import annotations

import plotly.graph_objects as go
from plotly.subplots import make_subplots

from .flows import GROUPS, material_flows
from .massbalance import MassBalance, sankey_data

IN_COL = {"Blast air": "#4ea8de", "Blast moisture": "#90e0ef", "Moisture of the charge": "#48cae4", "Sinter": "#e76f51", "Lump ore": "#f4a261",
          "Pellet": "#e9c46a", "Mn ore": "#b5838d", "Limestone": "#cdb4db", "Silica": "#adb5bd",
          "Coke": "#6c757d", "Scrap (Fe)": "#495057", "Injected oil": "#2a9d8f",
          "Unaccounted (closure)": "#d00000"}
OUT_COL = {"Top gas": "#4ea8de", "Hot metal": "#f77f00", "Slag": "#ffd166", "Dust": "#8d99ae",
           "Unaccounted (closure)": "#d00000", "BLAST FURNACE": "#fcbf49"}
GROUP_COL = {"Ore": "#e76f51", "Flux": "#cdb4db", "Scrap": "#495057", "Coke": "#6c757d", "Coal (PCI)": "#343a40", "Oil": "#2a9d8f", "Blast": "#4ea8de",
             "Water in the charge": "#48cae4"}


def sankey_figure(b: MassBalance, title: str = "Mass flow (t/hr)", unit: str = "t/hr") -> go.Figure:
    """unit: "t/hr", or "kg/t" for a balance per t of hot metal (kg/hr with 1000 kg/hr of hot metal)."""
    nodes, s_, t_, v_ = sankey_data(b)
    tot = b.total_in + max(b.total_out - b.total_in, 0)
    labels = [n if n == "BLAST FURNACE" else n for n in nodes]
    colors = [IN_COL.get(n, OUT_COL.get(n, "#999999")) for n in nodes]
    link_col = ["rgba(160,120,80,0.45)" if nodes[t] != "Unaccounted (closure)" and nodes[s] != "Unaccounted (closure)"
                else "rgba(208,0,0,0.5)" for s, t in zip(s_, t_)]
    share = [f"{100 * v * 1e3 / tot:.1f} %" for v in v_]
    if unit == "kg/t":
        v_ = [1e3 * v for v in v_]
    fig = go.Figure(go.Sankey(
        arrangement="snap",
        node=dict(label=labels, color=colors, pad=14, thickness=18, line=dict(width=0)),
        link=dict(source=s_, target=t_, value=v_, color=link_col,
                  customdata=share,
                  hovertemplate="%{source.label} → %{target.label}<br>%{value:.2f} " + unit + " (%{customdata})<extra></extra>"),
        valueformat=".1f", valuesuffix=" " + unit))
    fig.update_layout(title=title, height=520, margin=dict(t=40, l=10, r=10, b=10), font=dict(size=13))
    return fig


def flow_figure(b: MassBalance) -> go.Figure:
    """Raw materials on the left, products on the right, one band for each pair [kg/t]; the hover text lists the elements (flows.py)."""
    flows = {k: v for k, v in material_flows(b).items() if sum(v.values()) > 0.05}
    order = list(dict.fromkeys(GROUPS.values()))
    left = sorted({k[0] for k in flows}, key=order.index)
    right = [p for p in ("Hot metal", "Top gas", "Slag", "Dust", "Not analysed") if any(k[1] == p for k in flows)]
    nodes = left + right
    colour = lambda n: GROUP_COL.get(n, OUT_COL.get(n, "#999999"))       # noqa: E731
    faded = lambda c: f"rgba({int(c[1:3], 16)},{int(c[3:5], 16)},{int(c[5:7], 16)},0.45)"      # noqa: E731
    text = [", ".join(f"{e} {v:.1f}" for e, v in sorted(f.items(), key=lambda q: -q[1]) if v >= 0.05) for f in flows.values()]
    fig = go.Figure(go.Sankey(
        arrangement="snap", node=dict(label=nodes, color=[colour(n) for n in nodes], pad=16, thickness=18, line=dict(width=0)),
        link=dict(source=[left.index(k[0]) for k in flows], target=[len(left) + right.index(k[1]) for k in flows], value=[sum(v.values()) for v in flows.values()],
                  color=[faded(colour(k[0])) for k in flows], customdata=text,
                  hovertemplate="%{source.label} → %{target.label}<br>%{value:.1f} kg/t<br>%{customdata}<extra></extra>"),
        valueformat=".1f", valuesuffix=" kg/t"))
    fig.update_layout(height=520, margin=dict(t=10, l=10, r=10, b=10), font=dict(size=13))
    return fig


def pies_figure(b: MassBalance) -> go.Figure:
    pie = make_subplots(rows=1, cols=2, specs=[[{"type": "domain"}, {"type": "domain"}]],
                        subplot_titles=["Top gas composition (dry, vol %)", "Slag composition (wt %)"])
    g = {k: v for k, v in b.top_gas.items() if k != "H2O" and v > 0}
    pie.add_trace(go.Pie(labels=list(g), values=[100 * v for v in g.values()], hole=0.35, sort=False,
                         textinfo="label+percent"), 1, 1)
    sc = dict(b.slag_comp)
    sc["not analysed"] = max(1 - sum(sc.values()), 0)
    pie.add_trace(go.Pie(labels=list(sc), values=[100 * v for v in sc.values()], hole=0.35, sort=False,
                         textinfo="label+percent"), 1, 2)
    pie.update_layout(height=420, margin=dict(t=60, l=10, r=10, b=10))
    return pie
