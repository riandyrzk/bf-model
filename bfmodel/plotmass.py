"""Plotly figures for the overall mass balance (Sankey and composition pies)."""
from __future__ import annotations

import plotly.graph_objects as go
from plotly.subplots import make_subplots

from .massbalance import MassBalance, sankey_data

IN_COL = {"Blast air": "#4ea8de", "Blast moisture": "#90e0ef", "Moisture of the charge": "#48cae4", "Sinter": "#e76f51", "Lump ore": "#f4a261",
          "Pellet": "#e9c46a", "Mn ore": "#b5838d", "Limestone": "#cdb4db", "Silica": "#adb5bd",
          "Coke": "#6c757d", "Scrap (Fe)": "#495057", "Injected oil": "#2a9d8f",
          "Unaccounted (closure)": "#d00000"}
OUT_COL = {"Top gas": "#4ea8de", "Hot metal": "#f77f00", "Slag": "#ffd166", "Dust": "#8d99ae",
           "Unaccounted (closure)": "#d00000", "BLAST FURNACE": "#fcbf49"}


def sankey_figure(b: MassBalance, title: str = "Mass flow (t/hr)") -> go.Figure:
    nodes, s_, t_, v_ = sankey_data(b)
    tot = b.total_in + max(b.total_out - b.total_in, 0)
    labels = [n if n == "BLAST FURNACE" else n for n in nodes]
    colors = [IN_COL.get(n, OUT_COL.get(n, "#999999")) for n in nodes]
    link_col = ["rgba(160,120,80,0.45)" if nodes[t] != "Unaccounted (closure)" and nodes[s] != "Unaccounted (closure)"
                else "rgba(208,0,0,0.5)" for s, t in zip(s_, t_)]
    fig = go.Figure(go.Sankey(
        arrangement="snap",
        node=dict(label=labels, color=colors, pad=14, thickness=18, line=dict(width=0)),
        link=dict(source=s_, target=t_, value=v_, color=link_col,
                  customdata=[f"{100 * v * 1e3 / tot:.1f} %" for v in v_],
                  hovertemplate="%{source.label} → %{target.label}<br>%{value:.2f} t/hr (%{customdata})<extra></extra>"),
        valueformat=".1f", valuesuffix=" t/hr"))
    fig.update_layout(title=title, height=520, margin=dict(t=40, l=10, r=10, b=10), font=dict(size=13))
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
