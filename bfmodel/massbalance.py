"""Overall mass balance of the blast furnace (inputs = outputs, element by element).

All numbers come from the furnace data file (``mass_balance:`` block), which holds the
operating data of Muchi (1967), Tables 1, 3, 4 and 5. Nothing is fitted: the closure
(outputs / inputs) is a check of the data, and any difference is shown as
"unaccounted" instead of being hidden. The top gas may instead be taken from a model
run (1D or 2D), which then tests the model against the same balance.

Units: kg/hr. Gas volumes in Nm3 (22.4 Nm3/kgmol, as in the paper).
"""
from __future__ import annotations

from dataclasses import dataclass, field

M = {"C": 12.011, "O": 15.999, "Fe": 55.845, "H": 1.008, "N": 14.007, "Si": 28.086, "Ca": 40.078,
     "Mg": 24.305, "Mn": 54.938, "Al": 26.982, "Ti": 47.867, "P": 30.974, "S": 32.06}
FORMULA = {"FeO": {"Fe": 1, "O": 1}, "Fe2O3": {"Fe": 2, "O": 3}, "SiO2": {"Si": 1, "O": 2},
           "CaO": {"Ca": 1, "O": 1}, "MgO": {"Mg": 1, "O": 1}, "MnO": {"Mn": 1, "O": 1},
           "Al2O3": {"Al": 2, "O": 3}, "TiO2": {"Ti": 1, "O": 2}, "CaCO3": {"Ca": 1, "C": 1, "O": 3},
           "CO": {"C": 1, "O": 1}, "CO2": {"C": 1, "O": 2}, "N2": {"N": 2}, "H2": {"H": 2},
           "H2O": {"H": 2, "O": 1}, "O2": {"O": 2}}
ELEMENTS = ["Fe", "C", "O", "N", "H", "Si", "Ca", "Mg", "Mn", "Al", "Ti", "P", "S"]
VM = 22.4   # Nm3/kgmol


def mw(sp: str) -> float:
    return sum(M[e] * n for e, n in FORMULA[sp].items())


def frac(sp: str, el: str) -> float:
    """Mass fraction of element el in compound sp."""
    return M[el] * FORMULA[sp].get(el, 0) / mw(sp)


def oxide_elements(comp: dict) -> dict:
    """Element masses per kg of a material given as T.Fe, FeO and oxides (paper's analysis).
    Fe not in FeO is taken as Fe2O3. Species not analysed are 'unspecified'."""
    el = {e: 0.0 for e in ELEMENTS}
    spec = 0.0
    if "TFe" in comp:
        fe_feo = comp.get("FeO", 0.0) * frac("FeO", "Fe")
        fe2o3 = max(comp["TFe"] - fe_feo, 0.0) / frac("Fe2O3", "Fe")
        for sp, m in (("FeO", comp.get("FeO", 0.0)), ("Fe2O3", fe2o3)):
            for e in FORMULA[sp]:
                el[e] += m * frac(sp, e)
            spec += m
    for k, m in comp.items():
        if k in ("TFe", "FeO"):
            continue
        if k in FORMULA:
            for e in FORMULA[k]:
                el[e] += m * frac(k, e)
        elif k in M:
            el[k] += m
        else:
            continue
        spec += m
    return el, spec


@dataclass
class Stream:
    name: str
    kind: str            # "in" or "out"
    mass: float          # kg/hr
    elements: dict       # kg/hr of each element
    note: str = ""
    analysed: float = 1.0   # share of the mass covered by the analysis


@dataclass
class MassBalance:
    streams: list[Stream]
    source: str
    top_gas: dict
    slag_comp: dict
    meta: dict = field(default_factory=dict)

    @property
    def total_in(self) -> float:
        return sum(s.mass for s in self.streams if s.kind == "in")

    @property
    def total_out(self) -> float:
        return sum(s.mass for s in self.streams if s.kind == "out")

    @property
    def closure(self) -> float:
        """outputs / inputs (1.0 = closed)."""
        return self.total_out / self.total_in

    def element_table(self):
        rows = []
        for e in ELEMENTS:
            i = sum(s.elements.get(e, 0.0) for s in self.streams if s.kind == "in")
            o = sum(s.elements.get(e, 0.0) for s in self.streams if s.kind == "out")
            if i == 0 and o == 0:
                continue
            rows.append(dict(element=e, inputs_kg_h=i, outputs_kg_h=o, difference_kg_h=o - i,
                             closure_pct=100 * o / i if i else float("nan")))
        return rows

    def table(self):
        tin, tout = self.total_in, self.total_out
        rows = []
        for s in self.streams:
            tot = tin if s.kind == "in" else tout
            rows.append(dict(stream=s.name, side=s.kind, t_per_h=s.mass / 1e3, pct_of_side=100 * s.mass / tot,
                             note=s.note))
        return rows


def compute(case: dict, top_gas: dict | None = None, observed: bool = False) -> MassBalance:
    """Mass balance from the ``mass_balance`` block of a furnace case.

    top_gas: optional {"F": Nm3/hr, "x", "y", "w", "v"} from a model run (replaces Table 4).
    observed: use the observed top gas, hot metal and slag of Table 4 instead of the calculated ones.
    """
    mb = case["mass_balance"]
    inp, out, comp = mb["inputs"], mb["outputs"], mb["compositions"]
    S: list[Stream] = []

    def add(name, kind, mass, el, note="", analysed=1.0):
        if mass > 0:
            S.append(Stream(name, kind, float(mass), {k: float(v) for k, v in el.items()}, note, analysed))

    # ---------------- inputs
    Fb = inp["Fb"] * 60.0                       # Nm3/hr dry blast
    o2 = inp.get("O2_blast", 0.21)
    n_o2, n_n2 = Fb * o2 / VM, Fb * (1 - o2) / VM
    add("Blast air", "in", n_o2 * mw("O2") + n_n2 * mw("N2"), {"O": n_o2 * mw("O2"), "N": n_n2 * mw("N2")},
        f"{inp['Fb']:.0f} Nm3/min dry, {o2 * 100:.0f}% O2")
    h2o = inp["Vb"] * Fb / 1e3
    add("Blast moisture", "in", h2o, {"H": h2o * frac("H2O", "H"), "O": h2o * frac("H2O", "O")},
        f"{inp['Vb']} g/Nm3")
    ore_el, ore_an = oxide_elements(comp["ore"])
    split = mb.get("ore_split") or {"ore": 1.0}
    tot_split = sum(split.values())
    labels = {"sinter": "Sinter", "lump_ore": "Lump ore", "pellet": "Pellet"}
    for k, v in split.items():
        m = inp["ore"] * v / tot_split
        add(labels.get(k, k), "in", m, {e: m * f for e, f in ore_el.items()}, "same analysis as ore (Table 5)", ore_an)
    c_el, c_an = oxide_elements(comp["coke"])
    add("Coke", "in", inp["coke"], {e: inp["coke"] * f for e, f in c_el.items()}, "", c_an)
    m_el, m_an = oxide_elements(comp["mn_ore"])
    add("Mn ore", "in", inp["mn_ore"], {e: inp["mn_ore"] * f for e, f in m_el.items()}, "", m_an)
    # limestone: CaO is bound as CaCO3
    lc = dict(comp["limestone"])
    cao = lc.pop("CaO", 0.0)
    l_el, l_an = oxide_elements(lc)
    caco3 = cao / frac("CaCO3", "Ca") * frac("CaO", "Ca")
    for e in ("Ca", "C", "O"):
        l_el[e] += caco3 * frac("CaCO3", e)
    add("Limestone", "in", inp["limestone"], {e: inp["limestone"] * f for e, f in l_el.items()}, "", l_an + caco3)
    if inp.get("silica"):
        add("Silica", "in", inp["silica"], {"Si": inp["silica"] * frac("SiO2", "Si"), "O": inp["silica"] * frac("SiO2", "O")})
    add("Scrap (Fe)", "in", inp.get("scrap", 0.0), {"Fe": inp.get("scrap", 0.0)})
    oil = inp.get("oil", 0.0)
    add("Injected oil", "in", oil, {"C": oil * comp["oil"]["C"], "H": oil * comp["oil"]["H"]}, "",
        comp["oil"]["C"] + comp["oil"]["H"])

    # ---------------- outputs
    if top_gas is not None:
        F0 = top_gas["F"]
        g = {"CO": top_gas["x"], "CO2": top_gas["y"], "H2": top_gas["w"], "H2O": top_gas.get("v", 0.0)}
        g["N2"] = 1.0 - sum(g.values())
        gnote = "from the model run"
    else:
        F0 = out["F0"]
        g = dict(out["top_gas_observed"] if observed else out["top_gas"])
        gnote = "Table 4 " + ("observed" if observed else "calculated") + " (dry)"
    gel = {e: 0.0 for e in ELEMENTS}
    gm = 0.0
    for sp, xf in g.items():
        kmol = F0 * xf / VM
        gm += kmol * mw(sp)
        for e, n in FORMULA[sp].items():
            gel[e] += kmol * n * M[e]
    add("Top gas", "out", gm, gel, gnote)
    hm = out["hot_metal_observed"] if observed else out["hot_metal"]
    add("Hot metal", "out", hm, {e: hm * f for e, f in comp["hot_metal"].items() if e in ELEMENTS},
        "", sum(comp["hot_metal"].values()))
    sl = out["slag_observed"] if observed else out["slag"]
    s_el, s_an = oxide_elements({k: v for k, v in comp["slag"].items()})
    add("Slag", "out", sl, {e: sl * f for e, f in s_el.items()}, f"{100 * (1 - s_an):.1f}% of slag not analysed",
        s_an)
    d_el, d_an = oxide_elements(comp["dust"])
    add("Dust", "out", out["dust"], {e: out["dust"] * f for e, f in d_el.items()}, "", d_an)

    res = MassBalance(S, mb.get("source", ""), g, dict(comp["slag"]),
                      meta=dict(F0=F0, observed=observed, model_top_gas=top_gas is not None))
    return res


def sankey_data(b: MassBalance):
    """Nodes and links for a Sankey diagram: inputs -> furnace -> outputs; a closure gap is shown
    explicitly as 'Unaccounted' so that both sides read 100 %."""
    ins = [s for s in b.streams if s.kind == "in"]
    outs = [s for s in b.streams if s.kind == "out"]
    gap = b.total_out - b.total_in
    nodes = [s.name for s in ins]
    if gap > 0:
        nodes.append("Unaccounted (closure)")
    fz = len(nodes)
    nodes.append("BLAST FURNACE")
    nodes += [s.name for s in outs]
    if gap < 0:
        nodes.append("Unaccounted (closure)")
    src, tgt, val = [], [], []
    for i, s in enumerate(ins):
        src.append(i), tgt.append(fz), val.append(s.mass / 1e3)
    if gap > 0:
        src.append(fz - 1), tgt.append(fz), val.append(gap / 1e3)
    for j, s in enumerate(outs):
        src.append(fz), tgt.append(fz + 1 + j), val.append(s.mass / 1e3)
    if gap < 0:
        src.append(fz), tgt.append(len(nodes) - 1), val.append(-gap / 1e3)
    return nodes, src, tgt, val
