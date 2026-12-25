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
     "Mg": 24.305, "Mn": 54.938, "Al": 26.982, "Ti": 47.867, "P": 30.974, "S": 32.06, "V": 50.942, "Nb": 92.906}
FORMULA = {"FeO": {"Fe": 1, "O": 1}, "Fe2O3": {"Fe": 2, "O": 3}, "Fe3O4": {"Fe": 3, "O": 4}, "SiO2": {"Si": 1, "O": 2},
           "CaO": {"Ca": 1, "O": 1}, "MgO": {"Mg": 1, "O": 1}, "MnO": {"Mn": 1, "O": 1},
           "Al2O3": {"Al": 2, "O": 3}, "TiO2": {"Ti": 1, "O": 2}, "CaCO3": {"Ca": 1, "C": 1, "O": 3}, "MgCO3": {"Mg": 1, "C": 1, "O": 3},
           "CO": {"C": 1, "O": 1}, "CO2": {"C": 1, "O": 2}, "N2": {"N": 2}, "H2": {"H": 2},
           "H2O": {"H": 2, "O": 1}, "O2": {"O": 2},
           "P2O5": {"P": 2, "O": 5}, "V2O5": {"V": 2, "O": 5}, "Nb2O5": {"Nb": 2, "O": 5}}
ELEMENTS = ["Fe", "C", "O", "N", "H", "Si", "Ca", "Mg", "Mn", "Al", "Ti", "P", "S", "V", "Nb"]
SLAG_OXIDES = {"CaO": "Ca", "MgO": "Mg", "SiO2": "Si", "Al2O3": "Al", "MnO": "Mn", "TiO2": "Ti", "V2O5": "V", "Nb2O5": "Nb"}
VM = 22.4   # Nm3/kgmol
WATER = "Moisture of the charge"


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


def oxide_compounds(comp: dict) -> dict:
    """Oxides per kg of a material as the laboratory reports them: iron as FeO and Fe2O3, the others as analysed."""
    out = {k: v for k, v in comp.items() if k in SLAG_OXIDES}
    if "TFe" in comp:
        out["FeO"] = comp.get("FeO", 0.0)
        out["Fe2O3"] = max(comp["TFe"] - out["FeO"] * frac("FeO", "Fe"), 0.0) / frac("Fe2O3", "Fe")
    return out


def metal_compounds(el: dict) -> dict:
    """Hot metal as compounds: metallic iron, and Si and Mn as the oxides they came from."""
    return {"Fe": el.get("Fe", 0.0), "SiO2": el.get("Si", 0.0) / frac("SiO2", "Si"), "MnO": el.get("Mn", 0.0) / frac("MnO", "Mn")}


# stoichiometric dolomite CaMg(CO3)2 as CaO and MgO (default only; the paper charges no dolomite)
DOLOMITE = {"CaO": 0.3041, "MgO": 0.2186}


def carbonate_elements(comp: dict):
    """Element masses per kg of a flux whose CaO and MgO are bound as CaCO3 and MgCO3."""
    c = dict(comp)
    el, an = oxide_elements({k: v for k, v in c.items() if k not in ("CaO", "MgO")})
    for ox, carb, e in (("CaO", "CaCO3", "Ca"), ("MgO", "MgCO3", "Mg")):
        m_carb = c.get(ox, 0.0) * frac(ox, e) / frac(carb, e)
        for x in FORMULA[carb]:
            el[x] += m_carb * frac(carb, x)
        an += m_carb
    return el, an


def basicity(slag_comp: dict) -> dict:
    """Slag basicity: B2 = CaO/SiO2, B3 = (CaO+MgO)/SiO2, B4 = (CaO+MgO)/(SiO2+Al2O3)."""
    ca, mg, si, al = (slag_comp.get(k, 0.0) for k in ("CaO", "MgO", "SiO2", "Al2O3"))
    nan = float("nan")
    return {"B2": ca / si if si else nan, "B3": (ca + mg) / si if si else nan,
            "B4": (ca + mg) / (si + al) if si + al else nan}


def solve_flux(case: dict, target: float, index: str = "B2", flux: str = "limestone",
               eta_H2: float = 0.0, max_rate: float = 2e5) -> tuple[float, "MassBalance"]:
    """Flux rate [kg/hr] that gives the target slag basicity in the computed (predicted) balance.

    The basicity rises monotonically with the flux rate, so a bracketed root search is used.
    Raises ValueError if the target is below the basicity without flux or above the one at max_rate.
    """
    import copy
    from scipy.optimize import brentq
    c = copy.deepcopy(case)
    inp = c["mass_balance"]["inputs"]

    def b_at(rate):
        inp[flux] = rate
        return basicity(compute(c, predicted=True, eta_H2=eta_H2).slag_comp)[index]

    lo, hi = b_at(0.0), b_at(max_rate)
    if not lo <= target <= hi:
        raise ValueError(f"{index} = {target:.2f} is out of reach with {flux} alone "
                         f"({lo:.2f} at 0 to {hi:.2f} at {max_rate / 1e3:.0f} t/hr)")
    rate = brentq(lambda r: b_at(r) - target, 0.0, max_rate, xtol=0.1)
    inp[flux] = rate
    return rate, compute(c, predicted=True, eta_H2=eta_H2)


@dataclass
class Stream:
    name: str
    kind: str            # "in" or "out"
    mass: float          # kg/hr
    elements: dict       # kg/hr of each element
    note: str = ""
    analysed: float = 1.0   # share of the mass covered by the analysis
    compounds: dict = field(default_factory=dict)   # kg/hr of the oxides and metallic iron (compounds.py)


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


def compute(case: dict, top_gas: dict | None = None, observed: bool = False,
            predicted: bool = False, eta_H2: float = 0.0) -> MassBalance:
    """Mass balance from the ``mass_balance`` block of a furnace case.

    top_gas: optional {"F": Nm3/hr, "x", "y", "w", "v"} from a model run (replaces Table 4).
    observed: use the observed top gas, hot metal and slag of Table 4 instead of the calculated ones.
    predicted: compute hot metal, slag and top gas from the inputs by element balances
        (see ``_predict_outputs``) instead of taking them from Table 4. Use this when inputs are varied.
    eta_H2: share of the hydrogen that leaves the top as H2O (predicted mode only; 0 = all as H2,
        which matches the dry top-gas analysis of Table 4).
    """
    mb = case["mass_balance"]
    inp, out, comp = mb["inputs"], mb["outputs"], mb["compositions"]
    S: list[Stream] = []

    def add(name, kind, mass, el, note="", analysed=1.0, comp=None):
        """comp: analysis of the material [mass fractions], for the balance of the compounds."""
        if mass > 0:
            S.append(Stream(name, kind, float(mass), {k: float(v) for k, v in el.items()}, note, analysed,
                            {k: float(mass * v) for k, v in oxide_compounds(comp or {}).items()}))

    # ---------------- inputs
    Fb = inp["Fb"] * 60.0                       # Nm3/hr dry blast
    o2 = inp.get("O2_blast", 0.21)
    n_o2, n_n2 = Fb * o2 / VM, Fb * (1 - o2) / VM
    add("Blast air", "in", n_o2 * mw("O2") + n_n2 * mw("N2"), {"O": n_o2 * mw("O2"), "N": n_n2 * mw("N2")},
        f"{inp['Fb']:.0f} Nm3/min dry, {o2 * 100:.0f}% O2")
    h2o = inp["Vb"] * Fb / 1e3
    add("Blast moisture", "in", h2o, {"H": h2o * frac("H2O", "H"), "O": h2o * frac("H2O", "O")},
        f"{inp['Vb']} g/Nm3")
    split = mb.get("ore_split") or {"ore": 1.0}
    tot_split = sum(split.values())
    labels = {"sinter": "Sinter", "lump_ore": "Lump ore", "pellet": "Pellet"}
    for k, v in split.items():
        m = inp["ore"] * v / tot_split if tot_split > 0 else 0.0
        own = k in comp                     # own analysis given (e.g. Indonesian pellet); else the ore of Table 5
        o_el, o_an = oxide_elements(comp[k] if own else comp["ore"])
        add(labels.get(k, k), "in", m, {e: m * f for e, f in o_el.items()},
            "own analysis" if own else "same analysis as ore (Table 5)", o_an, comp[k] if own else comp["ore"])
    c_el, c_an = oxide_elements(comp["coke"])
    add("Coke", "in", inp["coke"], {e: inp["coke"] * f for e, f in c_el.items()}, "", c_an, comp["coke"])
    m_el, m_an = oxide_elements(comp["mn_ore"])
    add("Mn ore", "in", inp["mn_ore"], {e: inp["mn_ore"] * f for e, f in m_el.items()}, "", m_an, comp["mn_ore"])
    # fluxes: CaO and MgO are bound as carbonates (CaCO3, MgCO3)
    for key, label in (("limestone", "Limestone"), ("dolomite", "Dolomite")):
        rate = inp.get(key, 0.0)
        if rate <= 0:
            continue
        f_comp = comp.get(key, DOLOMITE if key == "dolomite" else {})
        f_el, f_an = carbonate_elements(f_comp)
        add(label, "in", rate, {e: rate * f for e, f in f_el.items()}, "", f_an, f_comp)
    if inp.get("silica"):
        add("Silica", "in", inp["silica"], {"Si": inp["silica"] * frac("SiO2", "Si"), "O": inp["silica"] * frac("SiO2", "O")},
            comp={"SiO2": 1.0})
    add("Scrap (Fe)", "in", inp.get("scrap", 0.0), {"Fe": inp.get("scrap", 0.0)})
    if inp.get("scrap", 0.0) > 0:
        S[-1].compounds = {"Fe": float(inp["scrap"])}
    oil = inp.get("oil", 0.0)
    add("Injected oil", "in", oil, {"C": oil * comp["oil"]["C"], "H": oil * comp["oil"]["H"]}, "",
        comp["oil"]["C"] + comp["oil"]["H"])
    pci = inp.get("pci", 0.0)
    if pci > 0:
        p_el, p_an = oxide_elements(comp.get("pci", {}))
        add("PCI (coal)", "in", pci, {e: pci * f for e, f in p_el.items()}, "analysis from the user / plant", p_an, comp.get("pci"))

    # free water of the charge: leaves as steam with the top gas and takes no part in the element balances of the reactions
    water = sum((inp.get("burden_water") or {}).values())
    add(WATER, "in", water, {"H": water * frac("H2O", "H"), "O": water * frac("H2O", "O")}, "free water of the charge, by material: "
        + ", ".join(f"{k.replace('_', ' ')} {v / 1e3:.2f} t/h" for k, v in (inp.get("burden_water") or {}).items()))

    if predicted:
        return _predict_outputs(S, mb, eta_H2)

    # ---------------- outputs
    if top_gas is not None:
        F0 = top_gas["F"]
        g = {"CO": top_gas["x"], "CO2": top_gas["y"], "H2": top_gas["w"], "H2O": top_gas.get("v", 0.0) + top_gas.get("s", 0.0)}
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
    if water and top_gas is None:           # Table 4 is a dry analysis
        gm += water
        gel["H"], gel["O"] = gel["H"] + water * frac("H2O", "H"), gel["O"] + water * frac("H2O", "O")
        gnote += " + steam of the charge"
    add("Top gas", "out", gm, gel, gnote)
    hm = out["hot_metal_observed"] if observed else out["hot_metal"]
    add("Hot metal", "out", hm, {e: hm * f for e, f in comp["hot_metal"].items() if e in ELEMENTS},
        "", sum(comp["hot_metal"].values()))
    S[-1].compounds = metal_compounds(S[-1].elements)
    sl = out["slag_observed"] if observed else out["slag"]
    s_el, s_an = oxide_elements({k: v for k, v in comp["slag"].items()})
    add("Slag", "out", sl, {e: sl * f for e, f in s_el.items()}, f"{100 * (1 - s_an):.1f}% of slag not analysed",
        s_an, comp["slag"])
    d_el, d_an = oxide_elements(comp["dust"])
    add("Dust", "out", out["dust"], {e: out["dust"] * f for e, f in d_el.items()}, "", d_an, comp["dust"])

    res = MassBalance(S, mb.get("source", ""), g, dict(comp["slag"]),
                      meta=dict(F0=F0, observed=observed, model_top_gas=top_gas is not None))
    return res


def sankey_data(b: MassBalance):
    """Nodes and links for a Sankey diagram: inputs -> furnace -> outputs; a closure gap is shown
    explicitly as 'Unaccounted' so that both sides read 100 %."""
    ins = [s for s in b.streams if s.kind == "in"]
    outs = [s for s in b.streams if s.kind == "out"]
    gap = b.total_out - b.total_in
    if abs(gap) < 1e-6 * b.total_in:        # round-off of a balance that closes by construction
        gap = 0.0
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


def _predict_outputs(S: list[Stream], mb: dict, eta_H2: float = 0.0) -> MassBalance:
    """``_outputs`` with the iron that ``outputs: slag_FeO`` (mass fraction of the slag, default 0) keeps in the slag."""
    feo = mb["outputs"].get("slag_FeO", 0.0)
    if not 0.0 <= feo <= 0.2:
        raise ValueError("FeO of the slag must be 0 to 20 %")
    lost, res = 0.0, _outputs(S, mb, eta_H2)
    for _ in range(50 if feo else 0):           # less hot metal leaves a little more Si and Mn, so more slag, to the slag
        new = next(s.elements["Fe"] for s in res.streams if s.name == "Slag") if lost else 0.0
        if lost and abs(new - lost) < 1e-9 * lost:
            break
        lost = new or next(s.mass for s in res.streams if s.name == "Slag") * feo / (1.0 - feo) * frac("FeO", "Fe")
        res = _outputs(S, mb, eta_H2, feo, lost)
    return res


def _outputs(S: list[Stream], mb: dict, eta_H2: float = 0.0, feo: float = 0.0, Fe_slag: float = 0.0) -> MassBalance:
    """Outputs from the inputs by element balances (used when the inputs are varied).

    Fixed by the data file (Table 3, Table 1, Table 5): dust rate and analysis, hot metal analysis.
      hot metal  = (Fe in - Fe in dust - Fe in slag) / Fe fraction of the hot metal; feo: FeO of the slag [mass fraction],
                   Fe_slag: the iron that goes with it [kg/hr]
      slag       = CaO, MgO, Al2O3, TiO2 from Ca, Mg, Al, Ti in - dust;
                   SiO2 and MnO from Si, Mn in - hot metal - dust;
                   S from S in - hot metal, if the charge analyses contain S;
                   P as P2O5, if more P is charged than the hot metal takes;
                   plus the unanalysed part of the solid charge (coke ash, LOI, ...), shown as "not analysed".
                   ``outputs: slag_analysed_only`` keeps that part out of the slag, in a stream of its own;
                   ``outputs: S_to_gas`` is the share of the charged S that leaves with the top gas (default 0)
      top gas    = C in - hot metal - dust; all N and H; O in - slag - dust.
                   CO/CO2 follow from the C and O balances; H2O = eta_H2 * H.
    The total then closes by construction; a negative stream (inputs that cannot make the hot
    metal analysis) is reported in meta["warnings"].
    """
    out, comp = mb["outputs"], mb["compositions"]
    inputs = [s for s in S if s.kind == "in"]
    water = sum(s.mass for s in inputs if s.name == WATER)
    ins = [s for s in inputs if s.name != WATER]
    tot = {e: sum(s.elements.get(e, 0.0) for s in ins) for e in ELEMENTS}
    unan = sum(s.mass - sum(s.elements.values()) for s in ins)   # mass of the solids not covered by analyses
    warn = []
    d_el, _ = oxide_elements(comp["dust"])
    dust = out["dust"]
    dust_el = {e: dust * f for e, f in d_el.items()}
    rest = {e: tot[e] - dust_el.get(e, 0.0) for e in ELEMENTS}
    unan -= dust - sum(dust_el.values())     # the dust also carries part of the unanalysed mass

    hmc = comp["hot_metal"]
    hm = max(rest["Fe"] - Fe_slag, 0.0) / hmc["Fe"]
    hm_el = {e: hm * f for e, f in hmc.items() if e in ELEMENTS}
    hm = sum(hm_el.values())                 # the printed analysis sums to 1.002, keep the mass consistent
    # P and S are not analysed in the charge: they come from its unanalysed part
    unan -= sum(max(hm_el.get(e, 0.0) - rest[e], 0.0) for e in ("P", "S"))
    for e in ELEMENTS:
        rest[e] -= hm_el.get(e, 0.0)

    slag_ox = {}
    for sp, e in SLAG_OXIDES.items():
        if rest[e] < -1e-6 * max(tot[e], 1.0):
            warn.append(f"{e}: the hot metal analysis needs {-rest[e]:.0f} kg/hr more {e} than is charged")
        slag_ox[sp] = max(rest[e], 0.0) / frac(sp, e)
    slag_el = {e: 0.0 for e in ELEMENTS}
    for sp, m in slag_ox.items():
        for e in FORMULA[sp]:
            slag_el[e] += m * frac(sp, e)
    S_gas = out.get("S_to_gas", 0.0) * tot["S"]
    if tot["S"] > 0:            # sulphur analysed in the charge: what is not in the hot metal goes to the slag
        rest["S"] -= S_gas
        slag_ox["S"] = slag_el["S"] = max(rest["S"], 0.0)
    if rest["P"] > 1e-6 * tot["P"]:
        slag_ox["P2O5"] = rest["P"] / frac("P2O5", "P")
        for e in FORMULA["P2O5"]:
            slag_el[e] += slag_ox["P2O5"] * frac("P2O5", e)
    apart = bool(out.get("slag_analysed_only"))
    slag = sum(slag_ox.values()) + (0.0 if apart else max(unan, 0.0))
    if feo:
        slag_ox["FeO"] = slag * feo / (1.0 - feo)
        for e in FORMULA["FeO"]:
            slag_el[e] += slag_ox["FeO"] * frac("FeO", e)
        slag += slag_ox["FeO"]
    slag_comp = {k: v / slag for k, v in slag_ox.items() if v > 0} if slag > 0 else {}

    nC = (rest["C"]) / M["C"]
    nO = (rest["O"] - slag_el["O"]) / M["O"]
    nH2 = rest["H"] / (2 * M["H"])
    nN2 = rest["N"] / (2 * M["N"])
    nH2O = eta_H2 * nH2
    nCO2 = nO - nC - nH2O
    nCO = nC - nCO2
    if nCO2 < 0 or nCO < 0:
        warn.append("top gas: the O and C balances give a negative CO or CO2 (check the inputs)")
    n = {"CO": nCO, "CO2": nCO2, "N2": nN2, "H2": nH2 - nH2O, "H2O": nH2O}
    gm = sum(v * mw(k) for k, v in n.items())
    gel = {e: 0.0 for e in ELEMENTS}
    for sp, v in n.items():
        for e, k in FORMULA[sp].items():
            gel[e] += v * k * M[e]
    if water:
        gm += water
        for e in ("H", "O"):
            gel[e] += water * frac("H2O", e)
    gm, gel["S"] = gm + S_gas, S_gas
    ndry = nCO + nCO2 + nN2 + n["H2"]
    g = {k: n[k] / ndry for k in ("CO", "CO2", "N2", "H2")}
    F0 = ndry * VM

    outs = [Stream("Top gas", "out", gm, gel, f"computed from the inputs ({F0:.0f} Nm3/hr dry)"),
            Stream("Hot metal", "out", hm, hm_el, "computed: Fe balance, analysis of Table 3",
                   compounds=metal_compounds(hm_el)),
            Stream("Slag", "out", slag, slag_el, "computed: oxide balance" + ("" if apart else " + unanalysed part of the charge"),
                   compounds={k: v for k, v in slag_ox.items() if k in SLAG_OXIDES or k == "FeO"}),
            Stream("Dust", "out", dust, dust_el, "Table 3 (fixed)",
                   compounds={k: dust * v for k, v in oxide_compounds(comp["dust"]).items()})]
    if apart and unan > 0:
        outs.append(Stream("Not analysed", "out", unan, {}, "loss on ignition and other parts of the charge without an analysis"))
    return MassBalance(inputs + outs, mb.get("source", ""), g, slag_comp,
                       meta=dict(F0=F0, observed=False, model_top_gas=False, predicted=True, warnings=warn,
                                 top_gas_wet_H2O=(nH2O + water / mw("H2O")) * VM, slag_not_analysed=max(unan, 0.0)))
