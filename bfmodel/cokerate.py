"""Coke rate from the 2D model: coke and blast that the ore needs, from the carbon and the heat balance together.

Without this the 2D model burns coke by blast and reactions, whatever t/h of coke is typed in. Here the ore, limestone, coal, oil and the
condition of the blast are given, and the two unknowns, coke [t/h] and dry blast [Nm3/min], are changed until a 2D run fulfils both:

  carbon   coke + injected fuel - hot metal - dust = carbon burnt by the blast + carbon used by the reactions of the 2D run
           + carbon for the FeO left at tuyere level + carbon for Si, Mn and P of the metal
  heat     heat balance of the whole furnace (heatbalance.furnace_balance): what remains for losses = ``loss``

``loss`` is an input; the start value is Eq. (106) of Muchi (1967). Nothing is fitted to the measured coke rate. Needs heat_data = "corrected",
because with the heat data of 1967 the furnace gets about 19 % heat from nowhere. Assumptions: README list 3n.

Two equations, two unknowns: Newton steps with a Jacobian corrected after every run (Broyden). Every run starts from the one before.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .composition import Composition, composition
from .config import load_case
from .heatbalance import SIDE, SIDE_CO, furnace_balance
from .model2d import Field2D, simulate2d
from .operating import CORRECTED_2D, CORRECTED_KINETICS, ORES, carbon_check, corrected_overrides, default_inputs

WALL = "Wall loss above the tuyeres"
TOL = 5e-4                      # both balances: 0.05 % of the carbon supplied and of the heat input, about 0.3 kg/t of coke
MAX_RUNS = 12
MAX_STEP = 0.12                 # largest relative change of coke or blast in one step
# start of the Jacobian, d(carbon, heat residual) / d(ln coke, ln blast): from runs of furnaces A and D, +5 % each. It sets the speed, not the result
JACOBIAN = ((0.78, -0.27), (-0.20, 1.00))


@dataclass
class CokeRate:
    """Result: ``inputs`` are the given ones with coke and Fb replaced; the rest belongs to the 2D run with them."""
    inputs: dict
    case: dict
    kin: dict
    field: Field2D
    comp: Composition
    balance: dict               # furnace_balance of the run
    loss: float                 # heat loss asked for [GJ/h]
    converged: bool             # both balances and the 2D run itself
    history: list = field(default_factory=list)

    @property
    def hot_metal(self) -> float:
        """kg/h"""
        return next(s.mass for s in self.comp.balance.streams if s.name == "Hot metal")

    @property
    def coke_rate(self) -> float:
        """kg dry coke per t hot metal"""
        return 1e6 * self.inputs["coke"] / self.hot_metal

    @property
    def blast_rate(self) -> float:
        """Nm3 dry blast per t hot metal"""
        return 6e4 * self.inputs["Fb"] / self.hot_metal


def carbon_demand(case0: dict, inputs: dict, f: Field2D, hot_metal: dict) -> dict:
    """Carbon [kg/h]: ``supplied`` by the inputs and ``used`` by the 2D run and the hearth. As operating.carbon_check, plus the carbon that
    reduces Si, Mn and P of the metal, which furnace_balance charges with heat too. hot_metal: kg/h of the elements."""
    c = carbon_check(case0, inputs, f)
    side = 12.011 * sum(hot_metal.get(k, 0.0) / a * SIDE_CO[k] for k, (a, _) in SIDE.items())
    return dict(supplied=c["supplied"], used=c["used"] + side)


def first_guess(case0: dict, inputs: dict) -> dict:
    """Coke and blast of the furnace file for this ore; coal and oil replace coke by their carbon. It does not use the coke and blast in
    ``inputs``, so the result does not depend on them."""
    b = default_inputs(case0)
    comp = {**case0["mass_balance"]["compositions"], **(inputs.get("materials") or {}).get("compositions", {})}
    iron = lambda i, a: sum(i[k] * a.get(k, a["ore"])["TFe"] for k in ORES)          # noqa: E731
    r = iron(inputs, comp) / iron(b, case0["mass_balance"]["compositions"])
    C_oil, C_coal, C_coke = case0["raceway"]["oil_analysis"]["C"], case0["raceway"]["coal"]["C"], comp["coke"]["C"]
    fuel = lambda i: (i["oil"] * C_oil + i["pci"] * C_coal) / C_coke                 # noqa: E731
    coke = max(r * (b["coke"] + fuel(b)) - fuel(inputs), 0.3 * r * b["coke"])
    o2 = lambda i: 0.21 + i["O2_enrichment"] / 100.0                                 # noqa: E731
    return {**inputs, "coke": coke, "Fb": r * b["Fb"] * o2(b) / o2(inputs)}


def solve_coke_rate(furnace: str, inputs: dict | None = None, loss: float | None = None, settings: dict | None = None, build=None, metal=None,
                    prepare=None, init: Field2D | None = None, tol: float = TOL, max_runs: int = MAX_RUNS, callback=None) -> CokeRate:
    """Coke and blast for the ore in ``inputs`` (as operating.default_inputs; their coke and Fb are not used).

    loss      all heat losses of the furnace [GJ/h], wall and hearth; None: Eq. (106) of Muchi (1967)
    build     inputs -> (overrides, kinetics overrides, 2D settings); default: corrected_overrides and ``settings``
    metal     inputs -> Composition; default: composition of the furnace file
    prepare   inputs -> inputs, applied before every run (limestone that follows the slag)
    callback  called with the history after every run
    """
    case0, _ = load_case(furnace)
    inputs = dict(default_inputs(case0) if inputs is None else inputs)
    race = bool((settings or {}).get("raceway_depth"))
    build = build or (lambda i: (corrected_overrides(case0, i, raceway=race), CORRECTED_KINETICS, {**(settings or {}), **CORRECTED_2D}))
    metal, prepare = metal or (lambda i: composition(case0, i)), prepare or (lambda i: i)
    guess = first_guess(case0, inputs)
    x0, u, J = np.array([guess["coke"], guess["Fb"]]), np.zeros(2), np.array(JACOBIAN)
    f, history, best, last = init, [], None, None
    for run in range(max_runs):
        coke, Fb = x0 * np.exp(u)
        i = prepare({**inputs, "coke": float(coke), "Fb": float(Fb)})
        over, kin_over, sets = build(i)
        case, kin = load_case(furnace, over, kin_over)
        new = simulate2d(furnace, over, kin_over, sets, init=f)
        if f is not None and not _finite(new):                       # a start from too far away: once more from the beginning
            new = simulate2d(furnace, over, kin_over, sets)
        if not _finite(new):
            raise ValueError("the calculation did not find a stable furnace state while looking for the coke rate")
        f, q = new, metal(i)
        mass = {s.name: s.mass for s in q.balance.streams}
        hm = {k: v * mass["Hot metal"] for k, v in q.hot_metal.items()}
        b = furnace_balance(case, kin, f, hm, q.T, slag=mass["Slag"])
        want = b["loss_journal"] if loss is None else loss
        if want is None:
            raise ValueError("Eq. (106) needs the belly and hearth diameter: give the heat loss")
        c = carbon_demand(case0, i, f, hm)
        lost = b["remainder"] + b["outputs"][WALL]
        r = np.array([(c["supplied"] - c["used"]) / c["supplied"], (lost - want) / b["total_in"]])
        history.append(dict(coke=i["coke"], Fb=i["Fb"], carbon=float(r[0]), heat=float(r[1]), loss=lost, settled=f.meta["converged"],
                            iterations=f.meta["iterations"]))
        if callback:
            callback(history)
        size = float(np.max(np.abs(r)))
        ok = size < tol and f.meta["converged"]
        if best is None or ok or size < best[0]:
            best = (size, CokeRate(i, case, kin, f, q, b, want, ok, history))
        if ok or sum(max(abs(h["carbon"]), abs(h["heat"])) < tol for h in history) >= 3:      # balances met, but the 2D run does not settle
            break
        if last is not None:
            du, dr = u - last[0], r - last[1]
            if du @ du > 1e-6:                                       # smaller steps only measure the tolerance of the 2D run
                J_new = J + np.outer(dr - J @ du, du) / (du @ du)
                if np.linalg.det(J_new) > 0.2:                       # keep the last one if a run did not settle and spoils it
                    J = J_new
        last = (u.copy(), r)
        step = -np.linalg.solve(J, r)
        u = u + step * min(1.0, MAX_STEP / max(float(np.max(np.abs(step))), 1e-12))
    return best[1]


def _finite(f: Field2D) -> bool:
    return all(math.isfinite(v) for v in f.meta["top_gas"].values())
