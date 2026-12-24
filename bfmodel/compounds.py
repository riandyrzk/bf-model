"""Balance of the solid compounds: Fe2O3, Fe3O4, FeO, Fe, SiO2, Al2O3, CaO, MgO and MnO, in and out [kg/hr].

Every material brings its compounds in; they leave with the hot metal, the slag and the dust of the top gas. The gas itself carries
none of them. The numbers come from the streams of massbalance.py, so nothing is calculated a second time.

  Iron        The oxides are used up and become metallic iron, so one by one they do not balance: ``converted`` = out - in.
              Only the total iron has a difference that tests the balance.
  Si and Mn   of the hot metal are given as SiO2 and MnO, so that these rows balance too.
  FeO         An analysis gives total iron and FeO. ``magnetite=True`` counts the FeO as part of magnetite, Fe3O4 = FeO + Fe2O3.

Assumptions: README list 3k.
"""
from __future__ import annotations

from .massbalance import MassBalance, compute, frac, mw

IRON = ("Fe2O3", "Fe3O4", "FeO", "Fe")
GANGUE = ("SiO2", "Al2O3", "CaO", "MgO", "MnO")
TOTAL_FE = "Fe total"
ROWS = (*IRON, TOTAL_FE, *GANGUE)
OUTPUTS = ("Hot metal", "Slag", "Dust")


def with_magnetite(c: dict) -> dict:
    """FeO and Fe2O3 joined to Fe3O4 as far as both are there; the rest stays what it is."""
    n = min(c.get("FeO", 0.0) / mw("FeO"), c.get("Fe2O3", 0.0) / mw("Fe2O3"))
    if n <= 0:
        return dict(c)
    return {**c, "FeO": max(c["FeO"] - n * mw("FeO"), 0.0), "Fe2O3": max(c["Fe2O3"] - n * mw("Fe2O3"), 0.0), "Fe3O4": n * mw("Fe3O4")}


def total_iron(c: dict) -> float:
    return c.get("Fe", 0.0) + sum(c.get(k, 0.0) * frac(k, "Fe") for k in IRON[:3])


def streams(b: MassBalance, kind: str, magnetite: bool = True) -> dict:
    """{stream: {row: kg/hr}} of one side; streams that hold none of the compounds are left out."""
    out = {}
    for s in b.streams:
        if s.kind == kind and any(s.compounds.values()):
            c = with_magnetite(s.compounds) if magnetite else s.compounds
            out[s.name] = {**{k: c.get(k, 0.0) for k in ROWS if k != TOTAL_FE}, TOTAL_FE: total_iron(c)}
    return out


def compound_balance(b: MassBalance, magnetite: bool = True) -> list[dict]:
    """One dict per row [kg/hr]: ``inputs`` and ``outputs`` by stream, their sums ``total_in`` and ``total_out``, ``converted`` (iron
    compounds: out - in), ``difference`` (all other rows: out - in) and ``closure`` (out / in)."""
    ins, outs = streams(b, "in", magnetite), streams(b, "out", magnetite)
    rows = []
    for r in ROWS:
        i, o = {n: c[r] for n, c in ins.items()}, {n: c[r] for n, c in outs.items()}
        ti, to = sum(i.values()), sum(o.values())
        iron = r in IRON
        rows.append(dict(compound=r, inputs=i, outputs=o, total_in=ti, total_out=to, converted=to - ti if iron else None,
                         difference=None if iron else to - ti, closure=None if iron or not ti else to / ti))
    return rows


def measured_check(case: dict, b: MassBalance) -> list[dict]:
    """The inputs of ``b`` against the hot metal and slag measured in the journal (Table 4, observed) with their analyses.

    ``compound_balance`` closes because the slag is calculated as the remainder; this comparison does not, so it is the real test.
    MnO is left out: the journal does not analyse it in the slag. Only for the file's own inputs."""
    out = streams(compute(case, observed=True), "out")
    rows = []
    for r in (TOTAL_FE, *GANGUE):
        if r == "MnO":
            continue
        ti, to = sum(c[r] for c in streams(b, "in").values()), sum(c[r] for c in out.values())
        rows.append(dict(compound=r, total_in=ti, total_out=to, difference=to - ti, closure=to / ti))
    return rows
