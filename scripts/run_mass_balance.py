"""Overall mass balance of a furnace (Muchi 1967 Tables 1, 3, 4, 5).

    python scripts/run_mass_balance.py A            # tables (CSV) and Sankey + pies (HTML) in results/
    python scripts/run_mass_balance.py D --observed # Table 4 observed outputs
    python scripts/run_mass_balance.py A --computed # outputs computed from the inputs (edit the yaml to vary)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from bfmodel import load_case  # noqa: E402
from bfmodel.compounds import compound_balance  # noqa: E402
from bfmodel.massbalance import compute  # noqa: E402
from bfmodel.plotmass import pies_figure, sankey_figure  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("furnace", choices=["A", "D"])
    ap.add_argument("--observed", action="store_true", help="use Table 4 observed outputs")
    ap.add_argument("--computed", action="store_true",
                    help="compute hot metal, slag and top gas from the inputs (element balances)")
    a = ap.parse_args()
    case, _ = load_case(a.furnace)
    b = compute(case, observed=a.observed, predicted=a.computed)
    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    tag = f"{a.furnace}{'_observed' if a.observed else ''}{'_computed' if a.computed else ''}"
    pd.DataFrame(b.table()).to_csv(out / f"mass_balance_{tag}.csv", index=False)
    pd.DataFrame(b.element_table()).to_csv(out / f"mass_balance_elements_{tag}.csv", index=False)
    pd.DataFrame([{"compound": q["compound"], **{f"in: {n}": v for n, v in q["inputs"].items()}, "total in": q["total_in"],
                   **{f"out: {n}": v for n, v in q["outputs"].items()}, "total out": q["total_out"], "used up / formed": q["converted"],
                   "difference": q["difference"]} for q in compound_balance(b)]).round(1).to_csv(out / f"mass_balance_compounds_{tag}.csv", index=False)
    print(f"B.F. ({a.furnace}): inputs {b.total_in / 1e3:.1f} t/hr, outputs {b.total_out / 1e3:.1f} t/hr, "
          f"closure {100 * b.closure:.2f} %")
    for r in b.element_table():
        print(f"  {r['element']:>2}: {r['closure_pct']:.1f} %")
    sk = sankey_figure(b, f"Mass flow (t/hr), B.F. ({a.furnace})")
    pi = pies_figure(b)
    html = out / f"mass_balance_{tag}.html"
    html.write_text("<html><body>" + sk.to_html(full_html=False, include_plotlyjs="cdn")
                    + pi.to_html(full_html=False, include_plotlyjs=False) + "</body></html>", encoding="utf-8")
    print("written to", out)


if __name__ == "__main__":
    main()
