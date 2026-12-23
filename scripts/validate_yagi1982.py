"""Errors against Yagi, Takeda & Omori, Trans. ISIJ 22 (1982) 884-892.

    python scripts/validate_yagi1982.py              ->  errors of the cases in Figs. 4, 5, 8 and 9
    python scripts/validate_yagi1982.py --refine 3   ->  the same with every element side divided by 3
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from bfmodel import yagi1982 as y  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--refine", type=int, default=1)
    a = ap.parse_args()
    for case in y.config()["views"]:
        res = y.solve(case, a.refine)
        print(f"Case {case}  converged {res.meta['converged']}  nodes {len(res.mesh.r)}")
        for e in y.errors(res):
            print(f"  {e['variable']:7s} error {e['nrmse']:5.1f} %   rmse {e['rmse']:.4g}   bias {e['bias']:+.3g}   n {e['n']}")
        if case in ("A", "B"):
            q = y.heat_balance(res)
            print(f"  heat given by the gas {q['gas']:.0f} MW, taken up by the burden {q['solid']:.0f} MW")
    top = y.config()["operation"]["P_top"]
    drop = {c: (y.solve(c, a.refine).P.max() - top) / 1e3 for c in "12345"}
    print("Pressure drop [kPa]:", "  ".join(f"case {c} {v:.1f}" for c, v in drop.items()))


if __name__ == "__main__":
    main()
