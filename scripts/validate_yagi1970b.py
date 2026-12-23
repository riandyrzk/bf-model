"""Compute all runs of the productivity validation (Yagi & Muchi 1970, p. 392) and store them.

    python scripts/validate_yagi1970b.py [--jobs 4]     ->  results/yagi1970b_operation.csv  (a few minutes)
    python scripts/validate_yagi1970b.py --report       ->  print the errors of the stored runs
"""
import argparse
import csv
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from bfmodel import yagi1970b as yb  # noqa: E402

STEPS = {"3": 7, "4": 6, "5": 9, "6": 5, "7": 5, "9": 8}


def jobs(setting: str, t: float) -> list[tuple]:
    pts, out = yb.operation_points(), []
    for fig, f in yb.config()["figures"].items():
        for s in f["series"]:
            x = pts[fig, s, "Wp"][0]
            lo, hi = min(x[0], pts[fig, s, "Cr"][0][0]), max(x[-1], pts[fig, s, "Cr"][0][-1])
            xs = np.geomspace(lo, hi, STEPS[fig]) if fig in "35" else np.linspace(lo, hi, STEPS[fig])
            out.append((fig, s, setting, [float(v) for v in xs], t))
    return out + [("profile", c, setting, [0.0], t) for c in yb.config()["profiles"]]


def report() -> None:
    for s in yb.config()["settings"]:
        print(s, "not solved:", [(r["figure"], r["series"], r["x"]) for r in yb.stored() if r["setting"] == s and not r["ok"]])
        for r in yb.errors(s):
            ch = "  ".join(f"{n}: {a:+.1f} / {b:+.1f} %" for n, a, b in r["change"])
            print(f"  Fig. {r['figure']} {r['output']}  error {r['nrmse']:4.1f} %  max {r['max_pct']:4.1f} %   change journal/model  {ch}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    ap.add_argument("--report", action="store_true")
    a = ap.parse_args()
    if not a.report:
        os.environ.setdefault("OMP_NUM_THREADS", "1")
        with ProcessPoolExecutor(a.jobs) as ex:
            names = list(yb.config()["settings"])
            todo = [j for s, t in zip(names, ex.map(yb.target_temperature, names)) for j in jobs(s, t)]
            todo.sort(key=lambda j: -len(j[3]))
            futures = {ex.submit(yb.curve, *j): j for j in todo}
            rows = []
            for f in as_completed(futures):
                rows += f.result()
                print("done", *futures[f][:3], flush=True)
        rows.sort(key=lambda r: (r["setting"], r["figure"], r["series"], r["x"]))
        with open(yb.RESULTS, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, yb.FIELDS)
            w.writeheader()
            w.writerows({k: f"{v:.6g}" if isinstance(v, float) else v for k, v in r.items()} for r in rows)
    report()


if __name__ == "__main__":
    main()
