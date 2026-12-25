"""What moves the coke rate: every factor of bfmodel/cokefactors.py for furnaces A and D (README list 3q).

    python scripts/compare_coke_factors.py       # about 2 min on 4 cores; writes results/coke_factors.csv
"""
from __future__ import annotations

import os
import sys
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from bfmodel.cokefactors import FACTORS, solve_factor  # noqa: E402
from bfmodel.cokerate import solve_coke_rate  # noqa: E402
from bfmodel.operating import ore_profile  # noqa: E402

BASE = {}


def base(furnace):
    return furnace, solve_coke_rate(furnace, settings=ore_profile())


def start(bases):
    BASE.update(bases)


def run(furnace, key):
    b = BASE[furnace]
    try:
        r = solve_factor(furnace, key, b)
    except ValueError as exc:
        return dict(furnace=furnace, factor=key, error=str(exc))
    return dict(furnace=furnace, base=b.coke_rate, **r)


def main():
    with Pool(2) as pool:
        bases = dict(pool.map(base, "AD"))
    with Pool(4, initializer=start, initargs=(bases,)) as pool:
        d = pd.DataFrame(pool.starmap(run, [(f, k) for f in "AD" for k in FACTORS], chunksize=1)).round(2)
    d.to_csv(ROOT / "results" / "coke_factors.csv", index=False)
    print(d.to_string())


if __name__ == "__main__":
    main()
