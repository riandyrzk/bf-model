"""2D model against Shen et al., Metall. Mater. Trans. B 46 (2015) 432, Figs. 13-17: errors per variable.

    python scripts/validate_shen2015.py              both settings (about 30 s)
    python scripts/validate_shen2015.py --variants   also single changes of the inputs (about 2 minutes on 4 cores)
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from bfmodel import shen2015 as sh  # noqa: E402
from bfmodel.zones2d import boundary_depth  # noqa: E402

RUNS = [("settings of the journal", "journal", {}), ("simulator, current", "simulator", {})]
VARIANTS = [("wall loss, Muchi Eq. 83", {"wall_loss_factor": 1.0}), ("gas +10 %", {"operation": {"gas_volume": 1662.0}}),
            ("gas -10 %", {"operation": {"gas_volume": 1360.0}}), ("no heat of fusion", {"model2d": {"latent_heat": False}}),
            ("heat of fusion x 0.5", {"operation": {"heat_of_fusion": 66.0}}), ("switch at 1273 K", {"model2d": {"t_solution_loss": 1273.0}}),
            ("k2 x 10", {"kinetics": {"R2": {"k2": {"A": 2.99e14}}}}), ("k2 / 10", {"kinetics": {"R2": {"k2": {"A": 2.99e12}}}}),
            ("Muchi heat transfer", {"heat_exchange": {"factor": 1.0, "Re_factor": 1.0, "factor_hot": None}}),
            ("belly 8.5 m", {"furnace": {"Db": 8.5}}), ("rows of 0.1 m", {"grid": {"dz": 0.1}}), ("20 columns", {"grid": {"nr": 20}})]


def line(job) -> str:
    name, setting, over = job
    f = sh.run(over, setting=setting)
    tg, up, lo = f.meta["top_gas"], boundary_depth(f, 1473.0), boundary_depth(f, 1673.0)
    e = {r["variable"]: r for r in sh.errors(f)}
    return (f"{name:26s} {'' if f.meta['converged'] else 'NOT SETTLED '}error % of range: "
            + ", ".join(f"{k} {e[k]['pct_range']:.1f}" for k in ("Ts", "wCO", "eta", "fs", "MFcoke", "MFore"))
            + f" | T {e['Ts']['rmse']:.0f} K, mean {e['Ts']['bias']:+.0f} K | top gas utilisation {100 * tg['y'] / (tg['x'] + tg['y']):.1f} vol %"
            + f" | cohesive zone axis/wall {up[0]:.1f}/{up[-1]:.1f} to {lo[0]:.1f}/{lo[-1]:.1f} m")


if __name__ == "__main__":
    jobs = RUNS + ([(n, "journal", o) for n, o in VARIANTS] if "--variants" in sys.argv else [])
    with ProcessPoolExecutor(4) as pool:
        for text in pool.map(line, jobs):
            print(text, flush=True)
    print("journal:", sh.journal_checks())
