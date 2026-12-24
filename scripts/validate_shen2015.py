"""2D model against Shen et al., Metall. Mater. Trans. B 46 (2015) 432, Figs. 13-17: errors per variable.

    python scripts/validate_shen2015.py              the settings of the page Validation (about 30 s)
    python scripts/validate_shen2015.py --layers     also other moments, thicknesses and grids of the layers (about 1 minute on 4 cores)
    python scripts/validate_shen2015.py --flow       also changes to the burden flow and the liquid (about 8 minutes on 4 cores)
    python scripts/validate_shen2015.py --variants   also single changes of the inputs (about 2 minutes on 4 cores)
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from bfmodel import shen2015 as sh  # noqa: E402
from bfmodel.zones2d import boundary_depth  # noqa: E402

RUNS = [("settings of the journal", "journal", {}), ("the same, every layer", "layers", {}), ("burden flow and liquid", "flow", {}), ("simulator, current", "simulator", {})]
OLD = {"model2d": {"coke_heat": False, "liquid": {"heat": 0.003}}, "heat_exchange": {"factor_coke": None}}           # before Dec 25, 2026
FLOW = [("before: one specific heat", OLD), ("one specific heat, refitted", {"model2d": {"coke_heat": False, "liquid": {"heat": 0.0035}}}),
        ("coke factor 0.2, refitted", {"model2d": {"liquid": {"heat": 0.0006}}, "heat_exchange": {"factor_coke": None}})] + [
    (f"liquid heat exchange x {h}", {"model2d": {"liquid": {"heat": h}}}) for h in (0.0003, 0.0004, 0.0006, 0.001, 0.003, 1.0)] + [
    ("k2 x 5", {"kinetics": {"R2": {"k2": {"multiplier": 5.0}}}}), ("heat of fusion x 1.1", {"operation": {"heat_of_fusion": 145.0}}),
    ("coke factor 0.5", {"heat_exchange": {"factor_coke": 0.5}}), ("no sideways flow", {"model2d": {"burden_flow": "columns"}}),
    ("liquid volume 0.005", {"model2d": {"liquid": {"holdup": 0.005}}}), ("rows of 0.1 m", {"grid": {"dz": 0.1}}), ("20 columns", {"grid": {"nr": 20}})]
LAYERS = [(f"phase {p}", {"layers": {"phase": p}}) for p in (0.25, 0.5, 0.75)] + [
    ("pair 0.5 m", {"layers": {"pair_height": 0.5}}), ("pair 1.2 m", {"layers": {"pair_height": 1.2}}),
    ("ore size x 0.4 when soft", {"burden": {"size_cohesive_factor": 0.4}}), ("rows of 0.05 m", {"grid": {"dz": 0.05}}),
    ("20 columns", {"grid": {"nr": 20}})]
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
            + f" | pressure drop {(f.meta['p_bottom'] - 1.0332e4 * sh.config()['operation']['p_top']) * 9.80665e-3:.0f} kPa"
            + f" | cohesive zone axis/wall {up[0]:.1f}/{up[-1]:.1f} to {lo[0]:.1f}/{lo[-1]:.1f} m")


if __name__ == "__main__":
    jobs = RUNS + ([(n, "journal", o) for n, o in VARIANTS] if "--variants" in sys.argv else [])
    jobs += [(n, "layers", o) for n, o in LAYERS] if "--layers" in sys.argv else []
    jobs += [(n, "flow", o) for n, o in FLOW] if "--flow" in sys.argv else []
    with ProcessPoolExecutor(4) as pool:
        for text in pool.map(line, jobs):
            print(text, flush=True)
    print("journal:", sh.journal_checks())
