"""Water-gas shift on the ore against the pellet bed of Kemppainen et al., ISIJ Int. 54 (2014) 801 (README list 3l).

Tube of 80 mm, void 0.45, 15 Nl/min of 17 % CO, 8 % H2O, 25 % CO2, 50 % N2, pellets reduced to magnetite, 500 C, close to 1 atm. Measured: 4 to 6 % H2
in the gas, nearly the equilibrium after 5 to 10 cm, equilibrium after 15 cm. ASSUMED: 3700 kg/m3 for one pellet (not printed), one temperature, plug flow.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bfmodel import kinetics_vec as kv, load_case  # noqa: E402


def bed(factor=1.0, T=773.15, depth=0.15, n=3000, void=0.45, pellet=3700.0, on_ore=True):
    """H2 share of the gas over the depth, and its value at equilibrium."""
    kin, p = load_case("A")[1], 10332.0                       # kgf/m2
    x, y, w, v = 0.17, 0.25, 0.0, 0.08
    we = float(kv.shift_equilibrium(*(np.array([a]) for a in (x, y, w, v)), np.array([T]), kin)[2][0])
    K = np.exp(kin["R7"]["K7"]["b"] / T + kin["R7"]["K7"]["a"])
    k = factor * float(kv.shift_on_ore(T, T, p, 0.2, 1.0 - void, (1.0 - void) * pellet, kin)) if on_ore else 0.0
    flux = 15e-3 * 60 / 22.4 / (np.pi * 0.04 ** 2)            # kgmol/m2 hr
    out, dz = [w], depth / n
    for _ in range(n):
        r = float(kv.shift_rate(x, y, w, v, T, p, void, kin)) + k * (x * v - y * w / K)
        d = min(r * dz / flux, 0.5 * (we - w))
        x, y, w, v = x - d, y + d, w + d, v - d
        out.append(w)
    return np.linspace(0, depth, n + 1), np.array(out), we


if __name__ == "__main__":
    print("H2 [%] in the gas at 5, 10 and 15 cm, 500 C")
    for name, kw in (("gas alone (1970)", dict(on_ore=False)), ("on the ore, as published", {}), ("x 10", dict(factor=10.0)), ("x 25", dict(factor=25.0)), ("x 50", dict(factor=50.0))):
        z, h, we = bed(**kw)
        print(f"{name:28s}" + "".join(f"{100 * np.interp(d, z, h):7.2f}" for d in (0.05, 0.10, 0.15)) + f"   equilibrium {100 * we:.2f}")
