"""Production figures (production.py) with the measured top gas of Muchi (1967), and how much an error of the measurement moves them.

Usage: python scripts/validate_production.py      -> results/production.csv
"""
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from bfmodel import load_case                                                               # noqa: E402
from bfmodel.composition import composition                                                 # noqa: E402
from bfmodel.operating import default_inputs                                                # noqa: E402
from bfmodel.production import blast_from_gas, heat_use, iron_loss, measured_state          # noqa: E402

T_TOP = 209.0 + 273.15          # K, Muchi (1967) Table 1, both furnaces
CHANGES = {"measured": {}, "CO2 +0.5 points": {"CO2": 0.005}, "CO +0.5 points": {"CO": 0.005}, "H2 +0.5 points": {"H2": 0.005}, "coke +1 %": {"coke": 1.01},
           "blast +5 %": {"Fb": 1.05}, "top gas +50 C": {"T": 50.0}, "charge at 25 C": {"t0": 298.15}, "FeO in slag 0.41 %": {"slag_FeO": 0.0041}}


def run(name, ch):
    case, _ = load_case(name)
    i = default_inputs(case)
    for k in ("coke", "Fb"):
        i[k] *= ch.get(k, 1.0)
    if "slag_FeO" in ch:
        i["slag_FeO"] = ch["slag_FeO"]
    q = composition(case, i)
    gas = {k: case["mass_balance"]["outputs"]["top_gas_observed"][k] + ch.get(k, 0.0) for k in ("CO", "CO2", "H2")}
    air, T = blast_from_gas(q.balance, gas, i["Fb"]), T_TOP + ch.get("T", 0.0)
    u = heat_use(case, q.balance, measured_state(q.balance, gas, T, i["Fb"]), q.T, ch.get("t0", case["top"]["t0"]))
    return dict(blast=round(air["blast"]), leak=round(100 * air["leak"], 1), K_heat=round(100 * u["K_heat"], 1), K_carbon=round(100 * u["K_carbon"], 1),
                eta_H2=round(100 * u["eta_H2"], 1), loss=round(100 * u["losses"] / u["total"], 1), Fe_slag=round(iron_loss(q.balance)["slag"], 2))


rows = [dict(furnace=n, case=c, **run(n, ch)) for n in "AD" for c, ch in CHANGES.items()]
out = ROOT / "results" / "production.csv"
with open(out, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, rows[0])
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print("  ".join(f"{k}={v}" if k not in ("furnace", "case") else f"{v:<18}" for k, v in r.items()))
