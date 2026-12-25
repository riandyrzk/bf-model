"""Design calculation (bfmodel/design.py, README list 3r) for the hot metal of furnaces A and D against the measured coke rate and blast of Muchi (1967).

Nothing is fitted: r_d and the hydrogen use are the start values of data/design.yaml, the heat losses Eq. (106).
    python scripts/validate_design.py        writes results/design.csv
"""
import csv
import sys
from pathlib import Path

from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from bfmodel.design import design, gas_limit, journal_values, with_process      # noqa: E402

CHANGES = {"start values": {}, "r_d 0.40": {"r_d": 0.40}, "r_d 0.50": {"r_d": 0.50}, "hydrogen use 0.20": {"eta_H2": 0.20}, "hydrogen use 0.42": {"eta_H2": 0.42},
           "heat losses +100 MJ/t": 100.0, "top gas +50 C": {"T_top": 532.15}}

rows = []
for n in "AD":
    case, spec, m = journal_values(n)
    rows.append(dict(furnace=n, case="measured", **{k: round(v, 1) for k, v in m.items()}))
    loss = spec["process"]["heat_loss"]
    r_d = brentq(lambda r: design(case, with_process(spec, r_d=r)).rates["coke"] - m["coke"], 0.3, 0.7, xtol=1e-4)
    for c, ch in {**CHANGES, "r_d for measured coke": {"r_d": r_d}}.items():
        s = with_process(spec, **({"heat_loss": loss + ch} if isinstance(ch, float) else ch))
        d = design(case, s)
        rows.append(dict(furnace=n, case=c, coke=round(d.rates["coke"], 1), blast=round(d.blast, 1), limestone=round(d.rates["limestone"], 1),
                         ore=round(sum(d.rates[k] for k in ("sinter", "lump_ore", "pellet")), 1), slag=round(d.slag, 1), r_d=round(s["process"]["r_d"], 3),
                         eta_CO=round(100 * d.heat["eta_CO"], 1), CO=round(100 * d.balance.top_gas["CO"], 1), CO2=round(100 * d.balance.top_gas["CO2"], 1),
                         gas_limit=round(gas_limit(case, s), 1)))
out = ROOT / "results" / "design.csv"
with open(out, "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, rows[1])
    w.writeheader()
    w.writerows(rows)
print(out.read_text())
