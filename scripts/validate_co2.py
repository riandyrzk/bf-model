"""CO2 and energy of the blast furnace against Muchi (1967), Table 4, and the effect of the inputs (README list 3m).

python scripts/validate_co2.py
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from bfmodel import load_case, simulate2d  # noqa: E402
from bfmodel.energy import charged_co2, energy_and_co2, journal_co2, model2d_co2  # noqa: E402
from bfmodel.operating import CORRECTED_2D, CORRECTED_KINETICS, START_ORE_SHARE, corrected_overrides, default_inputs, model_overrides, ore_profile, predicted_balance  # noqa: E402


def result(name, inputs):
    case0, _ = load_case(name)
    case, _ = load_case(name, model_overrides(case0, inputs))
    return energy_and_co2(case, predicted_balance(case0, inputs))


def main():
    for n in ("A", "D"):
        case, _ = load_case(n)
        base = default_inputs(case)
        r = result(n, base)
        start = ore_profile(START_ORE_SHARE)
        runs = {"journal, measured": journal_co2(case, True), "journal, calculated": journal_co2(case), "element balance": r,
                "2D model": model2d_co2(simulate2d(n, settings=start), r["hot_metal"]),
                "2D model, corrected heat": model2d_co2(simulate2d(n, corrected_overrides(case), CORRECTED_KINETICS, {**start, **CORRECTED_2D}), r["hot_metal"])}
        print(f"\nFurnace {n}: kg CO2 / t hot metal (total from the measured charge, no gas analysis: {charged_co2(case):.0f})")
        ref = runs["journal, measured"]
        for k, v in runs.items():
            print(f"  {k:26s} in top gas {v['direct']:5.0f} ({100 * (v['direct'] / ref['direct'] - 1):+5.1f} %)   CO as CO2 {v['from_CO']:5.0f}   "
                  f"total {v['total']:5.0f} ({100 * (v['total'] / ref['total'] - 1):+5.1f} %)   eta_CO {100 * v['eta']:.1f} %")
        print("  energy GJ/t:", {k: round(v, 2) for k, v in r["energy"].items()}, f"gross {r['gross']:.2f} top gas {r['top_gas_energy']:.2f} net {r['net']:.2f}",
              f"gas {r['gas_MJ_Nm3']:.2f} MJ/Nm3")
        print("  carbon sources:", {k: round(v) for k, v in r["sources"].items()})
    print("\nFurnace A, one input changed (the others as in the file):")
    b = default_inputs(load_case("A")[0])
    for lab, ch in (("start", {}), ("coke -5 t/h", {"coke": b["coke"] - 5}), ("coke +5 t/h", {"coke": b["coke"] + 5}), ("PCI 15 t/h instead of 14 t/h coke", {"pci": 15.0, "coke": b["coke"] - 14}),
                    ("oxygen +3 %, same blast", {"O2_enrichment": 3.0}), ("limestone 0", {"limestone": 0.0}), ("blast +100 C", {"T_blast": b["T_blast"] + 100}),
                    ("30 t/h pellet for sinter", {"sinter": b["sinter"] - 30, "pellet": b["pellet"] + 30})):
        q = result("A", {**b, **ch})
        print(f"  {lab:36s} CO2 {q['direct']:5.0f}  total {q['total']:5.0f}   gross {q['gross']:5.2f}  top gas {q['top_gas_energy']:5.2f}  net {q['net']:5.2f}  eta {100 * q['eta']:.1f}")


if __name__ == "__main__":
    main()
