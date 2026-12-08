"""Step-by-step check of the CO indirect-reduction rate R1* against the paper.

1. Fig. 1: rate constant k1 of Eq. (13) against the Arrhenius line.
2. Fig. 2: single hematite particles reduced in CO (gas CO fraction from the CSV). Eq. (2) is integrated in time
   for one particle with the same rate function the furnace model uses
   (bfmodel.kinetics.rate_R1, with N = 1), and compared with the measured f_s.

    python scripts/validate_R1.py
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

from bfmodel import kinetics as kn  # noqa: E402
from bfmodel import properties as pr  # noqa: E402
from bfmodel.config import load_case  # noqa: E402

RHO_HEMATITE = 5240.0      # kg/m3, dense Fe2O3 (assumed)
M_FE2O3 = 159.7


def k1_cm_min(t, kin):
    c = kin["R1"]["k1"]
    return c["A"] * math.exp(-c["Ea_over_R"] / t) * 100.0 / 60.0


def single_particle(dp, T, u, eps_p, theta_end_min, kin, x=1.0, y=0.0, n=4000):
    """Integrate f_s(theta) for one particle in a gas of fixed composition (1 atm)."""
    env = dict(dp=dp, N_ore=1.0, phi_ore=1.0,
               eps_v=0.53 + 0.47 * eps_p, xi=0.238 * eps_p + 0.04)       # Eqs. (10)-(11)
    rho_std = 1.2507 * (1 - y) + 1.9768 * y
    rho_act = rho_std * pr.T_STD / T
    G = rho_act * u * 3600.0                                              # kg/m2 hr
    # kgmol of removable oxygen in the particle (3 O per Fe2O3)
    nO = math.pi * dp ** 3 / 6 * RHO_HEMATITE * (1 - eps_p) / M_FE2O3 * 3.0
    th = np.linspace(0.0, theta_end_min / 60.0, n + 1)                    # hr
    fs = np.zeros_like(th)
    for i in range(n):
        h = th[i + 1] - th[i]

        def f(F):
            s = kn.LocalState(T=T, t=T, fs=min(F, 1 - 1e-9), fl=0.0, x=x, y=y, w=0.0, v=0.0,
                              p=pr.P_STD, rho=rho_std, G=G)
            return kn.rate_R1(s, env, kin, {}) / nO                       # 1/hr
        k_1 = f(fs[i]); k_2 = f(fs[i] + h * k_1 / 2); k_3 = f(fs[i] + h * k_2 / 2); k_4 = f(fs[i] + h * k_3)
        fs[i + 1] = min(fs[i] + h * (k_1 + 2 * k_2 + 2 * k_3 + k_4) / 6, 1.0)
    return th * 60.0, fs


def main():
    _, kin = load_case("A")
    print("Step 1 - Fig. 1, rate constant k1 (Eq. 13), log10 k1 [cm/min]:")
    for inv in (0.8, 1.0, 1.2, 1.5):
        t = 1000.0 / inv
        print(f"   1/t = {inv:.1f}e-3 1/K  (t = {t:6.0f} K):  log k1 = {math.log10(k1_cm_min(t, kin)):.2f}")
    print("   Activation energy: 3460 * 1.987 = %.2f kcal/mol (paper: 6.9)" % (3460 * 1.987 / 1000))

    rows = []
    with open(ROOT / "validation" / "paper_fig2_R1.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(r for r in fh if not r.startswith("#")))
    print("\nStep 2 - Fig. 2, single particles (gas CO fraction from validation/paper_fig2_R1.csv):")
    out = {}
    for case in sorted({r["case"] for r in rows}, key=int):
        pts = [r for r in rows if r["case"] == case]
        r0 = pts[0]
        dp, T, u, ep = float(r0["dp_cm"]) / 100, float(r0["T"]), float(r0["u_cm_s"]) / 100, float(r0["eps_p"])
        xg = float(r0.get("x_CO") or 1.0)
        th, fs = single_particle(dp, T, u, ep, 200.0, kin, x=xg)
        tp = np.array([float(r["theta"]) for r in pts]); fp = np.array([float(r["fs"]) for r in pts])
        fm = np.interp(tp, th, fs)
        out[case] = (th, fs, tp, fp)
        print(f"   ref.{case}: dp={dp*100:.2f} cm T={T:.0f} K eps_p={ep:.3f} CO={xg:.0%}  mean |error| = {np.mean(np.abs(fm - fp)):.3f}")
        for a, b, c in zip(tp, fp, fm):
            print(f"      theta={a:6.1f} min  paper fs={b:.3f}  model fs={c:.3f}")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(7, 5))
        for case, (th, fs, tp, fp) in out.items():
            ln, = ax.plot(th, fs, label=f"model, ref.{case}")
            ax.plot(tp, fp, "o", mfc="none", color=ln.get_color(), label=f"paper Fig. 2, ref.{case}")
        ax.set_xlabel("theta [min]"); ax.set_ylabel("f_s"); ax.set_xlim(0, 200); ax.set_ylim(0, 1.05)
        ax.grid(alpha=0.3); ax.legend(fontsize=8); ax.set_title("R1 single-particle check (Muchi 1967, Fig. 2)")
        (ROOT / "results").mkdir(exist_ok=True)
        fig.tight_layout(); fig.savefig(ROOT / "results" / "validate_R1_fig2.png", dpi=110)
        print("\nPlot: results/validate_R1_fig2.png")
    except ImportError:
        pass


if __name__ == "__main__":
    main()
