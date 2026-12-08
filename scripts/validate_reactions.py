"""Validate all 7 reactions against Muchi (1967) and save one PNG per reaction.

    python scripts/validate_reactions.py
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from bfmodel.reaction_checks import build, color_index  # noqa: E402


def main(out: Path | None = None, ncols: int = 3):
    checks, _ = build()
    out = out or ROOT / "results"
    out.mkdir(exist_ok=True)
    for c in checks:
        print(f"\n{c.title}\n  Paper data: {c.paper_data}\n  Result: {c.verdict}")
        for m in c.metrics:
            print(f"    {m['check']:<45s} n={m['n']:3d}  mean |error| = {m['mean_abs_error']:.4g}")
        n = len(c.panels)
        nc = min(n, ncols)
        nr = (n + nc - 1) // nc
        fig, axes = plt.subplots(nr, nc, figsize=(5 * nc, 4.3 * nr), squeeze=False)
        for ax in axes.flat[n:]:
            ax.axis("off")
        for ax, pan in zip(axes.flat, c.panels):
            cidx = color_index(pan)
            for s in pan.series:
                col = f"C{cidx[s.color_key] % 10}"
                if s.kind == "points":
                    ax.plot(s.x, s.y, "o", mfc="none", color=col, label=s.name)
                else:
                    ax.plot(s.x, s.y, "--" if s.dash else "-", color=col, label=s.name)
            if pan.logy:
                ax.set_yscale("log")
            if pan.invert_y:
                ax.invert_yaxis()
            ax.set_title(pan.title, fontsize=9); ax.set_xlabel(pan.xlabel); ax.set_ylabel(pan.ylabel)
            ax.grid(alpha=0.3); ax.legend(fontsize=7)
        fig.suptitle(c.title)
        fig.tight_layout()
        fig.savefig(out / f"validate_{c.key}.png", dpi=100)
        plt.close(fig)
    print(f"\nPlots written to {out}")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=None)
    ap.add_argument("--cols", type=int, default=3)
    a = ap.parse_args()
    main(Path(a.out) if a.out else None, a.cols)
