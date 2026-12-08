"""Comparison of model profiles with points read from the paper's Figs. 6 and 7."""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

VALID_DIR = Path(__file__).resolve().parent.parent / "validation"
FIG_FILES = {"A": "paper_fig6_A.csv", "D": "paper_fig7_D.csv"}


def load_paper_points(furnace: str) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    path = VALID_DIR / FIG_FILES.get(furnace, "")
    if not path.is_file():
        return {}
    pts: dict[str, list] = {}
    with open(path, encoding="utf-8") as fh:
        rows = [r for r in fh if not r.startswith("#")]
    for r in csv.DictReader(rows):
        pts.setdefault(r["variable"], []).append((float(r["z"]), float(r["value"])))
    return {k: (np.array([a for a, _ in v]), np.array([b for _, b in v])) for k, v in pts.items()}


def compare(profile, furnace: str) -> list[dict]:
    """Per-variable error table: mean absolute error between model and paper points."""
    out = []
    for var, (z, val) in load_paper_points(furnace).items():
        if var not in profile.data:
            continue
        model = np.interp(z, profile.z, profile[var])
        err = model - val
        out.append(dict(variable=var, n=len(z), mae=float(np.mean(np.abs(err))),
                        max_abs=float(np.max(np.abs(err))),
                        points=[(float(a), float(b), float(c)) for a, b, c in zip(z, val, model)]))
    return out


def score(profile, furnace: str) -> float:
    """Single number used for calibration: normalised MAE on T, y, x, fs, fl."""
    scale = {"T": 100.0, "y": 0.02, "x": 0.02, "fs": 0.1, "fl": 0.2}
    rows = compare(profile, furnace)
    vals = [r["mae"] / scale[r["variable"]] for r in rows if r["variable"] in scale]
    return float(np.mean(vals)) if vals else float("nan")
