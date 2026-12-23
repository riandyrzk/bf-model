"""Comparison of model profiles with points read from the paper's Figs. 6 and 7.

``assess`` adds the verdict per variable used by the app page Validation; cases and tolerance are in data/validation.yaml.
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from .config import DATA_DIR, load_yaml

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


def compare(profile, furnace: str, points: dict | None = None) -> list[dict]:
    """Per-variable error table: mean absolute error between model and paper points.

    points: {variable: (z, value)}; default = the points of Muchi (1967) for this furnace.
    """
    out = []
    for var, (z, val) in (load_paper_points(furnace) if points is None else points).items():
        if var not in profile.data:
            continue
        inside = z <= profile.z[-1] + 0.15          # no comparison below the end of the model
        z, val = z[inside], val[inside]
        if not len(z):
            continue
        model = np.interp(z, profile.z, profile[var])
        err = model - val
        out.append(dict(variable=var, n=len(z), mae=float(np.mean(np.abs(err))),
                        max_abs=float(np.max(np.abs(err))), z_max=float(z[np.argmax(np.abs(err))]),
                        rmse=float(np.sqrt(np.mean(err ** 2))), bias=float(np.mean(err)),
                        points=[(float(a), float(b), float(c)) for a, b, c in zip(z, val, model)]))
    return out


def score(profile, furnace: str) -> float:
    """Single number used for calibration: normalised MAE on T, y, x, fs, fl."""
    scale = {"T": 100.0, "y": 0.02, "x": 0.02, "fs": 0.1, "fl": 0.2}
    rows = compare(profile, furnace)
    vals = [r["mae"] / scale[r["variable"]] for r in rows if r["variable"] in scale]
    return float(np.mean(vals)) if vals else float("nan")


def validation_settings() -> dict:
    return load_yaml(DATA_DIR / "validation.yaml")


def assess(profile, furnace: str, tol: dict | None = None, points: dict | None = None) -> list[dict]:
    """``compare`` plus nrmse (RMSE / mean of the paper's points, %), nrmse_range (RMSE / range, %), grade and verdict.

    ok is True / False, or None where there are too few points to judge.
    """
    tol = tol or validation_settings()["tolerance"]
    out = []
    for r in compare(profile, furnace, points):
        val = np.array([b for _, b, _ in r["points"]])
        mean, span = float(np.mean(np.abs(val))), float(np.ptp(val))
        n = 100 * r["rmse"] / mean if mean else float("inf")
        grade = next((name for lim, name in tol["classes"] if n < lim), "poor")
        ok = None if r["n"] < tol["min_points"] else n < tol["accept"]
        out.append({**r, "nrmse": n, "nrmse_range": 100 * r["rmse"] / span if span else float("nan"),
                    "grade": grade if ok is not None else "too few points", "ok": ok})
    return out
