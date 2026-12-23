"""Productivity validation against Yagi & Muchi, Trans. ISIJ 10 (1970) 392-405.

The paper gives the blast and asks for the pig iron rate W_p and the carbon ratio C_r. This module does the same
with the 2D model on one radial column. Unknown are the ore rate and the coke rate (limestone follows the ore);
two conditions fix them:

  1  the coke charged covers exactly the carbon that the blast and the reactions gasify (operating.carbon_check);
  2  the burden reaches the tuyeres as hot as in the 1967 operating point of furnace A, run with the same settings.

Condition 2 replaces the hot metal temperature that the authors chose from practice and did not print. Nothing is
fitted to this paper. The runs take minutes, so scripts/validate_yagi1970b.py stores them in results/.
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from .config import DATA_DIR, deep_merge, load_case, load_yaml
from .model2d import simulate2d
from .operating import ORES, carbon_check, default_inputs, model_overrides, predicted_balance
from .yagi1970 import shorten_shaft

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results" / "yagi1970b_operation.csv"
FIELDS = ["setting", "figure", "series", "x", "Wp", "Cr", "k_ore", "k_coke", "carbon_ratio", "t_end", "ok"]
OUTPUTS = ("Wp", "Cr")


def config() -> dict:
    return load_yaml(DATA_DIR / "yagi1970b.yaml")


def _csv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(r for r in fh if not r.startswith("#")))


def operation_points() -> dict:
    """{(figure, series, "Wp" | "Cr"): (x, value)} traced from Figs. 3-7 and 9, sorted by x."""
    out: dict = {}
    for r in _csv(ROOT / "validation" / "yagi1970b_operation.csv"):
        out.setdefault((r["figure"], r["series"], r["output"]), []).append((float(r["x"]), float(r["value"])))
    return {k: tuple(np.array(sorted(v)).T) for k, v in out.items()}


def profile_points(case: str) -> dict:
    """{variable: (z, value)} traced from Figs. 2 and 8 for one of config()["profiles"]."""
    out: dict = {}
    for r in _csv(ROOT / "validation" / "yagi1970b_profiles.csv"):
        if r["case"] == case:
            out.setdefault(r["variable"], []).append((float(r["z"]), float(r["value"])))
    return {k: tuple(np.array(v).T) for k, v in out.items()}


def condition(figure: str, series: str, x: float) -> dict:
    """Operating condition of one point of a figure, or of a profile (figure "profile", series = its name)."""
    cfg = config()
    if figure == "profile":
        return {**cfg["base"], **cfg["profiles"][series]["set"]}
    f = cfg["figures"][figure]
    c = {**cfg["base"], **(f["series"][series] or {}), f["x"]: float(x)}
    if f.get("steam"):
        c["humidity"] += cfg["steam_per_K"] * (c["T_blast"] - cfg["base"]["T_blast"])
    return c


def run(cond: dict, setting: str, k_ore: float, k_coke: float, init=None) -> dict:
    """One run with given ore and coke rates (factors on the 1967 rates of furnace A)."""
    cfg = config()
    s, ref = cfg["settings"][setting], cfg["base"]
    case, _ = load_case("A")
    inp = default_inputs(case)
    o2 = cond["O2"] / 100.0
    for k in (*ORES, "limestone"):
        inp[k] *= k_ore
    inp["coke"] *= k_coke
    inp["oil"] *= cond["Fb"] / inp["Fb"]                      # oil is given per Nm3 of blast (Table 2 of 1967)
    inp.update(Fb=cond["Fb"] * (1.0 + o2), humidity=cond["humidity"] / (1.0 + o2), T_blast=cond["T_blast"],
               O2_enrichment=100.0 * ((0.21 + o2) / (1.0 + o2) - 0.21))
    ov = model_overrides(case, inp)
    size = cond["d_ore"] / ref["d_ore"]
    ov = deep_merge(ov, {
        "geometry": shorten_shaft(case["geometry"], cfg["H_tuyere"]),
        "top": {"p0_gauge": cond["P0"] - 1.0332},
        "burden": {"d_ore": s["d_ore_base"] * size / 1000.0, "N_ore": ov["burden"]["N_ore"] / size ** 3},
        "options": s["options"]})
    f = simulate2d("A", ov, s["kinetics"], settings={**cfg["model2d"], **s["model2d"]}, init=init)
    hm = next(q.mass for q in predicted_balance(case, inp).streams if q.name == "Hot metal")
    comp = case["mass_balance"]["compositions"]
    carbon = inp["coke"] * comp["coke"]["C"] + inp["oil"] * comp["oil"]["C"]
    return dict(field=f, Wp=hm / 1000.0, Cr=1e6 * carbon / hm, carbon_ratio=carbon_check(case, inp, f)["ratio"],
                t_end=float(f.mean("t")[-1]), k_ore=k_ore, k_coke=k_coke, ok=bool(f.meta["converged"]))


def target_temperature(setting: str) -> float:
    """Burden temperature at the tuyeres [K] at the 1967 operating point of furnace A with these settings."""
    return run(config()["base"], setting, 1.0, 1.0)["t_end"]


def solve(cond: dict, setting: str, t_target: float, start: dict | None = None,
          tol_carbon: float = 0.002, tol_t: float = 3.0, max_steps: int = 14) -> dict:
    """Ore and coke rate that meet both conditions (Newton, then Broyden updates). ``start``: a nearby solution."""
    a = np.array([start["k_ore"], start["k_coke"]] if start else [cond["Fb"] / config()["base"]["Fb"]] * 2)
    go = lambda k, i: run(cond, setting, float(k[0]), float(k[1]), i)                       # noqa: E731
    err = lambda q: np.array([q["carbon_ratio"] - 1.0, (q["t_end"] - t_target) / 1000.0])   # noqa: E731
    r = go(a, start and start["field"])
    e, J = err(r), None
    for step in range(max_steps):
        if abs(e[0]) < tol_carbon and abs(e[1]) < tol_t / 1000.0:
            if r["ok"]:
                return r
            r = go(a, None)                                        # not settled from the warm start: start afresh
            e = err(r)
            if r["ok"] and abs(e[0]) < tol_carbon and abs(e[1]) < tol_t / 1000.0:
                return r
        if J is None or step == max_steps // 2:                # new slopes if the first ones did not lead there
            J = np.column_stack([(err(go(a * (1 + 0.01 * u), r["field"])) - e) / (0.01 * a[i])
                                 for i, u in enumerate(np.eye(2))])
        d = np.clip(-np.linalg.solve(J, e), -0.06, 0.06)
        a = a + d
        r = go(a, r["field"])
        e_new = err(r)
        J += np.outer(e_new - e - J @ d, d) / (d @ d)
        e = e_new
    return {**r, "ok": r["ok"] and abs(e[0]) < tol_carbon and abs(e[1]) < tol_t / 1000.0}


def curve(figure: str, series: str, setting: str, xs, t_target: float) -> list[dict]:
    """Solve along one curve, each point started from the one before (large steps are split)."""
    rows, last = [], None
    for i, x in enumerate(xs):
        if last and config()["figures"].get(figure, {}).get("x") == "Fb":       # rates follow the blast closely
            last = {**last, **{k: last[k] * x / xs[i - 1] for k in ("k_ore", "k_coke")}}
        last = solve(condition(figure, series, x), setting, t_target, last)
        rows.append({"setting": setting, "figure": figure, "series": series, "x": float(x), **{k: last[k] for k in FIELDS[4:]}})
    return rows


def stored() -> list[dict]:
    """Rows of results/yagi1970b_operation.csv with numbers converted."""
    return [{k: (v if k in ("setting", "figure", "series") else v == "True" if k == "ok" else float(v))
             for k, v in r.items()} for r in _csv(RESULTS)]


def model_curves(setting: str, rows: list[dict] | None = None) -> dict:
    """{(figure, series, output): (x, value)} of the stored runs."""
    out: dict = {}
    for r in stored() if rows is None else rows:
        if r["setting"] == setting and r["figure"] != "profile" and r["ok"]:
            for o in OUTPUTS:
                out.setdefault((r["figure"], r["series"], o), []).append((r["x"], r[o]))
    return {k: tuple(np.array(sorted(v)).T) for k, v in out.items()}


def errors(setting: str, rows: list[dict] | None = None) -> list[dict]:
    """Per figure and output: RMSE / mean of the paper (%), largest error (%), and the change over the curve in both."""
    paper, model = operation_points(), model_curves(setting, rows)
    out = []
    for fig in config()["figures"]:
        for o in OUTPUTS:
            d, v, change = [], [], []
            for (f, s, q), (x, val) in paper.items():
                if f != fig or q != o or (f, s, q) not in model:
                    continue
                mx, mv = model[f, s, q]
                inside = (x >= mx[0] - 1e-6) & (x <= mx[-1] + 1e-6)
                m = np.interp(x[inside], mx, mv)
                d.append(m - val[inside]), v.append(val[inside])
                change.append((s, 100 * (val[inside][-1] / val[inside][0] - 1), 100 * (m[-1] / m[0] - 1)))
            if d:
                d, v = np.concatenate(d), np.concatenate(v)
                out.append(dict(figure=fig, output=o, n=len(d), nrmse=100 * float(np.sqrt(np.mean(d ** 2)) / np.mean(v)),
                                rmse=float(np.sqrt(np.mean(d ** 2))), max_pct=100 * float(np.max(np.abs(d / v))), change=change))
    return out


def profile(case: str, setting: str, rows: list[dict] | None = None):
    """Profile along the furnace of one of config()["profiles"], at the stored ore and coke rates."""
    r = next(q for q in (stored() if rows is None else rows)
             if q["figure"] == "profile" and q["series"] == case and q["setting"] == setting)
    return run(condition("profile", case, 0.0), setting, r["k_ore"], r["k_coke"])["field"].mean_profile()
