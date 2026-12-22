"""Stage-by-stage validation against Yagi & Muchi, Trans. ISIJ 10 (1970) 181-187.

The stages follow the sections of the paper:
  1  Sec. II   silica reduction in slag            Eqs. (1)-(4), Fig. 1
  2  Sec. III  water-gas shift kinetics            Eqs. (5)-(8)
  3  Sec. IV   utilisation of hydrogen             Eqs. (9)-(11), Figs. 2-3
  4  Sec. V    gas-solid heat transfer coefficient Eqs. (12)-(17), Table 1, Fig. 4, Table 2
  5  Sec. VI   specific heat of each component     Eqs. (18)-(38)
  6  Sec. VII  reaction-rate distributions         Figs. 5 (A) and 6 (D)
"""
from __future__ import annotations

import copy
import csv
from pathlib import Path

import numpy as np

from . import kinetics as kn
from . import properties as pr
from .config import DATA_DIR, deep_merge, load_case, load_yaml
from .geometry import ShaftGeometry
from .model1d import Furnace1D, Profile, simulate

POINTS = Path(__file__).resolve().parent.parent / "validation" / "yagi1970_points.csv"
TABLE1 = {12: 41, 13: 116, 14: 166, 15: 221, 16: 148, 17: 134}          # h_p [kcal/m2 hr C]
TABLE1_COND = dict(Re=2210.0, Pr=0.770, kf=0.0438, dp=0.03, void=0.3)
A_CASES = ("eta42_eq12", "eta42_eq13", "eta30_eq12", "eta20_eq12")


def cases() -> dict:
    return load_yaml(DATA_DIR / "yagi1970.yaml")


def points() -> dict:
    """{(figure, case, variable): (z, value)} read from the paper's figures."""
    out: dict = {}
    with open(POINTS, encoding="utf-8") as fh:
        for r in csv.DictReader(x for x in fh if not x.startswith("#")):
            out.setdefault((r["figure"], r["case"], r["variable"]), []).append((float(r["z"]), float(r["value"])))
    return {k: (np.array([a for a, _ in v]), np.array([b for _, b in v])) for k, v in out.items()}


# --------------------------------------------------------------------- case set-up
def initial_reduction(case: dict) -> float:
    """Degree of reduction of the charged ore from its FeO (Table 5 of Muchi 1967)."""
    o = case["mass_balance"]["compositions"]["ore"]
    return (o["FeO"] / 71.85) / (3.0 * o["TFe"] / 55.85)


def shorten_shaft(geo: dict, H: float) -> dict:
    """Lower the stock line so that it lies H above the tuyeres, with the same shaft angle."""
    cut = geo["Ls"] + geo["Lb"] + geo["Lbosh"] - H
    return {"D0": geo["D0"] + (geo["Db"] - geo["D0"]) * cut / geo["Ls"], "Ls": geo["Ls"] - cut}


def _charge(case: dict, kO: float, coke: float) -> dict:
    """Component flows [kg/hr]: ore-side streams scaled by kO, coke as given."""
    mb = case["mass_balance"]
    i, c = mb["inputs"], mb["compositions"]
    stream = {"ore": i["ore"] * kO, "coke": coke, "mn_ore": i["mn_ore"] * kO, "limestone": i["limestone"] * kO}
    ox = {k: sum(m * c[s].get(k, 0.0) for s, m in stream.items() if not (s == "limestone" and k == "CaO"))
          for k in ("SiO2", "CaO", "Al2O3", "MgO", "MnO")}
    carbon = coke * c["coke"]["C"]
    op = case["operation"]
    total = op["rho_b0"] * op["Fs"] + (kO - 1) * (sum(i[k] for k in ("ore", "mn_ore", "limestone"))) + coke - i["coke"]
    FmH, FmL = op["FmH"] * kO, op["Fs"] * op["cL0"] * kO
    return dict(ox, FmH=FmH, FmL=FmL, carbon=carbon, total=total)


def overrides_A(name: str) -> dict:
    """Overrides on furnace A for one of A_CASES."""
    cfg = cases()
    c, com = cfg["A_cases"][name], cfg["common"]
    ref = cfg["A_cases"]["eta42_eq12"]
    case, _ = load_case("A")
    mb, op, bu = case["mass_balance"], case["operation"], case["burden"]
    Wo = c.get("Wo") or c["Wp"] * ref["Wo"] / ref["Wp"]
    cC, oilC = mb["compositions"]["coke"]["C"], mb["inputs"]["oil"] * mb["compositions"]["oil"]["C"]
    Wc = c.get("Wc") or (c["Cr"] * c["Wp"] / 1000 - oilC) / cC
    hyd = ref["w0"] + ref["v0"]
    w0, v0 = c.get("w0", hyd * (1 - c["eta_H2"])), c.get("v0", hyd * c["eta_H2"])
    kO, kC = Wo / mb["inputs"]["ore"], Wc / mb["inputs"]["coke"]
    ch = _charge(case, kO, Wc)
    # bed volume flow: coke and ore + flux volumes scale with their own mass flow
    vc = bu["vol_frac_coke"]
    fv = vc * kC + (1 - vc) * kO
    Fs = op["Fs"] * fv
    fs0 = initial_reduction(case)
    burden = {"N_ore": bu["N_ore"] * kO / fv, "vol_frac_coke": vc * kC / fv,
              "vol_frac_limestone": bu["vol_frac_limestone"] * kO / fv}
    # FmH and cH0 count all iron as Fe2O3 (as Table 2 of 1967); fs0 is the part already reduced
    burden["charge"] = ch
    burden["d_ore"] = cfg["reduction_settings"]["d_ore"]
    return {
        "geometry": shorten_shaft(case["geometry"], cfg["geometry_A"]["H_tuyere"]),
        "top": dict(T0=c.get("T0", 575.0), t0=c["t0"], x0=c["x0"], y0=c["y0"], w0=w0, v0=v0, p0_gauge=2.033 - 1.0332,
                    fs0=fs0),
        "operation": dict(Fb=2942.2, Fs=Fs, rho_b0=ch["total"] / Fs, FmH=ch["FmH"], cH0=ch["FmH"] / Fs,
                          cL0=ch["FmL"] / Fs, Ws=op["Ws"] * kO, sum_latent=op["sum_latent"] * kO,
                          T_tuyere_gas=com["T_tuyere_gas"]),
        "burden": burden,
        "assumed": dict(Pr=com["Pr"], void=com["void"]),
        "options": dict(shift_mode="kinetic", hp_eq=c["hp_eq"], latent_heat_plateau=True,
                        pressure_in_concentration=True, melt_heat_area=cases()["common"]["melt_heat_area"]),
    }


def overrides_D() -> dict:
    d = cases()["D_case"]
    case, _ = load_case("D")
    e, w0 = d["eta_H2"], case["top"]["w0"]
    return {
        "geometry": shorten_shaft(case["geometry"], d["H_tuyere"]),
        "top": dict(v0=w0 * e / (1 - e), fs0=initial_reduction(case)),
        "operation": dict(T_tuyere_gas=d["T_tuyere_gas"]),
        "burden": {"charge": _charge(case, 1.0, case["mass_balance"]["inputs"]["coke"]),
                   "d_ore": cases()["reduction_settings"]["d_ore"], "N_ore": cases()["reduction_settings"]["N_ore_D"]},
        "assumed": dict(Pr=cases()["common"]["Pr"]),
        "options": dict(shift_mode=d["shift_mode"], hp_eq=12, latent_heat_plateau=True,
                        pressure_in_concentration=True, melt_heat_area=cases()["common"]["melt_heat_area"]),
    }


def shoot_melt_level(case: dict, kin: dict, z_target: float, dz: float = 0.02,
                     lo: float = 480.0, hi: float = 700.0, tol: float = 1e-6):
    """Top gas temperature T0 for which the burden starts to melt at depth z_target (higher T0 -> higher level)."""
    best = None
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        c = copy.deepcopy(case)
        c["top"]["T0"] = mid
        try:
            p = Furnace1D(c, kin).solve(dz=dz)
            zm = p.meta["z_melt"]
        except (ZeroDivisionError, OverflowError, ValueError):      # runaway above the target
            p, zm = None, 0.0
        zm = 99.0 if zm is None else zm
        if p is not None and (best is None or abs(zm - z_target) < abs(best[1] - z_target)):
            best = (p, zm)
        if best and abs(best[1] - z_target) < 0.6 * dz:
            break
        lo, hi = (lo, mid) if zm < z_target else (mid, hi)
    best[0].meta.update(T0_used=float(best[0]["T"][0]), closure="melt level")
    return best[0]


def r1_settings(n_high: float | None = None) -> dict:
    """Kinetics overrides of the 1970 cases (data/yagi1970.yaml, reduction_settings)."""
    return {"R1": {"D_CO": {"n_high": n_high or cases()["reduction_settings"]["D_CO_n_high"]}}}


def run_case(name: str, dz: float = 0.02, extra: dict | None = None, closure: str = "melt"):
    """Run one case (one of A_CASES, or "D"); `extra` = further overrides.

    closure "melt": T0 adjusted so that melting starts at the level shown in the paper's figure.
    closure "tuyere": T0 adjusted to the gas temperature at the tuyeres (as for the 1967 paper).
    """
    f = "D" if name == "D" else "A"
    ov = deep_merge(overrides_D() if f == "D" else overrides_A(name), extra)
    if closure == "tuyere":
        return simulate(f, ov, r1_settings(), dz=dz)
    cfg = cases()
    return shoot_melt_level(*load_case(f, ov, r1_settings()), (cfg["D_case"] if f == "D" else cfg["A_cases"][name])["z_melt"], dz)


# --------------------------------------------------------------------- stage 1
def silica(t1: float, n: int = 200) -> dict:
    """Fractional reduction of silica and Si in pig iron, Eqs. (3)-(4), B.F.(A) of 1967, no fitting.

    d f_Si / dz = A_s k8 (A/V_B) (1 - f_Si) / Q_slag,  Q_slag = W_s / rho_slag.
    A/V_B is the coke area in contact with the melt, taken as for R3 (Muchi 1967 Eq. 35).
    """
    s = cases()["silica"]
    case, kin = load_case("A")
    geo = ShaftGeometry.from_dict({**case["geometry"], **shorten_shaft(case["geometry"], s["z_tuyere"])})
    op, asu, bu, mb = case["operation"], case["assumed"], case["burden"], case["mass_balance"]
    AV = kin["R3"]["beta_area"] * 6 * (1 - asu["void"]) / (asu["phi_coke"] * bu["dc"])
    Q = op["Ws"] / asu["rho_slag"]
    z = np.linspace(s["z_melt"], s["z_tuyere"], n + 1)
    t = s["t_melt"] + (t1 - s["t_melt"]) * (z - z[0]) / (z[-1] - z[0])
    g = np.array([geo.area(a) * kn.k8_silica(b, kin) * AV / Q for a, b in zip(z, t)])
    integ = np.r_[0.0, np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(z))]
    f = 1 - np.exp(-integ)
    # silica reaching the melt taken as the slag silica of Table 1/4 (1967)
    hm = mb["outputs"]["hot_metal"]
    sio2 = op["Ws"] * mb["compositions"]["slag"]["SiO2"]
    return dict(z=z, t=t, fSi=f, Si=100 * f * sio2 * 28.09 / 60.09 / hm)


# --------------------------------------------------------------------- stage 3: Fig. 3
def overall_balance(name: str) -> dict:
    """Pig iron rate and carbon ratio from the top gas alone (N2, O and C balances)."""
    c = cases()["A_cases"][name]
    ref = cases()["A_cases"]["eta42_eq12"]
    case, _ = load_case("A")
    mb = case["mass_balance"]
    i, comp = mb["inputs"], mb["compositions"]
    hyd = ref["w0"] + ref["v0"]
    v0, w0 = c.get("v0", hyd * c["eta_H2"]), c.get("w0", hyd * (1 - c["eta_H2"]))
    F0 = pr.gas_flow(2942.2, c["x0"], c["y0"], w0, v0)
    dry = 2942.2 * 60
    O_blast = dry * 0.21 * 2 / 22.4 + dry * i["Vb"] / 1000 / 18.016
    O_top = F0 * (c["x0"] + 2 * c["y0"] + v0) / 22.4
    hm = comp["hot_metal"]
    kO = (c.get("Wo") or c["Wp"] * ref["Wo"] / ref["Wp"]) / i["ore"]
    lime = i["limestone"] * kO * comp["limestone"]["CaO"] / 56.08
    O_ore = O_top - O_blast - 2 * lime
    # per kg pig iron: O from the iron oxides (less fs0) + O from SiO2 and MnO reduced into the metal
    o_per_kg = (hm["Fe"] / 55.85 * 1.5 * (1 - initial_reduction(case)) + 2 * hm["Si"] / 28.09 + hm["Mn"] / 54.94)
    Wp = O_ore / o_per_kg
    C = ((F0 * (c["x0"] + c["y0"]) / 22.4 - lime) * 12.011 + Wp * hm["C"]
         + mb["outputs"]["dust"] * comp["dust"]["C"])
    return dict(F0=F0, Wp=Wp, Cr=1000 * C / Wp, Wp_paper=c["Wp"], Cr_paper=c["Cr"])


# --------------------------------------------------------------------- stage 4: Table 1
def table1() -> list[dict]:
    c = TABLE1_COND
    return [dict(eq=e, hp=pr.nusselt_eq(e, c["Re"], c["Pr"], c["void"]) * c["kf"] / c["dp"], paper=v)
            for e, v in TABLE1.items()]


# --------------------------------------------------------------------- stage 6: R1 on the paper's own profiles
def r1_on_paper_profiles(pressure: bool, n_high: float = 1.78, z=np.arange(5.0, 18.0),
                         d_ore: float | None = None) -> dict:
    """R1 evaluated with T, t, x, y, f_s, p read from Fig. 4 (Eq. 12), next to R1 of Fig. 5.

    Independent of the integration and of the top-gas closure, so it tests the rate equation alone.
    d_ore: ore diameter [m]; None = the mean burden diameter, as in the other 1970 cases.
    """
    e = "eta42_eq12"
    case, kin = load_case("A", deep_merge(overrides_A(e), {"options": {"pressure_in_concentration": pressure},
                                                       "burden": {"d_ore": d_ore}}),
                          r1_settings(n_high))
    m, P, top = Furnace1D(case, kin), points(), case["top"]
    out = []
    for a in z:
        T, t, x, y, fs, p = (float(np.interp(a, *P[("4", e, v)])) for v in ("T", "t", "x", "y", "fs", "p"))
        F, v, rho = m.gas(x, y, top["w0"])
        s = kn.LocalState(T=T, t=t, fs=fs, fl=0.0, x=x, y=y, w=top["w0"], v=v, p=p, rho=rho,
                          G=rho * F / m.geo.area(a))
        out.append(kn.rate_R1(s, m.env, kin, m.opts))
    paper = np.interp(z, *P[("5", "eta30_eq12", "R1")])
    return dict(z=np.asarray(z), model=np.array(out), paper=paper, mae=float(np.mean(np.abs(np.array(out) - paper))))


# --------------------------------------------------------------------- comparison
UNITS = {"R2": 2.0}      # figures give R2 in kgmol CO: C + CO2 = 2CO makes 2 CO per CO2 (see README)


def series(prof, var: str) -> np.ndarray:
    return prof[var] * UNITS.get(var, 1.0)


PAGE_CASES = {"eta30_eq12": ("2", "5"), "eta42_eq12": ("4",), "D": ("6",)}      # figures shown on the page Validation


def page_points(case: str) -> dict:
    """{variable: (z, value)} of one of PAGE_CASES, all its figures together."""
    return {v: q for (f, c, v), q in points().items() if c == case and f in PAGE_CASES[case] and v != "hp"}


def in_figure_units(prof) -> Profile:
    """The profile with every rate in the unit of the paper's figures (R2 in kgmol CO)."""
    return Profile({k: series(prof, k) for k in prof.data}, prof.meta)


def compare(prof, figure: str, case: str) -> list[dict]:
    out = []
    for (f, c, v), (z, val) in points().items():
        if f != figure or c != case or v not in prof.data:
            continue
        d = np.interp(z, prof.z, series(prof, v)) - val
        out.append(dict(figure=figure, case=case, variable=v, n=len(z), mae=float(np.mean(np.abs(d))),
                        max_abs=float(np.max(np.abs(d))), range=float(val.max() - val.min())))
    return out


def summary(runs: dict, z_shaft: float = 18.0) -> list[dict]:
    """Errors of the furnace runs {(case, closure): Profile}, whole height and shaft (z <= z_shaft)."""
    figs = {"eta42_eq12": "4", "eta42_eq13": "4", "eta30_eq12": "5", "eta20_eq12": "2", "D": "6"}
    rows = []
    for (case, closure), p in runs.items():
        for (f, c, v), (z, val) in points().items():
            if c != case or f not in ("2", figs[case]) or v not in p.data:
                continue
            d = np.abs(np.interp(z, p.z, series(p, v)) - val)
            s = z <= z_shaft
            rows.append(dict(case=case, closure=closure, figure=f"Fig. {f}", variable=v, n=len(z),
                             mae=float(d.mean()), mae_shaft=float(d[s].mean()) if s.any() else float("nan"),
                             range=float(np.ptp(val))))
    return rows
