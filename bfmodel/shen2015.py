"""Validation of the 2D model against Shen, Guo, Chew, Austin & Yu, Metall. Mater. Trans. B 46 (2015) 432-448.

The journal's model is three-dimensional (12 tuyeres, liquid phase, burden flow); its results are printed as colour maps on
the vertical plane through a tuyere. Here the same furnace, charge and gas are given to the 2D model of the simulator.
All inputs come from data/shen2015.yaml, the values read from the maps from validation/shen2015_fields.csv.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np

from . import gasflow
from .config import DATA_DIR, deep_merge, load_case, load_yaml
from .model2d import Field2D, Furnace2D

ROOT = Path(__file__).resolve().parent.parent
M_FE2O3, M_FEO, M_CO, M_CO2, M_N2 = 159.69, 71.85, 28.0, 44.0, 28.0


def config(overrides: dict | None = None) -> dict:
    return deep_merge(load_yaml(DATA_DIR / "shen2015.yaml"), overrides)


def _line(ends, q):
    return ends[0] + (ends[1] - ends[0]) * np.asarray(q)


def _area_mean(ends) -> float:
    """Mean over a circle of a value that goes straight from the centre to the wall."""
    return ends[0] + 2.0 / 3.0 * (ends[1] - ends[0])


def balance(cfg: dict) -> dict:
    """Flows that follow from Table VI, per hour; oxygen and carbon per tonne of hot metal."""
    f, op = cfg["furnace"], cfg["operation"]
    solids = op["solid_rate"] * math.pi * f["D0"] ** 2 / 4 * 3.6             # t/h
    hm = solids / (op["ore"] + op["coke"])
    fe2o3, feo = 1000 * op["ore"] * op["Fe2O3"] / M_FE2O3, 1000 * op["ore"] * op["FeO"] / M_FEO     # kmol/t
    fe = 2 * fe2o3 + feo
    return dict(solids=solids, hot_metal=hm, gas=op["gas_volume"] * hm, hematite=fe / 2 * hm, fs0=1 - (3 * fe2o3 + feo) / (1.5 * fe),
                O_ore=3 * fe2o3 + feo, gas_kmol=op["gas_volume"] / 22.4, C_coke=1000 * op["coke"] / 12.0)


def build(cfg: dict | None = None) -> tuple[dict, dict, dict]:
    """(case, kinetics, 2D settings) for Furnace2D."""
    cfg = cfg or config()
    f, op, bu, b = cfg["furnace"], cfg["operation"], cfg["burden"], balance(cfg)
    grid = cfg["grid"]
    q = (np.arange(grid["nr"]) + 0.5) / grid["nr"]
    vo, dc = _line(bu["ore_volume_ratio"], q), _line(bu["d_coke"], q)
    e_ore, e_coke = layer_voids(bu["d_ore"], dc)
    phi, dcm = _area_mean(bu["ore_volume_ratio"]), _area_mean(bu["d_coke"])
    void = float(phi * e_ore + (1 - phi) * layer_voids(bu["d_ore"], dcm)[1])
    rho_b = bu["rho_coke"] * (1 - void) * (1 - phi) * (op["ore"] + op["coke"]) / op["coke"]
    Fs = 1000 * b["solids"] / rho_b
    dp = 1.0 / (phi / bu["d_ore"] + (1 - phi) / dcm)
    case, kin = load_case("A", {
        "name": "Shen et al. (2015)", "display_name": "Shen et al. (2015)",
        "geometry": dict(D0=f["D0"], Db=f["Db"], D1=f["D1"], Lt=f["z_shaft"], Ls=f["z_belly"] - f["z_shaft"],
                         Lb=f["z_bosh"] - f["z_belly"],
                         profile=dict(z=[0.0, f["z_shaft"], f["z_belly"], f["z_bosh"], f["z_hearth"], f["z_tuyere"]],
                                      D=[f["D0"], f["D0"], f["Db"], f["Db"], f["D1"], f["D1"]])),
        "top": dict(T0=500.0, t0=op["T_solid_in"], x0=0.2, y0=0.2, w0=0.0, v0=0.0, fs0=b["fs0"],
                    p0_gauge=(op["p_top"] - 1.0) * 1.0332),
        "operation": dict(Fs=Fs, rho_b0=rho_b, cH0=b["hematite"] / Fs, cL0=1e-9, FmH=b["hematite"], Ws=1000 * op["slag"] * b["hot_metal"],
                          T_tuyere_gas=op["T_gas_in"], sum_latent=1000 * op["heat_of_fusion"] * b["hot_metal"]),
        "burden": dict(dp=dp, d_ore=bu["d_ore"], dc=dcm, N_ore=6 * (1 - void) * phi / (math.pi * bu["d_ore"] ** 3),
                       vol_frac_coke=1 - phi, vol_frac_limestone=0.0, coke_bulk=bu["rho_coke"] * (1 - void)),
        "mass_balance": dict(compositions=dict(coke=dict(C=1.0))),            # coke is pure carbon in Table VI; used by heat_data = "corrected"
        "assumed": dict(void=void, rho_coke=bu["rho_coke"]),
        "options": dict(pressure_in_concentration=True, pressure_in_diffusivity=True, wall_loss_factor=cfg["wall_loss_factor"])})
    case = deep_merge(case, cfg.get("case"))
    kin = deep_merge(kin, cfg.get("kinetics"))
    settings = dict(
        nr=grid["nr"], dz=grid["dz"], init="linear", raceway_depth=cfg["raceway_depth"], heat_exchange=cfg["heat_exchange"],
        bosh_gas=dict(F=b["gas"], x=op["CO_in"], y=0.0, w=0.0, v=0.0),
        ore_profile=dict(r=q.tolist(), rel=(vo / phi).tolist()), coke_size_profile=dict(r=q.tolist(), rel=(dc / dcm).tolist()),
        gas_flow="layers", layer_angles=None,
        layers=dict(void_ore=e_ore, void_coke=e_coke.tolist(), phi_ore=1.0, phi_coke=1.0,
                    void_cohesive=bu["void_cohesive_factor"] * e_ore, size_cohesive=bu["size_cohesive_factor"]),
        layer_stack=cfg["layers"])
    return case, kin, {**settings, **cfg.get("model2d", {})}


def run(overrides: dict | None = None, init: Field2D | None = None, setting: str = "journal", **kw) -> Field2D:
    cfg = config(deep_merge(config()["settings"][setting], overrides))
    m = Furnace2D(*build(cfg))
    f = m.solve(init=init, **kw)
    op = cfg["operation"]
    b = balance(cfg)
    # mass flow through each column [kg/h]: iron oxides, the rest of the ore, coke; for the mass fractions of Fig. 14
    share = m.Fs_j * m.m_ore / np.sum(m.Fs_j * m.m_ore) * 1000 * b["hot_metal"]
    oxides = op["Fe2O3"] + op["FeO"]
    f.meta["shen"] = dict(ore_oxides=share * op["ore"] * oxides, rest=share * op["ore"] * (1 - oxides), fs0=b["fs0"],
                          O_share=16 * b["O_ore"] / (1000 * op["ore"] * oxides),
                          coke=m.Fs_j * m.phiC_j / np.sum(m.Fs_j * m.phiC_j) * 1000 * b["hot_metal"] * op["coke"])
    f.meta["coke_used"] = 12.0 * np.cumsum(f["V"] * (f["R2"] + f["R3"] + f["R6"]), axis=0)
    f.meta["balance"] = b
    f.meta["H0"] = m.Fs_j * m.cH0_j
    return f


def layer_voids(d_ore: float, d_coke) -> tuple:
    """Voids of the ore and coke layers, Table VI (after Dong et al. 2010, Table V), d in m. log10: ln would give 0.29 for coke."""
    return 0.403 * (100 * d_ore) ** 0.14, 0.153 * np.log10(d_coke) + 0.724


def simulator_options(case: dict) -> tuple[dict, dict, dict]:
    """(overrides, kinetics, 2D settings) that calculate any furnace file with the equations used for this journal."""
    cfg, bu = config(), case["burden"]
    eo, ec = layer_voids(bu.get("d_ore") or bu["dp"], bu["dc"])
    return (dict(options=dict(pressure_in_concentration=True, pressure_in_diffusivity=True)), cfg["kinetics"],
            dict(cfg["model2d"], raceway_depth=cfg["raceway_depth"], heat_exchange=cfg["heat_exchange"], gas_flow="layers",
                 layers=dict(void_ore=float(eo), void_coke=float(ec), phi_ore=1.0, phi_coke=1.0,
                             void_cohesive=float(cfg["burden"]["void_cohesive_factor"] * eo))))


def burden_flow_settings(settings: dict) -> dict:
    """2D settings of any furnace with burden flow and a separate liquid added: values of the setting "flow" of data/shen2015.yaml,
    but without its fitted factor for the heat exchange of the liquid: that belongs to the maps of that journal, and the furnaces of 1967 fit
    better without it. The separate specific heat of coke stays out too: the curves of 1967 were calculated with one specific heat, and the gas
    temperature fits them better that way (`coke_heat`).
    Raceway depth 1.35 m: Wei & Chen (2015), see model2d.py."""
    flow = config()["settings"]["flow"]
    out = {**settings, **flow["model2d"], "gas_flow": "layers", "raceway_depth": 1.35}
    out.pop("coke_heat"), out.pop("max_step_T")
    out["liquid"] = {**flow["model2d"]["liquid"], "heat": 1.0}
    if "heat_exchange" in settings:                                      # with the equations of 2015 (Muchi 1967 has no factor for hot burden)
        out["heat_exchange"] = {**settings["heat_exchange"], **flow["heat_exchange"]}
    return out


# ------------------------------------------------------------------ comparison with the figures
def field_points() -> dict:
    """{variable: (n, 3) array of r/R, depth [m], value} read from Figs. 13-17."""
    out: dict = {}
    with open(ROOT / "validation" / "shen2015_fields.csv", encoding="utf-8") as fh:
        for r in csv.DictReader(q for q in fh if not q.startswith("#")):
            out.setdefault(r["variable"], []).append((float(r["r_over_R"]), float(r["z"]), float(r["value"])))
    return {k: np.array(v) for k, v in out.items()}


def eta_mass_to_volume(e):
    """CO2 / (CO + CO2) by volume from the same ratio by mass."""
    e = np.asarray(e, float)
    return (e / M_CO2) / (e / M_CO2 + (1 - e) / M_CO)


def quantities(f: Field2D) -> dict:
    """The variables of Figs. 13-17 from a 2D result, on its grid. eta: by mass, as the journal's map turns out to be."""
    x, y = f["x"], f["y"]
    n2 = 1.0 - x - y - f["w"] - f["v"]
    m = M_CO * x + M_CO2 * y + M_N2 * n2
    s = f.meta["shen"]
    ore = s["ore_oxides"][None, :] * (1.0 - s["O_share"] * (f["fs"] - s["fs0"]) / (1.0 - s["fs0"])) * (1.0 - f["melted"])
    rest = s["rest"][None, :] * (1.0 - f["melted"])
    coke = s["coke"][None, :] - f.meta["coke_used"]
    if "coke_flow" in f.data:                                            # solids that flow to the raceway, liquid apart
        per_H = s["ore_oxides"] / f.meta["H0"]
        ore = f["ore_H"] * per_H * (1.0 - s["O_share"] * (f["fs_solid"] - s["fs0"]) / (1.0 - s["fs0"]))
        rest, coke = f["ore_H"] * s["rest"] / f.meta["H0"], f["coke_flow"]
    total = ore + rest + coke
    return dict(Ts=f["t"], Tg=f["T"], wCO=M_CO * x / m, eta=M_CO2 * y / np.maximum(M_CO * x + M_CO2 * y, 1e-12),
                eta_vol=y / np.maximum(x + y, 1e-12), fs=f["fs"], MFcoke=coke / total, MFore=ore / total)


def at(f: Field2D, values: np.ndarray, q, z) -> np.ndarray:
    """Values at r/R = q and depth z, straight-line interpolation (cell centres; the edge cells reach to the wall)."""
    from scipy.interpolate import RegularGridInterpolator
    g = RegularGridInterpolator((f.z, f.xi), values)
    return g(np.c_[np.clip(z, f.z[0], f.z[-1]), np.clip(q, f.xi[0], f.xi[-1])])


def errors(f: Field2D) -> list[dict]:
    """One row per variable: RMSE, mean difference, error in % of the journal's mean and of its range."""
    qs, rows = quantities(f), []
    for k, p in field_points().items():
        p = p[p[:, 1] <= f.z[-1]]
        d = at(f, qs[k], p[:, 0], p[:, 1]) - p[:, 2]
        rm = float(np.sqrt(np.mean(d ** 2)))
        rows.append(dict(variable=k, n=len(p), rmse=rm, bias=float(d.mean()), nrmse=100 * rm / float(p[:, 2].mean()),
                         pct_range=100 * rm / float(np.ptp(p[:, 2]))))
    return rows


def gas_speed_points() -> np.ndarray:
    """(n, 3) array of r/R, depth [m], gas velocity [m/s] read from Fig. 9(b)."""
    with open(ROOT / "validation" / "shen2015_gas_speed.csv", encoding="utf-8") as fh:
        return np.array([(float(r["r_over_R"]), float(r["z"]), float(r["value"])) for r in csv.DictReader(q for q in fh if not q.startswith("#"))])


def gas_speed_error(f: Field2D) -> dict:
    """Gas speed between the particles against Fig. 9(b), all in m/s but pct_range [% of the journal's range].

    void: void at which the journal's colours carry its own gas volume, mean of the slices above the cohesive zone (model's temperature and pressure).
    Near the bed voids of 0.4 to 0.5, so the figure shows the velocity between the particles, not over the empty section."""
    p = gas_speed_points()
    d = at(f, gasflow.speed(f), p[:, 0], p[:, 1]) - p[:, 2]
    shaft, voids = p[:, 1] <= 15.0, []
    empty = at(f, gasflow.speed(f, between_particles=False), p[:, 0], p[:, 1])
    for z in np.unique(p[shaft, 1]):
        k = p[:, 1] == z
        voids.append(np.sum(p[k, 0] * empty[k]) / np.sum(p[k, 0] * p[k, 2]))
    rm = lambda a: float(np.sqrt(np.mean(a ** 2)))                                  # noqa: E731
    return dict(n=len(p), rmse=rm(d), bias=float(d.mean()), pct_range=100 * rm(d) / float(np.ptp(p[:, 2])), rmse_shaft=rm(d[shaft]), void=float(np.mean(voids)))


def journal_checks() -> dict:
    """What Figs. 15 and 16 say together about the gas (per kmol of gas at the tuyeres).

    N2 passes through unchanged, so CO mass fraction and gas utilisation give the carbon and oxygen of the gas at every point.
    Above 8 m no coke is gasified (burden below about 1300 K), so the carbon should not change from there to the top. That holds
    if the utilisation of Fig. 16 is a ratio of masses, not if it is a ratio of volumes as the text says."""
    p = field_points()
    key = lambda a: {(round(q, 2), round(z, 2)): v for q, z, v in a}             # noqa: E731
    w, e = key(p["wCO"]), key(p["eta"])
    pts = np.array([(q, z, w[q, z], e[q, z]) for q, z in w if (q, z) in e])
    n2 = 1.0 - config()["operation"]["CO_in"]

    def carbon(eta):
        wc = pts[:, 2]
        return wc * M_N2 * n2 / (M_CO * (1 - eta) - wc * (M_CO * (1 - eta) + M_CO2 * eta))
    out = {}
    for name, eta in (("volume", pts[:, 3]), ("mass", eta_mass_to_volume(pts[:, 3]))):
        c = carbon(eta)
        top, low = pts[:, 1] == 1.0, pts[:, 1] == 8.0
        out[name] = dict(carbon_top=float(np.average(c[top], weights=pts[top, 0])), carbon_8m=float(np.average(c[low], weights=pts[low, 0])),
                         oxygen_top=float(np.average((c * (1 + eta))[top], weights=pts[top, 0])),
                         eta_top=float(np.average(pts[top, 3], weights=pts[top, 0])), eta_volume_top=float(np.average(eta[top], weights=pts[top, 0])))
    b = balance(config())
    out["oxygen_expected"] = config()["operation"]["CO_in"] + b["O_ore"] / b["gas_kmol"]
    return out
