"""Heat balance of a 2D result, stock line to tuyere level (the model domain).

Uses the model's own heat capacities (Eqs. 78-80), heats of reaction and wall loss (Eq. 83); nothing is
added or fitted. Sensible heats are above 298 K. The hearth and the combustion in the raceway are outside this balance,
because they are outside the model; so is the heat of fusion, unless the run had ``latent_heat`` on.
"""
from __future__ import annotations

import numpy as np

from . import enthalpy as en
from . import properties as pr
from .moisture import LATENT
from .model2d import Furnace2D, Field2D

T_REF = 298.0
KCAL_TO_GJ = 4.1868e-6
REACTIONS = {"R1": "R1 ore + CO", "R2": "R2 coke + CO2", "R3": "R3 molten FeO + coke", "R4": "R4 limestone",
             "R5": "R5 ore + H2", "R6": "R6 coke + steam", "R7": "R7 water-gas shift"}


def _gas_heat(F, T, x, y, w, v) -> float:
    h = lambda a: pr.gas_cp(a, x, y, w, v)[0] * a      # noqa: E731
    return F * pr.gas_density_std(y, w, v) * (h(T) - h(T_REF))


def heat_balance(case: dict, kin: dict, field: Field2D) -> dict:
    """Heat streams in GJ/h: ``inputs`` and ``outputs`` (name -> value), ``reactions`` (positive = absorbed),
    ``wall`` and ``closure`` (outputs / inputs)."""
    m = Furnace2D(case, kin, field.meta["settings"])
    if m.true_heat:
        return _corrected(m, field)
    tg, gi = field.meta["top_gas"], field.meta["gas_in"]
    a, b = m.Cs_ab
    solid = lambda flow, t: float(np.sum(flow * ((a + b * t) * t - (a + b * T_REF) * T_REF)))     # noqa: E731
    zero = {k: np.zeros_like(field["R1"]) for k in REACTIONS}
    st = {"fs": field["fs"], "t": field["t"]}
    if "fs_solid" in field.data:
        st.update(fs=field["fs_solid"], fs_in=field["fs_in"])
    ores = field.meta.get("ores") or {}
    if ores:
        st["fs_o"] = np.stack([field[f"fs_{k}"] for k in ores])
    absorbed = {}
    for k in REACTIONS:
        part = {q + "o": np.stack([field[f"{q}_{n}"] * (q == k) for n in ores]) for q in ("R1", "R5")} if ores else {}
        q1, q4, _ = m._heat_sources({**zero, k: field[k], **part}, st)
        absorbed[k] = -float(np.sum(m.V * (q1 + q4))) * KCAL_TO_GJ
    g = lambda d: _gas_heat(d["F"], d["T"], d["x"], d["y"], d["w"], d["v"] + d.get("s", 0.0)) * KCAL_TO_GJ     # noqa: E731
    wall = float(np.sum(m.U * m.Awall * (field["T"][:, -1] - m.Twe))) * KCAL_TO_GJ
    inputs = {"Hot gas at tuyeres": g(gi),
              "Charge": solid(m.rho_b0_j * m.Fs_j, m.t0) * KCAL_TO_GJ,
              "Released by reactions": -sum(v for v in absorbed.values() if v < 0)}
    outputs = {"Absorbed by reactions": sum(v for v in absorbed.values() if v > 0),
               "Burden at tuyeres": solid(field["rho_b"][-1] * m.Fs_j, field["t"][-1]) * KCAL_TO_GJ,
               "Top gas": g(tg), "Wall loss": wall}
    if m.W_j is not None:                       # water enters as liquid of 25 C, so its only cost above that is the evaporation
        outputs["Drying of the charge"] = field.meta["water"]["evaporated"] * LATENT * KCAL_TO_GJ
    s = field.meta["settings"]
    bd = field.meta.get("burden")
    if bd:                                      # solids and liquid leave apart from each other
        def part_heat(flow, t, k):              # k: 0 ore and liquid, 1 coke
            return float(np.sum(np.array(flow) * (m.burden_cp(t)[k] * np.array(t) - m.burden_cp(T_REF)[k] * T_REF))) * KCAL_TO_GJ
        ore_out = np.array(bd["solid"]) - np.array(bd["coke_out"])
        outputs["Burden at tuyeres"] = part_heat(ore_out, bd["t_solid"], 0) + part_heat(bd["coke_out"], bd["t_solid"], 1)
        outputs["Liquid at tuyeres"] = part_heat(bd["liquid"], bd["t_liquid"], 0)
        if s.get("latent_heat"):
            lo, hi = s["latent_range"]
            part = np.clip((np.array(bd["t_solid"]) - lo) / (hi - lo), 0, 1) * (bd["melting"] != "linear")
            outputs["Melting of the ore"] = float(case["operation"]["sum_latent"] * (np.sum(bd["H_liquid"]) + np.sum(part * bd["H_solid"]))
                                                  / bd["H"]) * KCAL_TO_GJ
    elif s.get("latent_heat"):
        lo, hi = s["latent_range"]
        ore = m.Fs_j * m.cH0_j
        outputs["Melting of the ore"] = float(case["operation"]["sum_latent"] * np.sum(ore * np.clip((field["t"][-1] - lo) / (hi - lo), 0, 1))
                                              / np.sum(ore)) * KCAL_TO_GJ
    tin, tout = sum(inputs.values()), sum(outputs.values())
    return dict(inputs=inputs, outputs=outputs, reactions={REACTIONS[k]: v for k, v in absorbed.items()},
                total_in=tin, total_out=tout, closure=tout / tin, wall_share=wall / tin)


def _corrected(m: Furnace2D, field: Field2D) -> dict:
    """The same balance with the heat contents of enthalpy.py (heat_data = "corrected"). The burden carries its heat of fusion."""
    tg, gi, h = field.meta["top_gas"], field.meta["gas_in"], m.kin["heats"]
    ores = field.meta.get("ores") or {}
    st = {"fs": field["fs"], "t": field["t"]}
    if "fs_solid" in field.data:
        st.update(fs=field["fs_solid"], fs_in=field["fs_in"])
    zero = {k: np.zeros_like(field["R1"]) for k in REACTIONS}
    if ores:
        st["fs_o"] = np.stack([field[f"fs_{k}"] for k in ores])
        if "fs_solid" in field.data:
            st["fs_in_o"] = np.stack([field[f"fs_in_{k}"] for k in ores])
    absorbed = {}
    for k in REACTIONS:
        part = {q + "o": np.stack([field[f"{q}_{n}"] * (q == k) for n in ores]) for q in ("R1", "R5")} if ores else {}
        q1, q4, _ = m._heat_sources({**zero, k: field[k], **part}, st)
        absorbed[k] = -float(np.sum(m.V * (q1 + q4))) * KCAL_TO_GJ
    g = lambda d: d["F"] * float(en.gas_mix(d["T"], d["x"], d["y"], d["w"], d["v"] + d.get("s", 0.0))[0]) * KCAL_TO_GJ     # noqa: E731
    out = burden_at_tuyeres(m, field)
    one = np.ones(m.nr)
    charge = float(np.sum(m.stock.heat(one * m.t0, one * m.fs0, 0 * one, m.stock.carbon)[0])) * KCAL_TO_GJ
    wall = float(np.sum(m.U * m.Awall * (field["T"][:, -1] - m.Twe))) * KCAL_TO_GJ
    inputs = {"Hot gas at tuyeres": g(gi), "Charge": charge, "Released by reactions": -sum(v for v in absorbed.values() if v < 0)}
    outputs = {"Absorbed by reactions": sum(v for v in absorbed.values() if v > 0), "Burden at tuyeres": out["heat"] - out["fusion"],
               "Melting of the ore": out["fusion"], "Top gas": g(tg), "Wall loss": wall}
    if "liquid" in out:                         # solids and liquid leave apart from each other
        outputs.update({"Burden at tuyeres": out["heat"] - out["liquid"], "Liquid at tuyeres": out["liquid"] - out["fusion"]})
    if m.W_j is not None:
        outputs["Drying of the charge"] = field.meta["water"]["evaporated"] * LATENT * KCAL_TO_GJ
    tin, tout = sum(inputs.values()), sum(outputs.values())
    return dict(inputs=inputs, outputs=outputs, reactions={REACTIONS[k]: v for k, v in absorbed.items()},
                total_in=tin, total_out=tout, closure=tout / tin, wall_share=wall / tin)


def burden_at_tuyeres(m: Furnace2D, field: Field2D) -> dict:
    """Heat [GJ/h] and carbon [kg/h] of the burden that leaves the model at tuyere level."""
    bd = field.meta.get("burden")
    if bd:
        return dict(heat=(bd["heat_solid"] + bd["heat_liquid"]) * KCAL_TO_GJ, liquid=bd["heat_liquid"] * KCAL_TO_GJ,
                    fusion=bd["heat_fusion"] * KCAL_TO_GJ, carbon=bd["coke"])
    ores = field.meta.get("ores") or {}
    fs = [(a, field[f"fs_{k}"][-1]) for k, a in ores.items()] if ores else field["fs"][-1]
    used = 12.0 * np.sum(m.V * (field["R2"] + field["R3"] + field["R6"]), axis=0)
    args = (field["t"][-1], fs, field["fl"][-1], m.stock.carbon - used)
    return dict(heat=float(np.sum(m.stock.heat(*args)[0])) * KCAL_TO_GJ, fusion=float(np.sum(m.stock.heat(*args, parts=True))) * KCAL_TO_GJ,
                carbon=float(np.sum(m.stock.carbon - used)))


# heat contents of hot metal and slag as tapped come from enthalpy.py; reductions at 25 C from standard heats of formation [kJ/mol]
SIDE = {"Si": (28.086, 910.7), "Mn": (54.938, 385.2), "P": (30.974, 0.5 * 1505.0),      # SiO2, MnO, 1/2 P2O5 -> element + O2
        "Ti": (47.867, 944.7), "V": (50.942, 0.5 * 1550.6), "Nb": (92.906, 0.5 * 1899.5)}         # TiO2, 1/2 V2O5, 1/2 Nb2O5; only on the page Design
SIDE_CO = {"Si": 2.0, "Mn": 1.0, "P": 2.5, "Ti": 2.0, "V": 2.5, "Nb": 2.5}                                              # kmol CO made per kmol
DISSOLVE_C = 22.6                                                                       # MJ/kmol, graphite into liquid iron


def furnace_balance(case: dict, kin: dict, field: Field2D, hot_metal: dict | None = None, T_metal: float | None = None,
                    T_slag: float | None = None, slag: float | None = None) -> dict:
    """Heat balance of the whole furnace, blast and charge to hot metal, slag and top gas [GJ/h]. Needs heat_data = "corrected".

    Between tuyere level and tap hole: the burning zone gives its gas to the furnace at the mean temperature of the tuyere level, colder than the
    flame; that difference and the heat of the burden must heat the coke for the burning zone, metal and slag to tapping
    temperature, and reduce the oxides that are left (FeO, Si, Mn, P). Whatever remains is the heat loss below the tuyeres: a
    result, not an input, and the test of the balance. hot_metal: kg/hr of the elements."""
    from . import raceway as rw
    m = Furnace2D(case, kin, field.meta["settings"])
    if not m.true_heat:
        raise ValueError('furnace_balance needs heat_data = "corrected"')
    hb, op, mb = heat_balance(case, kin, field), case["operation"], case["mass_balance"]
    f = rw.feed(op, case["raceway"])
    MJ = 1e-3
    inj = 0.0                                                          # heat of formation of coal [GJ/h], as in the flame temperature
    if f["pci"]:
        inj = f["pci"] * rw.coal_formation_heat(case["raceway"]["coal"]) * KCAL_TO_GJ
    blast = sum(f[k] * float(rw._h(k, case["raceway"]["T_blast"])) for k in ("O2", "N2", "H2O")) * KCAL_TO_GJ
    burning = -(2.0 * f["O2"] + f["O_coal"]) * rw.DH_CO * KCAL_TO_GJ
    steam = f["H2O"] * rw.DH_STEAM * KCAL_TO_GJ
    if hot_metal is None:
        W = mb["outputs"]["hot_metal"]
        hot_metal = {k: W * v for k, v in mb["compositions"]["hot_metal"].items()}
    Wm, Ws = sum(hot_metal.values()), op["Ws"] if slag is None else slag
    Tm = T_metal or case["hearth"]["T_hot_metal"]
    Ts = T_slag or Tm + 30.0                                           # Muchi (1967), Table 5: slag 30 K hotter than the metal
    metal = Wm * float(en.h_solid("Fe_l", Tm)[0]) * KCAL_TO_GJ
    slag_h = Ws * float(en.h_solid("slag_l", Ts)[0]) * KCAL_TO_GJ
    left = 3.0 * field.meta["oxide_left"] * m.kin["heats"]["R3"] * KCAL_TO_GJ
    side = sum(hot_metal.get(k, 0.0) / a * (h - SIDE_CO[k] * 110.53) * MJ for k, (a, h) in SIDE.items())
    side += hot_metal.get("C", 0.0) / 12.011 * DISSOLVE_C * MJ
    inputs = {"Coke and fuel burnt to CO": burning, "Hot blast": blast, "Charge": hb["inputs"]["Charge"], "Released by reactions": hb["inputs"]["Released by reactions"]}
    if inj > 0:
        inputs["Heat of formation of coal"] = inj
    outputs = {"Reactions above the tuyeres": hb["outputs"]["Absorbed by reactions"], "Reduction of the FeO left": left,
               "Si, Mn, P and C of the metal": side, "Blast moisture": steam, "Hot metal": metal, "Slag": slag_h, "Top gas": hb["outputs"]["Top gas"],
               "Wall loss above the tuyeres": hb["outputs"]["Wall loss"]}
    if inj < 0:
        outputs["Breaking down the coal"] = -inj
    if "Drying of the charge" in hb["outputs"]:
        outputs["Drying of the charge"] = hb["outputs"]["Drying of the charge"]
    tin, tout = sum(inputs.values()), sum(outputs.values())
    d, d1 = case["geometry"].get("Db"), case["geometry"].get("D1")
    journal = (400.0 * d + 1000.0 * d1 + 100.0) * 1e3 * KCAL_TO_GJ if d and d1 else None      # Muchi (1967), Eq. (106), whole furnace
    return dict(inputs=inputs, outputs=outputs, total_in=tin, remainder=tin - tout, remainder_share=(tin - tout) / tin,
                loss_journal=journal, hot_metal=Wm)
