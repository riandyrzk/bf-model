"""Heat balance of a 2D result, stock line to tuyere level (the model domain).

Uses the model's own heat capacities (Eqs. 78-80), heats of reaction and wall loss (Eq. 83); nothing is
added or fitted. Sensible heats are above 298 K. The hearth and the combustion in the raceway are outside this balance,
because they are outside the model; so is the heat of fusion, unless the run had ``latent_heat`` on.
"""
from __future__ import annotations

import numpy as np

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
