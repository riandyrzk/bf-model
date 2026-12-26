"""Plant inputs (t/h of each material, blast) -> parameters of the 1D and 2D models.

The models take the charge as bed properties (volume flow Fs, bulk density, hematite and limestone
concentration, coke share, particle size). An operator knows t/h of sinter, lump ore, pellet, coke
and limestone. This module converts one into the other; it contains no furnace physics.

Everything is scaled from the furnace file: a quantity of the paper's operating point is multiplied by
(value with the new inputs) / (value with the file's inputs). With the file's own inputs the result is
therefore exactly the validated case. Assumptions: README lists 3e and 3f.
Separate ores: ``inputs["materials"]`` (see ores.separate) gives sinter, lump ore and pellet their own analysis (``compositions``) and
their own size, porosity and reducibility (``ores``). The file's own operating point stays the reference (README list 3i).
FeO of the slag: ``inputs["slag_FeO"]`` (mass fraction, default 0), only for the element balance (production.py, list 3p).
Moisture: ``inputs["moisture"]`` {material: share of the wet mass}; the t/h stay dry and the water comes on top (moisture.py, list 3j).
The gas temperature at the tuyeres follows from hot blast, oxygen, moisture, oil and coal (raceway.py).
"""
from __future__ import annotations

import copy
import math

from .config import deep_merge
from .massbalance import MassBalance, compute
from .moisture import water_of
from .ores import rate_factor
from .raceway import VM, feed, flame_temperature, reference_eta, tuyere_gas_temperature

ORES = ("sinter", "lump_ore", "pellet")
PELLET_BULK = 2.0       # t/m3 bed: Muchi (1967) Table 1, furnace A (0.20 t / 0.10 m3); used if the file has no pellet
# Start values of the simulator (page Model): ore share at the centre, half radius and wall, relative to the mean. The straight line from 0.4 to 0.8
# of Shen et al., Metall. Mater. Trans. B 46 (2015) 432, Fig. 4, divided by its mean over the section, 0.667.   # ASSUMED for any other furnace
START_ORE_SHARE = (0.6, 0.9, 1.2)
# Goes with the corrected heat data (README list 3l): coke gasifies CO2 and steam at the speed of the rate equations, k2 of Yagi & Muchi, Trans. ISIJ 10
# (1970) 392, Eq. (4), instead of all at once above an assumed 1273 K. Muchi (1967), Eq. (25), prints the same k2 with 10^3, probably a misprint.
CORRECTED_KINETICS = {"R2": {"k2": {"A": 2.99e13}}}
CORRECTED_2D = {"heat_data": "corrected", "t_solution_loss": 9999.0, "hearth_gas": True, "shift": "kinetic", "max_iter": 1200}
# 9999 K: never; hearth_gas: CO made below the tuyeres joins the gas; shift: rate equation of Yagi & Muchi (1970, p. 181) instead of equilibrium;
# max_iter: the mixed bed settles slowly
MIN_LIMESTONE = 1e-3    # share of the file's limestone kept as a floor (the models divide by its concentration)


def ore_profile(rel=START_ORE_SHARE) -> dict:
    """2D settings for a relative ore share at the centre, half radius and wall; empty for an even burden."""
    return {"ore_profile": {"r": [0.0, 0.5, 1.0], "rel": list(rel)}} if len(set(rel)) > 1 else {}


def default_inputs(case: dict) -> dict:
    """Inputs of the furnace file: t/h of each material, dry blast incl. added oxygen [Nm3/min],
    blast moisture [g/Nm3], hot-blast temperature [K], oxygen enrichment [% points above 21], coal and oil [t/h]."""
    mb = case["mass_balance"]
    split, inp = mb["ore_split"], mb["inputs"]
    tot = sum(split.values())
    out = {k: inp["ore"] * split.get(k, 0.0) / tot / 1e3 for k in ORES}
    out.update(coke=inp["coke"] / 1e3, limestone=inp["limestone"] / 1e3,
               Fb=float(case["operation"]["Fb"]), humidity=float(case["operation"]["humidity"]),
               T_blast=float(case["raceway"]["T_blast"]), O2_enrichment=0.0,
               pci=case["raceway"]["pci"] / 1e3, oil=inp.get("oil", 0.0) / 1e3)
    return out


def _ore_iron(compositions: dict, inputs: dict) -> float:
    """Iron in the ores [t/h]; an ore without an analysis of its own has the average one of the file."""
    return sum(inputs[k] * compositions.get(k, compositions["ore"])["TFe"] for k in ORES)


def _mean_ore_size(case: dict) -> float:
    """Sauter mean size of the ores in the charge table of the furnace file [m] (A 1.94 cm)."""
    m = {k: q for k, q in case["charge"]["materials"].items() if k in ORES and q.get("dia") and q["vol"] > 0}
    return sum(q["vol"] for q in m.values()) / sum(q["vol"] / (q["dia"] / 100) for q in m.values())


def _separate_ores(case: dict, inputs: dict, vol: dict, compositions: dict, po: float) -> tuple[dict, float]:
    """(burden.ores, mean ore size) for ores with their own properties; po: ore share of the bed volume.

    Size and number per m3 keep the ratio to the charge table that the file's d_ore and N_ore have for the single ore, so three ores of
    the mean size, the same porosity and factor 1 react exactly like the single ore."""
    bu, d0 = case["burden"], _mean_ore_size(case)
    q, tot = inputs["materials"]["ores"], sum(vol[k] for k in ORES)
    present = [k for k in ORES if vol[k] > 0]
    iron = {k: inputs[k] * compositions[k]["TFe"] for k in present}
    po0 = 1.0 - bu["vol_frac_coke"] - bu["vol_frac_limestone"]
    ores = {k: dict(d=(bu.get("d_ore") or bu["dp"]) * q[k]["size"] / d0,
                    N=bu["N_ore"] * po / po0 * vol[k] / tot * (d0 / q[k]["size"]) ** 3,
                    porosity=q[k]["porosity"], share=iron[k] / sum(iron.values()),
                    k_factor=q[k].get("k_factor") or rate_factor(compositions[k], q[k]["porosity"], q[k]["RI"])) for k in present}
    return ores, tot / sum(vol[k] / q[k]["size"] for k in present)


def _bulk_density(case: dict, k: str, materials: dict | None = None) -> float:
    own = ((materials or {}).get("ores") or {}).get(k, {}).get("bulk")
    if own:
        return own
    m = case["charge"]["materials"].get(k, {})
    if m.get("vol"):
        return m["mass"] / m["vol"]
    if k == "pellet":
        return PELLET_BULK
    raise ValueError(f"no charge volume for {k} in the furnace file")


def balance_case(case: dict, inputs: dict) -> dict:
    """Copy of the case with the inputs in its mass_balance block (kg/h)."""
    base = default_inputs(case)
    c = copy.deepcopy(case)
    mb = c["mass_balance"]
    ore = sum(inputs[k] for k in ORES)
    if ore <= 0 or inputs["coke"] <= 0 or inputs["Fb"] <= 0:
        raise ValueError("ore, coke and blast must be above zero")
    if inputs["T_blast"] <= 298.0 or not 0.0 <= inputs["O2_enrichment"] <= 79.0 or min(inputs["pci"], inputs["oil"]) < 0:
        raise ValueError("hot blast, oxygen, coal or oil out of range")
    mb["inputs"].update(ore=ore * 1e3, coke=inputs["coke"] * 1e3, limestone=inputs["limestone"] * 1e3,
                        Fb=mb["inputs"]["Fb"] * inputs["Fb"] / base["Fb"],
                        Vb=mb["inputs"]["Vb"] * inputs["humidity"] / base["humidity"],
                        O2_blast=0.21 + inputs["O2_enrichment"] / 100.0, pci=inputs["pci"] * 1e3, oil=inputs["oil"] * 1e3)
    mb["compositions"]["pci"] = {k: v for k, v in case["raceway"]["coal"].items() if k in ("C", "H", "O", "N")}
    mb["compositions"].update(copy.deepcopy(inputs.get("materials", {}).get("compositions", {})))
    mb["ore_split"] = {k: inputs[k] for k in ORES}
    if inputs.get("slag_FeO"):
        mb["outputs"]["slag_FeO"] = inputs["slag_FeO"]
    water = water_of(inputs)
    if water:
        mb["inputs"]["burden_water"] = water
    return c


def predicted_balance(case: dict, inputs: dict) -> MassBalance:
    """Hot metal, slag and top gas from the inputs by element balances (massbalance.py)."""
    return compute(balance_case(case, inputs), predicted=True)


def model_overrides(case: dict, inputs: dict) -> dict:
    """Overrides for ``simulate`` / ``simulate2d``. Empty when the inputs are those of the file.

    FeO in the slag counts only in the element balance: the models reduce all iron (README list 3p)."""
    inputs = {k: v for k, v in inputs.items() if k != "slag_FeO"}
    out, water = _dry_overrides(case, inputs), water_of(inputs)
    if water:
        out.setdefault("operation", {})["burden_water"] = water
    return out


def _dry_overrides(case: dict, inputs: dict) -> dict:
    base = default_inputs(case)
    mat = inputs.get("materials") or {}
    if not mat and all(math.isclose(inputs[k], base[k], rel_tol=1e-9, abs_tol=1e-9) for k in base):
        return {}
    op, bu, top, mb = case["operation"], case["burden"], case["top"], case["mass_balance"]
    fixed = {k: mb["inputs"].get(k, 0.0) / 1e3 for k in ("mn_ore", "silica")}     # t/h, not varied
    bulk0 = {k: _bulk_density(case, k) for k in (*ORES, "coke", "limestone")}
    bulk = {k: _bulk_density(case, k, mat) for k in bulk0}
    v_fixed = sum(m / _bulk_density(case, k) for k, m in fixed.items() if m > 0)

    def bed(i, bulk):
        vol = {k: i[k] / bulk[k] for k in bulk}
        return dict(vol=vol, V=sum(vol.values()) + v_fixed, M=sum(i[k] for k in bulk) + sum(fixed.values()),
                    ore=sum(i[k] for k in ORES), v_ore=sum(vol[k] for k in ORES))

    b0 = bed(base, bulk0)
    b1 = bed({**inputs, "limestone": max(inputs["limestone"], MIN_LIMESTONE * base["limestone"])}, bulk)
    rV, r_ore = b1["V"] / b0["V"], b1["ore"] / b0["ore"]
    r_lime = b1["vol"]["limestone"] / b0["vol"]["limestone"]
    comp = mb["compositions"]
    fe_mn = fixed["mn_ore"] * comp["mn_ore"]["TFe"]
    comp1 = {**comp, **mat.get("compositions", {})}
    r_fe = (_ore_iron(comp1, inputs) + fe_mn) / (_ore_iron(comp, base) + fe_mn)

    # bed shares; the ore keeps its particle size, so N per m3 follows the ore share of the bed
    pc0, pl0 = bu["vol_frac_coke"], bu["vol_frac_limestone"]
    po0 = 1.0 - pc0 - pl0
    pc, pl = pc0 * (b1["vol"]["coke"] / b0["vol"]["coke"]) / rV, pl0 * r_lime / rV
    po = 1.0 - pc - pl
    d_ore = (6.0 * (1.0 - case["assumed"]["void"]) * po0 / (math.pi * bu["N_ore"])) ** (1.0 / 3.0)
    inv_d = lambda o, c, l, d=d_ore: o / d + c / bu["dc"] + l / bu["dL"]     # noqa: E731  Sauter mean, as in model2d
    ores, r_d = {}, 1.0                                                 # r_d: mean ore size / that of the file
    if mat.get("ores"):
        ores, d1 = _separate_ores(case, inputs, b1["vol"], {k: comp1.get(k, comp1["ore"]) for k in ORES}, po)
        r_d = d1 / _mean_ore_size(case)

    coal = case["raceway"]["coal"]
    raceway = dict(T_blast=inputs["T_blast"], pci=inputs["pci"] * 1e3, oil=inputs["oil"] * 1e3)
    m0, m1 = predicted_balance(case, base), predicted_balance(case, inputs)
    slag = {id(m): next(s.mass for s in m.streams if s.name == "Slag") for m in (m0, m1)}
    gas = {key: max(top[key] + m1.top_gas[sp] - m0.top_gas[sp], 0.0)
           for key, sp in (("x0", "CO"), ("y0", "CO2"), ("w0", "H2"))}
    if gas["x0"] < 0.02 or gas["y0"] < 0.0:
        raise ValueError("these inputs leave no CO in the top gas: too little coke for this ore and blast")
    materials = {k: dict(m) for k, m in case["charge"]["materials"].items()}
    for k in bulk:      # one charge keeps its number per day; its amounts follow the inputs (layer drawing)
        f = 24.0 / case["charge"]["per_day"]
        if base[k] > 0:
            f = materials[k]["mass"] / base[k]
        materials[k].update(mass=inputs[k] * f, vol=inputs[k] * f / bulk[k])
    out = {
        "operation": dict(Fb=inputs["Fb"], Fb_wet=op["Fb_wet"] * inputs["Fb"] / base["Fb"],
                          humidity=inputs["humidity"], Fs=op["Fs"] * rV,
                          rho_b0=op["rho_b0"] * b1["M"] / b0["M"] / rV, cH0=op["cH0"] * r_fe / rV,
                          cL0=op["cL0"] * r_lime / rV, FmH=op["FmH"] * r_fe,
                          Ws=op["Ws"] * slag[id(m1)] / slag[id(m0)], sum_latent=op["sum_latent"] * r_ore,
                          O2_blast=0.21 + inputs["O2_enrichment"] / 100.0,
                          N2_injected=inputs["pci"] * 1e3 * coal["N"] / 28.014 * VM,
                          CO_injected=inputs["pci"] * 1e3 * coal["O"] / 15.999 * VM),
        "raceway": raceway,
        "burden": dict(vol_frac_coke=pc, vol_frac_limestone=pl, N_ore=bu["N_ore"] * po / po0 / r_d ** 3,
                       dp=bu["dp"] * inv_d(po0, pc0, pl0) / inv_d(po, pc, pl, d_ore * r_d)),
        "top": gas,
        "charge": {"materials": materials},
    }
    if ores:
        out["burden"].update(ores=ores, d_ore=(bu.get("d_ore") or bu["dp"]) * r_d)
        for k in ORES:
            materials[k]["dia"] = 100 * mat["ores"][k]["size"]
    out["operation"]["T_tuyere_gas"] = tuyere_gas_temperature({**op, **out["operation"]}, {**case["raceway"], **raceway},
                                                              reference_eta(case))
    return out


def corrected_base(case: dict) -> dict:
    """Overrides of the furnace file that go with heat_data = "corrected" (README list 3l). Nothing is fitted:

    * ore size: mean of the charge table (A 1.94 cm) instead of the 2.10 cm that was fitted with the heat data of 1967;
    * number of ore particles: from the ore share of the bed volume, the void and that size, so number and size fit together."""
    bu, d = case["burden"], _mean_ore_size(case)
    po = 1.0 - bu["vol_frac_coke"] - bu["vol_frac_limestone"]
    return {"burden": dict(d_ore=d, N_ore=6.0 * (1.0 - case["assumed"]["void"]) * po / (math.pi * d ** 3))}


def charged_reduction(case: dict, inputs: dict | None = None) -> float:
    """Degree of reduction of the ore as charged, from its FeO: oxygen missing against Fe2O3 (A 0.049)."""
    i = inputs or default_inputs(case)
    comp = {**case["mass_balance"]["compositions"], **(i.get("materials") or {}).get("compositions", {})}
    fe = feo = 0.0
    for k in ORES:
        a = comp.get(k, comp["ore"])
        fe, feo = fe + i[k] * a["TFe"] / 55.845, feo + i[k] * a.get("FeO", 0.0) / 71.844
    return 0.5 * feo / (1.5 * fe)


def corrected_overrides(case: dict, inputs: dict | None = None, raceway: bool = False) -> dict:
    """``model_overrides`` for heat_data = "corrected".

    raceway: the gas enters only in front of the tuyeres (setting raceway_depth). It then has the flame temperature of Eq. (91); the mean of
    Eq. (92), 2200 K for A and D, is one over the whole section, colder middle included, and belongs to a gas that enters everywhere."""
    corr = corrected_base(case)
    out = deep_merge(corr, model_overrides(deep_merge(case, corr), inputs or default_inputs(case)))
    hm = next(s for s in predicted_balance(case, inputs or default_inputs(case)).streams if s.name == "Hot metal")
    side = sum(hm.elements.get(k, 0.0) / a * n for k, a, n in (("Si", 28.086, 2.0), ("Mn", 54.938, 1.0), ("P", 30.974, 2.5)))      # as heatbalance.SIDE_CO
    out = deep_merge(out, {"top": {"fs0": charged_reduction(case, inputs)}, "operation": {"side_CO": side}})
    if raceway:
        c = deep_merge(case, out)
        out = deep_merge(out, {"operation": {"T_tuyere_gas": flame_temperature(feed(c["operation"], c["raceway"]), c["raceway"])}})
    return out


def carbon_check(case: dict, inputs: dict, field) -> dict:
    """Carbon the 2D run gasifies against the carbon the inputs supply [kg/h].

    The 2D model burns coke according to the blast and the reactions; it does not know how much coke is
    charged per hour. The two agree at a consistent operating point. A ratio above 1 means that this blast
    and ore need more coke than is charged, below 1 that coke would be left over.
    """
    b = predicted_balance(case, inputs)
    mass = {s.name: s.elements.get("C", 0.0) for s in b.streams}
    supplied = (mass["Coke"] + mass.get("Injected oil", 0.0) + mass.get("PCI (coal)", 0.0)
                - mass["Hot metal"] - mass["Dust"])
    tg = field.meta["top_gas"]
    limestone = 12.011 * float((field["R4"] * field["V"]).sum())
    used = 12.011 * tg["F"] * (tg["x"] + tg["y"]) / 22.4 - limestone
    if "oxide_left" in field.meta:       # corrected heat: the FeO left at the tuyeres is reduced by carbon in the hearth (heatbalance.furnace_balance)
        used += 12.011 * (3.0 * field.meta["oxide_left"] - field.meta.get("hearth_CO", 0.0))      # hearth_CO is already in the top gas
    return dict(supplied=supplied, used=used, ratio=used / supplied if supplied > 0 else float("inf"))
