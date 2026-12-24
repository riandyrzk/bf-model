"""Plant inputs (t/h of each material, blast) -> parameters of the 1D and 2D models.

The models take the charge as bed properties (volume flow Fs, bulk density, hematite and limestone
concentration, coke share, particle size). An operator knows t/h of sinter, lump ore, pellet, coke
and limestone. This module converts one into the other; it contains no furnace physics.

Everything is scaled from the furnace file: a quantity of the paper's operating point is multiplied by
(value with the new inputs) / (value with the file's inputs). With the file's own inputs the result is
therefore exactly the validated case. Assumptions: README lists 3e and 3f.
Other raw materials: ``inputs["materials"]`` (analyses of ores, coke, limestone and coal, see ``indonesian_inputs``) replaces
those of the furnace file; the file's own operating point stays the reference everything is scaled from (README list 3h).
The gas temperature at the tuyeres follows from hot blast, oxygen, moisture, oil and coal (raceway.py).
"""
from __future__ import annotations

import copy
import math

from .config import DATA_DIR, load_yaml
from .massbalance import MassBalance, compute
from .raceway import VM, reference_eta, tuyere_gas_temperature

ORES = ("sinter", "lump_ore", "pellet")
PELLET_BULK = 2.0       # t/m3 bed: Muchi (1967) Table 1, furnace A (0.20 t / 0.10 m3); used if the file has no pellet
MIN_LIMESTONE = 1e-3    # share of the file's limestone kept as a floor (the models divide by its concentration)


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


def air_moisture(T_C: float, RH: float, p_kPa: float = 101.325) -> float:
    """Moisture of ambient air [g per Nm3 of dry air]; vapour pressure by the Magnus formula."""
    pv = RH * 0.6112 * math.exp(17.62 * T_C / (243.12 + T_C))
    return 1000.0 * pv / (p_kPa - pv) * 18.015 / 22.414


def indonesian_inputs(case: dict) -> tuple[dict, dict]:
    """(inputs, S and P of the charge) for Indonesian raw materials and air: data/materials_indonesia.yaml.

    What that file does not give (blast volume, hot-blast temperature) stays as in the furnace file."""
    d = load_yaml(DATA_DIR / "materials_indonesia.yaml")
    inputs = {**default_inputs(case), "humidity": air_moisture(d["site"]["air_T"], d["site"]["air_RH"]), **d["inputs"]}
    return {**inputs, "materials": {k: d[k] for k in ("compositions", "coal", "coal_ash")}}, dict(d["charge"])


def coal_of(case: dict, inputs: dict) -> dict:
    """Analysis of the injected coal: of the chosen materials, else of the furnace file."""
    return inputs.get("materials", {}).get("coal") or case["raceway"]["coal"]


def _ore_iron(compositions: dict, inputs: dict) -> float:
    """Iron in the ores [t/h]; an ore without an analysis of its own has the average one of the file."""
    return sum(inputs[k] * compositions.get(k, compositions["ore"])["TFe"] for k in ORES)


def _bulk_density(case: dict, k: str) -> float:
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
    mb["compositions"]["pci"] = {k: v for k, v in coal_of(case, inputs).items() if k in ("C", "H", "O", "N")}
    mb["compositions"].update(copy.deepcopy(inputs.get("materials", {}).get("compositions", {})))
    mb["ore_split"] = {k: inputs[k] for k in ORES}
    return c


def predicted_balance(case: dict, inputs: dict) -> MassBalance:
    """Hot metal, slag and top gas from the inputs by element balances (massbalance.py)."""
    return compute(balance_case(case, inputs), predicted=True)


def model_overrides(case: dict, inputs: dict) -> dict:
    """Overrides for ``simulate`` / ``simulate2d``. Empty when the inputs are those of the file."""
    base = default_inputs(case)
    if not inputs.get("materials") and all(math.isclose(inputs[k], base[k], rel_tol=1e-9, abs_tol=1e-9) for k in base):
        return {}
    op, bu, top, mb = case["operation"], case["burden"], case["top"], case["mass_balance"]
    fixed = {k: mb["inputs"].get(k, 0.0) / 1e3 for k in ("mn_ore", "silica")}     # t/h, not varied
    bulk = {k: _bulk_density(case, k) for k in (*ORES, "coke", "limestone")}
    v_fixed = sum(m / _bulk_density(case, k) for k, m in fixed.items() if m > 0)

    def bed(i):
        vol = {k: i[k] / bulk[k] for k in bulk}
        return dict(vol=vol, V=sum(vol.values()) + v_fixed, M=sum(i[k] for k in bulk) + sum(fixed.values()),
                    ore=sum(i[k] for k in ORES), v_ore=sum(vol[k] for k in ORES))

    b0 = bed(base)
    b1 = bed({**inputs, "limestone": max(inputs["limestone"], MIN_LIMESTONE * base["limestone"])})
    rV, r_ore = b1["V"] / b0["V"], b1["ore"] / b0["ore"]
    r_lime = b1["vol"]["limestone"] / b0["vol"]["limestone"]        # bed volume
    comp = mb["compositions"]
    fe_mn = fixed["mn_ore"] * comp["mn_ore"]["TFe"]
    comp1 = {**comp, **inputs.get("materials", {}).get("compositions", {})}
    r_fe = (_ore_iron(comp1, inputs) + fe_mn) / (_ore_iron(comp, base) + fe_mn)

    # bed shares; the ore keeps its particle size, so N per m3 follows the ore share of the bed
    pc0, pl0 = bu["vol_frac_coke"], bu["vol_frac_limestone"]
    po0 = 1.0 - pc0 - pl0
    pc, pl = pc0 * (b1["vol"]["coke"] / b0["vol"]["coke"]) / rV, pl0 * r_lime / rV
    po = 1.0 - pc - pl
    d_ore = (6.0 * (1.0 - case["assumed"]["void"]) * po0 / (math.pi * bu["N_ore"])) ** (1.0 / 3.0)
    inv_d = lambda o, c, l: o / d_ore + c / bu["dc"] + l / bu["dL"]     # noqa: E731  Sauter mean, as in model2d

    coal = coal_of(case, inputs)
    raceway = dict(coal=coal, T_blast=inputs["T_blast"], pci=inputs["pci"] * 1e3, oil=inputs["oil"] * 1e3)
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
                          cL0=op["cL0"] * r_lime * comp1["limestone"]["CaO"] / comp["limestone"]["CaO"] / rV, FmH=op["FmH"] * r_fe,
                          Ws=op["Ws"] * slag[id(m1)] / slag[id(m0)], sum_latent=op["sum_latent"] * r_ore,
                          O2_blast=0.21 + inputs["O2_enrichment"] / 100.0,
                          N2_injected=inputs["pci"] * 1e3 * coal["N"] / 28.014 * VM,
                          CO_injected=inputs["pci"] * 1e3 * coal["O"] / 15.999 * VM),
        "raceway": raceway,
        "burden": dict(vol_frac_coke=pc, vol_frac_limestone=pl, N_ore=bu["N_ore"] * po / po0,
                       dp=bu["dp"] * inv_d(po0, pc0, pl0) / inv_d(po, pc, pl)),
        "top": gas,
        "charge": {"materials": materials},
    }
    out["operation"]["T_tuyere_gas"] = tuyere_gas_temperature({**op, **out["operation"]}, {**case["raceway"], **raceway},
                                                              reference_eta(case))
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
    return dict(supplied=supplied, used=used, ratio=used / supplied if supplied > 0 else float("inf"))
