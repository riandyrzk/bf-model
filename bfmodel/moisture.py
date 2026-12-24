"""Free water of the charge (sinter, lump ore, pellet, coke, limestone) and its evaporation at the top of the furnace.

Muchi (1967) has no water in the charge; without ``operation.burden_water`` nothing in the models changes.

* Amount: kg/h from the moisture of each material [mass share of the wet material]; the t/h of the materials are dry.
* Where: the share of the water that has left the burden rises linearly with the burden temperature over ``DRYING_RANGE``
  (enthalpy method, as for the heat of fusion). Water that has evaporated does not condense again.
* Heat: taken from the burden, from water at 298 K to steam at the burden temperature.
* Steam: goes up with the gas (volume, density, heat capacity, pressure drop) but does not react. The water-gas shift needs 400-450 C
  (Kemppainen et al., ISIJ Int. 54 (2014) 801); the equilibrium of Eq. (77) would turn nearly all of it into H2 at the cold top.
Data: data/moisture.yaml; assumptions: README list 3j.
"""
from __future__ import annotations

import numpy as np

from .config import DATA_DIR, load_yaml
from .properties import gas_cp

MATERIALS = ("sinter", "lump_ore", "pellet", "coke", "limestone")
M_H2O, VM = 18.015, 22.4
T_REF = 298.0
LATENT = 2442.0 / 4.1868            # kcal/kg, evaporation at 298 K (steam tables)
DRYING_RANGE = (323.0, 373.0)       # K, burden temperature at which the water starts to leave and is gone; option ``drying_range``  # ASSUMED
MAX_MOISTURE = 0.30


def moisture_data() -> dict:
    """data/moisture.yaml: {material: typical moisture [mass share of the wet material]}."""
    return load_yaml(DATA_DIR / "moisture.yaml")["typical"]


def water_of(inputs: dict) -> dict:
    """Water brought by each material [kg/h] for the inputs of operating.py (t/h dry, ``moisture`` as shares of the wet mass)."""
    out = {}
    for k, u in (inputs.get("moisture") or {}).items():
        if k not in MATERIALS:
            raise ValueError(f"moisture of an unknown material: {k}")
        if not 0.0 <= u <= MAX_MOISTURE:
            raise ValueError(f"moisture of {k.replace('_', ' ')} must be 0 to {100 * MAX_MOISTURE:.0f} %")
        if u > 0 and inputs[k] > 0:
            out[k] = 1e3 * inputs[k] * u / (1.0 - u)
    return out


def steam_heat(T):
    """Heat content of steam C T [kcal/kg] on the scale of Eq. (78)."""
    return gas_cp(T, 0.0, 0.0, 0.0, 1.0)[0] * T


def drying_heat(t):
    """Heat to turn water of 298 K into steam at t [kcal/kg]."""
    return LATENT + steam_heat(t) - steam_heat(T_REF)


def nm3(kg):
    return kg / M_H2O * VM


def drying_range(options: dict) -> tuple[float, float]:
    lo, hi = options.get("drying_range") or DRYING_RANGE
    if not hi > lo:
        raise ValueError("drying_range must rise")
    return float(lo), float(hi)


def evaporated(t, limits):
    """Share of the water that has left the burden at the temperature t."""
    return np.clip((t - limits[0]) / (limits[1] - limits[0]), 0.0, 1.0)
