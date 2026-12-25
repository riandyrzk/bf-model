"""Layer view of the burden: ore layers (sinter, lump ore, pellet) and coke layers in the furnace section.

DISPLAY ONLY. Muchi (1967) and Yagi & Muchi (1970) treat the burden at every height as one uniform
mixture (mean diameter dp, N particles per m3 of bed), and the equations of this model stay that way.
Here one charge of Table 1 is drawn as a coke layer and an ore layer, and the layers take their state
(lumpy, cohesive, dripping) from the calculated solid temperature.

From the paper:
  * volume of every material per charge, mean diameters, charges per day   (Table 1)
  * constant solids volume flow Fs from the stock line to the tuyeres      (Sec. V)
    -> every charge keeps its volume Vs, so its height at depth z is Vs / A(z)
From other journals:
  * cohesive zone 1473 K to the melting point, three stages by Sh*         (Dong et al. 2010, see zones2d)
  * layers that dip towards the axis and flatten on the way down           (Yagi et al. 1982, Table 3 and model2d.LAYER_BED)
From the 2D result: gas streamlines and speed, raceway, deadman (gasflow.py). A 1D result has no radial flow: straight lines.
Assumed for the drawing (not in the paper): ore sub-layers in the order sinter, lump ore,
pellet; fluxes and Mn ore mixed into the ore layer; pellet diameter; only coke below the melting level.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

from .config import display_name
from .gasflow import deadman_top, raceway_edge, streamlines, velocity
from .geometry import ShaftGeometry
from .model2d import LAYER_BED
from .zones2d import SH_LIMITS, T_SOFT, ZONE_COLORS, boundary_depth, reduction_limits

TEMPLATE = Path(__file__).resolve().parent / "assets" / "layers.html"
ORES = ("sinter", "lump_ore", "pellet")
FLUXES = ("limestone", "mn_ore", "silica")
PELLET_DIA_CM = 1.2      # ASSUMED: Table 1 gives no pellet diameter; drawing only
DIP = 32.5               # deg, slope of the layers at the stock line: mean of ore 35 and coke 30, Yagi et al. (1982), Table 3; drawing only
NEVER = 1e3              # depth [m] used when a temperature is not reached above the tuyeres


def charge_layers(case: dict, mix: dict | None = None) -> dict:
    """Volumes [m3 bed] and heights of the layers of one charge.

    mix: optional share of each ore type in the ore volume, e.g. {"sinter": 70, "pellet": 30}
         (normalised to 1). The ore volume of the charge does not change. None = Table 1.
    """
    if "charge" not in case:
        raise ValueError("this furnace file has no `charge:` block (materials per charge)")
    mat = case["charge"]["materials"]
    vol = {k: float(m["vol"]) for k, m in mat.items()}
    v_ore = sum(vol.get(k, 0.0) for k in ORES)
    if mix is not None:
        tot = sum(max(float(mix.get(k, 0.0)), 0.0) for k in ORES)
        if tot <= 0:
            raise ValueError("ore mix: at least one share must be positive")
        vol.update({k: v_ore * max(float(mix.get(k, 0.0)), 0.0) / tot for k in ORES})
    v_flux = sum(vol.get(k, 0.0) for k in FLUXES)
    v_tot = v_ore + v_flux + vol["coke"]
    A0 = ShaftGeometry.from_dict(case["geometry"]).area(0.0)
    dia = {k: (float(m["dia"]) if m.get("dia") else None) for k, m in mat.items()}
    dia["pellet"] = dia.get("pellet") or PELLET_DIA_CM
    return dict(vol={k: vol.get(k, 0.0) for k in ORES}, v_ore=v_ore, v_flux=v_flux, v_coke=vol["coke"],
                v_charge=v_tot, h_coke=vol["coke"] / A0, h_ore=(v_ore + v_flux) / A0,
                dia=dia, per_day=float(case["charge"]["per_day"]),
                Fs_table1=v_tot * float(case["charge"]["per_day"]) / 24.0)


def _isotherm(z, t, temp):
    """First depth where a single solid-temperature profile reaches temp."""
    k = np.nonzero(np.asarray(t) >= temp)[0]
    if len(k) == 0:
        return NEVER
    i = k[0]
    return float(z[0]) if i == 0 else float(np.interp(temp, [t[i - 1], t[i]], [z[i - 1], z[i]]))


def payload(case: dict, result, mix: dict | None = None) -> dict:
    """Everything the drawing needs. result: Profile or DataFrame (1D), or Field2D (2D)."""
    g = ShaftGeometry.from_dict(case["geometry"])
    ch = charge_layers(case, mix)
    is2d = hasattr(result, "xi")
    t_melt = float(case.get("options", {}).get("t_melt", 1673.0))
    temps = [T_SOFT] + [T_SOFT + s * (t_melt - T_SOFT) for s in SH_LIMITS] + [t_melt]
    keys = ("T", "t", "fs", "x", "y")
    if is2d:
        z, xi = np.asarray(result.z), np.asarray(result.xi)
        fields = {k: np.asarray(result[k]) for k in keys}
        iso = [np.nan_to_num(boundary_depth(result, T), nan=NEVER).tolist() for T in temps]
        mixed, direct = (np.nan_to_num(boundary_depth(result, T), nan=NEVER).tolist() for T in reduction_limits(result))
        rel = np.asarray(result.meta["m_ore"], float)       # ore share of each column / mean
    else:
        z_all = np.asarray(result["z"], float)
        pick = np.unique(np.linspace(0, len(z_all) - 1, 260).astype(int))
        z, xi, rel = z_all[pick], np.array([0.5]), np.array([1.0])
        fields = {k: np.asarray(result[k], float)[pick][:, None] for k in keys}
        t_all = np.asarray(result["t"], float)
        iso = [[_isotherm(z_all, t_all, T)] for T in temps]
        gone = np.nonzero(np.asarray(result["y"], float) <= 1e-3)[0]      # CO2 used up: solution loss
        direct = [float(z_all[gone[0]])] if len(gone) else [NEVER]
        mixed = direct                                      # the 1D model gasifies all CO2 at once: no mixed zone
    dec = {"T": 0, "t": 0, "fs": 3, "x": 3, "y": 3}
    f_ore = np.clip(ch["v_ore"] * rel / ch["v_charge"], 0.0, 1.0 - ch["v_flux"] / ch["v_charge"])
    return dict(
        name=display_name(case), model="2D" if is2d else "1D", H=g.H, Lh=g.Lh,
        zp=g.zp.tolist(), Rp=(g.Dp / 2).tolist(), z=np.round(z, 3).tolist(), xi=np.round(xi, 4).tolist(),
        fields={k: np.round(v, dec[k]).tolist() for k, v in fields.items()},
        iso=iso, mixed=mixed, direct=direct, temps=temps, zone_colors=list(ZONE_COLORS[3:6]),
        ore_share=[float(v / ch["v_ore"]) for v in ch["vol"].values()], ore_names=list(ORES),
        gas=_gas(result, is2d), dip=dict(tan=math.tan(math.radians(DIP)), f_equal=LAYER_BED["f_equal"], f_flat=LAYER_BED["f_flat"], low=math.tan(math.radians(30.0))),
        f_ore=f_ore.tolist(), f_flux=ch["v_flux"] / ch["v_charge"], charge=ch,
        Fs=float(case["operation"]["Fs"]), custom_mix=mix is not None)


def _gas(result, is2d: bool, n: int = 7) -> dict:
    """Streamlines (r/R at depths z), upward speed on them relative to the mean, inner end of the raceway and top of the deadman."""
    if not is2d or "void" not in getattr(result, "data", {}):
        return dict(z=[0.0, NEVER], q=[[(k + 0.5) / n] * 2 for k in range(n)], u=[[1.0, 1.0]] * n, raceway=None, deadman=None)
    z, q = streamlines(result, n)
    up = np.maximum(velocity(result)[0], 0.0)
    up = np.vstack([up[:1], up, up[-1:]])
    u = np.array([np.interp(q[i], result.xi, up[i]) for i in range(len(z))]) / float(np.mean(up))
    top = deadman_top(result)
    return dict(z=np.round(z, 3).tolist(), q=np.round(q.T, 4).tolist(), u=np.round(np.clip(u.T, 0.2, 3.0), 3).tolist(), raceway=raceway_edge(result),
                deadman=None if top is None else np.nan_to_num(top, nan=NEVER).tolist())


def build_html(data: dict, autoplay: bool = True, phase: float = 0.0, compact: int | None = None) -> str:
    """Self-contained HTML page (canvas, no external files) for the app or a browser.

    compact: height limit in px of the drawing; shows only the drawing and its buttons on white."""
    def clean(o):
        if isinstance(o, float) and not math.isfinite(o):
            return None
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        return o
    js = json.dumps(clean(dict(data, autoplay=autoplay, phase=phase, compact=compact)), allow_nan=False).replace("<", "\\u003c")
    return TEMPLATE.read_text(encoding="utf-8").replace("/*DATA*/null", js)
