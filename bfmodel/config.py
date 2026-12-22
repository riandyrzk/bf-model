"""Loading of the editable YAML data files.

Every number the model uses comes from ``data/kinetics.yaml`` (shared physics)
and one ``data/furnace_*.yaml`` (geometry + operating data). Overrides (for
example from the interactive sliders) are applied as nested dictionaries.
"""
from __future__ import annotations

import copy
from pathlib import Path
from typing import Any

import yaml

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


def deep_merge(base: dict, override: dict | None) -> dict:
    out = copy.deepcopy(base)
    for k, v in (override or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_merge(out[k], v)
        else:
            out[k] = v
    return out


def _coerce(obj):
    """PyYAML (YAML 1.1) reads 4.49e4 as a string; turn such strings into floats."""
    if isinstance(obj, dict):
        return {k: _coerce(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_coerce(v) for v in obj]
    if isinstance(obj, str):
        try:
            return float(obj)
        except ValueError:
            return obj
    return obj


def load_yaml(path: str | Path) -> dict[str, Any]:
    with open(path, "r", encoding="utf-8") as fh:
        return _coerce(yaml.safe_load(fh))


def available_furnaces(data_dir: str | Path = DATA_DIR) -> list[str]:
    return sorted(p.stem.replace("furnace_", "") for p in Path(data_dir).glob("furnace_*.yaml"))


def load_case(furnace: str = "A", overrides: dict | None = None,
              kinetics_overrides: dict | None = None,
              data_dir: str | Path = DATA_DIR) -> tuple[dict, dict]:
    """Return ``(case, kinetics)`` dictionaries for furnace ``furnace``.

    ``furnace`` is either a short name (``"A"`` -> ``data/furnace_A.yaml``) or a path.
    """
    data_dir = Path(data_dir)
    p = Path(furnace)
    if not p.suffix:
        p = data_dir / f"furnace_{furnace}.yaml"
    case = deep_merge(load_yaml(p), overrides)
    kin = deep_merge(load_yaml(data_dir / "kinetics.yaml"), kinetics_overrides)
    return case, kin


def display_name(case: dict) -> str:
    """Name shown in the simulator; ``name`` keeps the paper's own label for validation and saved figures."""
    return str(case.get("display_name") or case.get("name", ""))
