"""How the critical points and bond paths are drawn, kept in settings.json.

Folder plugins must use exactly ``settings.json``: the Plugin Installer keeps only
that name when it replaces the folder on an update.
"""

from __future__ import annotations

import json
import logging
import math
import os
import re

_LOG = logging.getLogger(__name__)
SETTINGS_FILE = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "settings.json"
)

DEFAULTS = {
    "molecule": "aim",
    "atom_radius": 0.14,
    "stick_radius": 0.05,
    "color_atoms": "#808080",
    "color_sticks": "#ffffff",
    "stick_opacity": 0.35,
    "molecule_opacity": 0.25,
    "show_BCP": True,
    "show_RCP": True,
    "show_CCP": True,
    "show_NCP": True,
    "show_paths": True,
    "color_BCP": "#2ca02c",
    "color_RCP": "#d62728",
    "color_CCP": "#1f77b4",
    "color_NCP": "#7f7f7f",
    "color_paths": "#ff7f0e",
    "color_selected": "#ffe000",
    "point_radius": 0.09,
    "path_radius": 0.03,
    "opacity": 1.0,
    "dash_weak": True,
    "weak_rho": 0.05,
    "label_atoms": False,
    "label_BCP": False,
    "label_RCP": False,
    "label_CCP": False,
    "label_NCP": False,
    "label_content": "name",
    "label_decimals": 3,
    "label_size": 16,
    "label_bold": True,
    "color_label": "#000000",
    "color_map_positive": "#d6604d",
    "color_map_negative": "#4393c3",
    "color_map_low": "#ffffd9",
    "color_map_high": "#225ea8",
    "color_map_zero": "#f7f7f7",
    "color_map_lines": "#000000",
    "size_map_lines": 0.6,
    "size_map_paths": 2.0,
    "size_map_points": 6.0,
    "size_map_text": 9,
    "map_quantity": "laplacian",
    "map_fill": True,
    "map_lines": False,
    "map_atoms": True,
    "map_labels": True,
    "map_cps": True,
    "map_paths": True,
    "map_margin": 2.0,
    "map_size": 150,
    "map_size_short": 0,  # 0: as many as the longer side asks for
    "map_tolerance": 0.2,
    "map_opacity": 0.9,
    "map_scale": "powers",
    "map_steps": 20,
    "map_low_rho": None,  # None: automatic, see section.value_range
    "map_high_rho": None,
    "map_low_laplacian": None,
    "map_high_laplacian": None,
    "map_colors_rho": "two",
    "map_colors_laplacian": "two",
    "map_reverse_rho": False,
    "map_reverse_laplacian": False,
    "map_values": False,
    "map_colorbar": True,
    "map_title": True,
    "map_axes": True,
    "map_dpi": 300,
    "map_transparent": False,
}
#: What a label can say, and how the settings window calls it.
LABEL_CONTENTS = {
    "name": "Name",
    "rho": "ρ",
    "laplacian": "∇²ρ",
    "ellipticity": "Ellipticity",
    "energy": "H",
    "name_rho": "Name and ρ",
}
LIMITS = {
    "point_radius": (0.02, 0.5),
    "path_radius": (0.005, 0.2),
    "opacity": (0.05, 1.0),
    "molecule_opacity": (0.05, 0.95),
    "atom_radius": (0.02, 1.0),
    "stick_radius": (0.01, 0.5),
    "stick_opacity": (0.05, 1.0),
    "weak_rho": (0.0, 1.0),
    "label_decimals": (1, 6),
    "label_size": (6, 72),
    "size_map_lines": (0.1, 5.0),
    "size_map_paths": (0.2, 10.0),
    "size_map_points": (1.0, 30.0),
    "size_map_text": (4, 40),
    "map_margin": (0.5, 10.0),
    "map_size": (40, 500),
    "map_size_short": (10, 500),
    "map_tolerance": (0.01, 2.0),
    "map_opacity": (0.05, 1.0),
    "map_steps": (2, 60),
    "map_dpi": (50, 1200),
}
#: Limits of the numbers that can be left out.
_ANY_NUMBER = (-1e6, 1e6)
#: How the molecule itself is shown.
MOLECULE_MODES = {
    "aim": "AIM model",  # small atoms and thin sticks, drawn by this plugin
    "normal": "Normal",  # as the host draws it, here and below
    "translucent": "Translucent",
    "hidden": "Hidden",
}
#: What a 2D map can show.
MAP_QUANTITIES = {"laplacian": "∇²ρ", "rho": "ρ"}
#: Where the colors and contour lines of a map change.
MAP_SCALES = {"powers": "2, 4, 8 × 10ⁿ", "equal": "Equal steps"}
#: The colors of a map: two chosen ones or a color map of matplotlib.
MAP_COLORS = {
    "two": "Two colors",
    **{
        name: name
        for name in (
            "jet", "turbo", "rainbow", "viridis", "plasma", "inferno", "magma",
            "cividis", "hot", "gray", "RdBu", "coolwarm", "seismic", "bwr",
        )
    },
}  # fmt: skip
CHOICES = {
    "map_colors_rho": MAP_COLORS,
    "map_colors_laplacian": MAP_COLORS,
    "map_scale": MAP_SCALES,
    "label_content": LABEL_CONTENTS,
    "molecule": MOLECULE_MODES,
    "map_quantity": MAP_QUANTITIES,
}


#: What a preset of Map Settings holds: how a map looks, not what it shows.
MAP_PRESET_KEYS = [
    key
    for key in DEFAULTS
    if key.startswith(("color_map_", "size_map_", "map_colors_", "map_reverse_"))
] + [
    "map_values",
    "map_colorbar",
    "map_title",
    "map_axes",
    "map_dpi",
    "map_transparent",
]
#: What a preset of Drawing Settings holds, not what the main window chooses.
PRESET_KEYS = [
    key
    for key in DEFAULTS
    if not key.startswith(("show_", "map_"))
    and key not in MAP_PRESET_KEYS
    and key != "molecule"
]
DEFAULT_PRESET = "Default"
_NAME_LENGTH = 40


def preset_name(text):
    """*text* as the name of a preset; empty if it cannot be one."""
    name = " ".join(str(text).split())[:_NAME_LENGTH].strip()
    return "" if name.lower() == DEFAULT_PRESET.lower() else name


def preset_values(values, keys=None):
    """The valid part of *values* that a preset holds; defaults for the rest."""
    clean = sanitize(values)
    return {key: clean[key] for key in keys or PRESET_KEYS}


def sanitize(data):
    """The defaults with the valid entries of *data*; numbers are clamped."""
    out = dict(DEFAULTS)
    if not isinstance(data, dict):
        return out
    for key, default in DEFAULTS.items():
        value = data.get(key)
        if isinstance(default, bool):
            if isinstance(value, bool):
                out[key] = value
        elif key in CHOICES:
            if isinstance(value, str) and value in CHOICES[key]:
                out[key] = value
        elif isinstance(default, str):
            if isinstance(value, str) and re.fullmatch(r"#[0-9a-fA-F]{6}", value):
                out[key] = value.lower()
        elif isinstance(value, (int, float)) and not isinstance(value, bool):
            low, high = LIMITS.get(key, _ANY_NUMBER)
            if key == "map_size_short" and value == 0:
                out[key] = 0
                continue
            value = min(max(value, low), high)  # first, as huge integers are no floats
            if not math.isnan(value):
                out[key] = float(value) if default is None else type(default)(value)
    return out


def _read():
    try:
        with open(SETTINGS_FILE, encoding="utf-8-sig") as handle:
            data = json.load(handle)
    except FileNotFoundError:
        return {}
    except (OSError, ValueError, RecursionError) as exc:
        _LOG.warning("QTAIM Analyzer: ignoring unreadable %s: %s", SETTINGS_FILE, exc)
        return {}
    return data if isinstance(data, dict) else {}


def load_settings():
    return sanitize(_read())


def _presets(saved, keys):
    if not isinstance(saved, dict):
        return {}
    return {
        preset_name(name): preset_values(values, keys)
        for name, values in saved.items()
        if preset_name(name) and isinstance(values, dict)
    }


def load_presets():
    """{name: values} of the presets the user has saved in Drawing Settings."""
    return _presets(_read().get("presets"), PRESET_KEYS)


def load_map_presets():
    """The same for Map Settings.

    Before 0.8.0 both were one; the presets of that time with other than the default
    colors and sizes of a map are taken over.
    """
    data = _read()
    if "map_presets" in data:
        return _presets(data["map_presets"], MAP_PRESET_KEYS)
    old = _presets(data.get("presets"), MAP_PRESET_KEYS)
    default = preset_values({}, MAP_PRESET_KEYS)
    return {name: values for name, values in old.items() if values != default}


def save_settings(settings, presets, map_presets):
    """Write everything, replacing the file only once the new one is complete.

    Returns whether that worked.
    """
    temporary = SETTINGS_FILE + ".tmp"
    try:
        with open(temporary, "w", encoding="utf-8") as handle:
            data = {
                **sanitize(settings),
                "presets": presets,
                "map_presets": map_presets,
            }
            json.dump(data, handle, indent=2)
        os.replace(temporary, SETTINGS_FILE)
    except OSError as exc:
        _LOG.warning("QTAIM Analyzer: saving %s failed: %s", SETTINGS_FILE, exc)
        try:
            os.remove(temporary)
        except OSError:
            pass  # it was never written
        return False
    return True
