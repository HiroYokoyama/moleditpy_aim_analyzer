"""Results as plain data for the project file, and back. No Qt here."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

import numpy as np

from .basins import Basins
from .topology import CriticalPoint, Topology

FORMAT = 1
_KINDS = ("BCP", "RCP", "CCP", "NCP")


@dataclass
class SavedMolecule:
    """What the window needs of a Wavefunction to show saved results."""

    symbols: list
    coords: np.ndarray  # bohr
    electrons: float
    cores: list = field(default_factory=list)
    all_electrons: float = 0.0
    charges: np.ndarray | None = None
    stated_electrons: float | None = None  # by the file, if it does

    def missing_cores(self):
        return self.cores


def stated_electrons(wfn):
    """Number of electrons that the file itself states, or None."""
    if isinstance(wfn, SavedMolecule):
        return wfn.stated_electrons
    if wfn.alpha_electrons is None or wfn.beta_electrons is None:
        return None
    return wfn.alpha_electrons + wfn.beta_electrons


def pack(wfn, topology, basins=None):
    """The results in types that JSON knows."""
    data = {
        "format": FORMAT,
        "version": topology.version,
        "symbols": list(wfn.symbols),
        "coords": np.round(wfn.coords, 8).tolist(),
        "electrons": float(wfn.electrons),
        "all_electrons": float(wfn.all_electrons),
        "missing_cores": [int(k) for k in wfn.missing_cores()],
        "n_nuclei": int(topology.n_nuclei),
        "points": [
            {
                "kind": p.kind,
                "name": p.name,
                "position": np.asarray(p.position).tolist(),
                "rho": float(p.rho),
                "laplacian": float(p.laplacian),
                "eigenvalues": np.asarray(p.eigenvalues).tolist(),
                "kinetic": float(p.kinetic),
                "atoms": [int(a) for a in p.atoms],
                "paths": [np.round(path, 5).tolist() for path in p.paths],
            }
            for p in topology.points
        ],
    }
    charges = getattr(wfn, "charges", None)
    if charges is not None:
        data["charges"] = np.round(charges, 8).tolist()
    stated = stated_electrons(wfn)
    if stated is not None:
        data["stated_electrons"] = float(stated)
    if getattr(topology, "core_laplacian_at_bcp", False):
        data["core_laplacian_at_bcp"] = True
    if topology.hollow:
        data["hollow"] = [int(k) for k in topology.hollow]
    if basins is not None:
        shared = basins.delocalization
        data["basins"] = {
            "version": basins.version,
            "electrons": np.round(basins.electrons, 8).tolist(),
            "charges": np.round(basins.charges, 8).tolist(),
            "laplacian": np.round(basins.laplacian, 8).tolist(),
            "delocalization": None if shared is None else np.round(shared, 6).tolist(),
        }
    return data


def _numbers(value, *shape):
    """*value* as an array of finite numbers; None in *shape* allows any length."""
    array = np.array(value, dtype=float)
    fits = array.ndim == len(shape) and all(
        want is None or have == want for have, want in zip(array.shape, shape)
    )
    if not fits or not np.isfinite(array).all():
        raise ValueError("unexpected numbers")
    return array


def _version(value):
    """The version of the plugin noted with results; those before 0.6.0 have none."""
    known = isinstance(value, str) and re.fullmatch(r"\d+(\.\d+){1,3}", value)
    return value if known else ""


def unpack(data):
    """(SavedMolecule, Topology, Basins or None); ValueError if damaged."""
    try:
        fmt = data["format"]
        if isinstance(fmt, bool) or fmt != FORMAT:
            raise ValueError(f"unknown format {fmt!r}")
        symbols = [str(s) for s in data["symbols"]]
        coords = _numbers(data["coords"], len(symbols), 3)
        raw_charges = data.get("charges")
        charges = None if raw_charges is None else _numbers(raw_charges, len(symbols))
        cores = [int(k) for k in data["missing_cores"]]
        if not symbols or any(not 0 <= k < len(symbols) for k in cores):
            raise ValueError("unexpected atoms")
        raw_n = data.get("n_nuclei", len(symbols))  # without the ghost atoms
        if isinstance(raw_n, bool):
            raise TypeError("unexpected atoms")
        n_nuclei = int(raw_n)
        if not 0 <= n_nuclei <= len(symbols):
            raise ValueError("unexpected atoms")
        core_lap = data.get("core_laplacian_at_bcp", False)
        if not isinstance(core_lap, bool):
            raise TypeError("unexpected core_laplacian_at_bcp")
        hollow = tuple(int(k) for k in data.get("hollow", ()))
        if any(not 0 <= k < len(symbols) for k in hollow):
            raise ValueError("unexpected atoms")
        points = []
        for item in data["points"]:
            if item["kind"] not in _KINDS:
                raise ValueError(f"unknown kind {item['kind']!r}")
            points.append(
                CriticalPoint(
                    kind=item["kind"],
                    name=str(item["name"]),
                    position=_numbers(item["position"], 3),
                    rho=float(_numbers(item["rho"])),
                    laplacian=float(_numbers(item["laplacian"])),
                    eigenvalues=_numbers(item["eigenvalues"], 3),
                    kinetic=float(_numbers(item["kinetic"])),
                    atoms=tuple(int(a) for a in item["atoms"]),
                    paths=[_numbers(path, None, 3) for path in item["paths"]],
                )
            )
        count = len(symbols) + sum(p.kind == "NCP" for p in points)
        if any(not 0 <= a < count for p in points for a in p.atoms):
            raise ValueError("unexpected atoms")
        electrons = float(_numbers(data["electrons"]))
        everything = float(_numbers(data.get("all_electrons", electrons)))
        stated = data.get("stated_electrons")
        stated = None if stated is None else float(_numbers(stated))
        basins = None
        if data.get("basins") is not None:
            saved = data["basins"]
            shared = saved["delocalization"]
            basins = Basins(
                *(
                    _numbers(saved[k], count)
                    for k in ("electrons", "charges", "laplacian")
                ),
                None if shared is None else _numbers(shared, count, count),
                version=_version(saved.get("version")),
            )
    except (KeyError, TypeError, AttributeError, OverflowError) as exc:
        raise ValueError(f"damaged results: {exc}") from exc
    return (
        SavedMolecule(symbols, coords, electrons, cores, everything, charges, stated),
        Topology(points, n_nuclei, _version(data.get("version")), core_lap, hollow),
        basins,
    )
