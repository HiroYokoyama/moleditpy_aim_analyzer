"""Text forms of a topology: table rows and CSV. No Qt here."""

from __future__ import annotations

import csv
import io

import numpy as np

from .wavefunction import BOHR_TO_ANGSTROM

COLUMNS = [
    "CP", "Atoms", "rho", "Laplacian", "Ellipticity", "G", "V", "H", "|V|/G",
    "Path / A",
]  # fmt: skip


ATOM_COLUMNS = ["Atom", "Electrons", "Charge", "Localization", "Integral of Laplacian"]
PAIR_COLUMNS = ["Atom 1", "Atom 2", "Delocalization", "Distance / A"]
#: Pairs that share fewer electrons are not listed.
SMALLEST_PAIR = 0.01


def atom_rows(wfn, basins):
    """The cells of the table of atoms."""
    localization = basins.localization
    return [
        [
            atom_label(wfn, a),
            f"{basins.electrons[a]:.4f}",
            f"{basins.charges[a]:+.4f}",
            "" if localization is None else f"{localization[a]:.4f}",
            f"{basins.laplacian[a]:.4f}",
        ]
        for a in range(len(basins.electrons))
    ]


def pair_rows(wfn, topology, basins):
    """The cells of the table of atom pairs, the strongest first."""
    shared = basins.delocalization
    if shared is None:
        return []
    maxima = [p.position for p in topology.of_kind("NCP")]
    at = np.vstack([wfn.coords, *(np.reshape(m, (1, 3)) for m in maxima)])
    pairs = [
        (shared[a, b], a, b)
        for a in range(len(shared))
        for b in range(a + 1, len(shared))
        if shared[a, b] >= SMALLEST_PAIR
    ]
    return [
        [
            atom_label(wfn, a),
            atom_label(wfn, b),
            f"{value:.4f}",
            f"{np.linalg.norm(at[a] - at[b]) * BOHR_TO_ANGSTROM:.4f}",
        ]
        for value, a, b in sorted(pairs, key=lambda pair: -pair[0])
    ]


def basin_summary(basins, expected):
    """How well the basins add up to the *expected* number of electrons."""
    text = (
        f"Atoms: {basins.electrons.sum():.4f} of {expected:.4f} electrons found; "
        "the difference shows the accuracy of the integration."
    )
    if basins.delocalization is None:
        text += " The file does not tell the spins, so electron sharing is not given."
    return text


def table_csv(columns, rows):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(columns)
    writer.writerows(rows)
    return out.getvalue()


def atom_label(wfn, index):
    """Symbol and one-based number, or NNA for a maximum that is not a nucleus."""
    if index >= len(wfn.symbols):
        return f"NNA{index - len(wfn.symbols) + 1}"
    return f"{wfn.symbols[index]}{index + 1}"


def row(wfn, point):
    """The cells of one critical point; quantities that do not apply are empty."""

    def fixed(value, digits=5):
        return "" if value is None else f"{value:.{digits}f}"

    length = point.path_length
    return [
        point.name,
        " - ".join(atom_label(wfn, a) for a in point.atoms),
        fixed(point.rho),
        fixed(point.laplacian),
        fixed(point.ellipticity),
        fixed(point.kinetic),
        fixed(point.potential),
        fixed(point.energy),
        fixed(-point.potential / point.kinetic if point.kinetic > 1e-12 else None, 4),
        fixed(None if length is None else length * BOHR_TO_ANGSTROM, 4),
    ]


def label(point, content, decimals):
    """Text drawn beside a critical point; empty if the quantity does not apply."""
    if content == "name":
        return point.name
    value = getattr(point, "rho" if content == "name_rho" else content)
    if value is None:
        return ""
    text = f"{value:.{decimals}f}"
    return f"{point.name}: {text}" if content == "name_rho" else text


def to_csv(wfn, topology):
    """All critical points as CSV text: positions in angstrom, the rest in a.u."""
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(COLUMNS + ["x / A", "y / A", "z / A"])
    for point in topology.points:
        xyz = [f"{v:.6f}" for v in point.position * BOHR_TO_ANGSTROM]
        writer.writerow(row(wfn, point) + xyz)
    return out.getvalue()


def summary(wfn, topology):
    """Counts of the critical points and whether they satisfy Poincare-Hopf."""
    n, b, r, c = topology.counts
    text = f"{n} nuclear, {b} bond, {r} ring, {c} cage critical points. "
    if topology.complete:
        return text + "Poincaré–Hopf: n − b + r − c = 1, consistent."
    return text + (
        f"Poincaré–Hopf: n − b + r − c = {topology.euler}, not 1: "
        "critical points are missing."
    )
