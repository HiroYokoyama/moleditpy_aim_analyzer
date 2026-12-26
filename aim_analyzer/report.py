"""Text forms of a topology: table rows and CSV. No Qt here."""

from __future__ import annotations

import csv
import io

from .wavefunction import BOHR_TO_ANGSTROM

COLUMNS = [
    "CP", "Atoms", "rho", "Laplacian", "Ellipticity", "G", "V", "H", "|V|/G",
    "Path / A",
]  # fmt: skip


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
