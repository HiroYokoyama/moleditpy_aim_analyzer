"""The density and its Laplacian on a plane through a molecule. No Qt here.

Atomic units throughout, as in the other modules.
"""

from __future__ import annotations

import csv
import io
from dataclasses import dataclass
from itertools import combinations

import numpy as np

from .wavefunction import BOHR_TO_ANGSTROM

#: Atoms this close to the plane are kept inside the map.
_IN_PLANE = 1.0
#: Sine of the angle below which three atoms count as lying on a line.
_COLLINEAR = 0.02
_BATCH = 2000


@dataclass
class Plane:
    """A point of the plane and its two directions, all of unit length."""

    origin: np.ndarray
    axis1: np.ndarray
    axis2: np.ndarray
    arbitrary: bool = False  # the atoms lie on a line and do not fix the plane

    @property
    def normal(self):
        return np.cross(self.axis1, self.axis2)

    def project(self, points):
        """In-plane coordinates and signed height of *points*, shape (N, 3)."""
        frame = np.stack([self.axis1, self.axis2, self.normal])
        return (np.asarray(points, dtype=float).reshape(-1, 3) - self.origin) @ frame.T


@dataclass
class Section:
    """Values on the grid *a1* x *a2* of a plane; the arrays are [row a2, column a1]."""

    plane: Plane
    a1: np.ndarray
    a2: np.ndarray
    rho: np.ndarray
    laplacian: np.ndarray

    @property
    def points(self):
        """Positions of the grid points, shape (len(a2), len(a1), 3)."""
        return grid_points(self.plane, self.a1, self.a2)

    def values(self, quantity):
        return self.rho if quantity == "rho" else self.laplacian


def grid_points(plane, a1, a2):
    return (
        plane.origin + a1[None, :, None] * plane.axis1 + a2[:, None, None] * plane.axis2
    )


def _sine(a, b, c):
    """Sine of the angle at *a*; 0 if two of the points coincide."""
    u, v = b - a, c - a
    size = np.linalg.norm(u) * np.linalg.norm(v)
    return float(np.linalg.norm(np.cross(u, v)) / size) if size > 1e-12 else 0.0


def plane_through(a, b, c, offset=0.0):
    """The plane through three atoms, moved by *offset* along its normal.

    The first direction runs from *a* to *b*. If the atoms lie on a line, a plane that
    contains the line is chosen and marked as arbitrary.
    """
    a, b, c = (np.asarray(x, dtype=float) for x in (a, b, c))
    first = next((d for d in (b - a, c - a) if np.linalg.norm(d) > 1e-6), None)
    axis1 = np.eye(3)[0] if first is None else first / np.linalg.norm(first)
    arbitrary = _sine(a, b, c) < _COLLINEAR
    second = np.eye(3)[int(np.abs(axis1).argmin())] if arbitrary else c - a
    axis2 = second - (second @ axis1) * axis1
    axis2 /= np.linalg.norm(axis2)
    plane = Plane(a, axis1, axis2, arbitrary)
    plane.origin = a + offset * plane.normal
    return plane


def atoms_for_point(coords, point):
    """Three atoms whose plane holds the critical point as well as possible."""
    away = np.linalg.norm(coords - point.position, axis=1)
    fixed = [a for a in point.atoms if a < len(coords)]
    near = [int(k) for k in np.argsort(away, kind="stable")[:8]]
    pool = fixed + [k for k in near if k not in fixed]
    best = None
    for triple in combinations(pool, 3):
        if not set(fixed) <= set(triple):
            continue
        a, b, c = coords[list(triple)]
        if _sine(a, b, c) < _COLLINEAR:
            continue
        height = abs(plane_through(a, b, c).project(point.position)[0, 2])
        key = (round(height, 1), float(away[list(triple)].sum()))
        if best is None or key < best[0]:
            best = (key, triple)
    return _padded(best[1] if best else pool)


def default_atoms(coords, charges):
    """The first three atoms that fix a plane, heavy atoms before hydrogen."""
    order = [int(k) for k in np.argsort(np.asarray(charges) <= 1, kind="stable")]
    for triple in combinations(order[:12], 3):
        if _sine(*coords[list(triple)]) >= _COLLINEAR:
            return triple
    return _padded(order)


def _padded(atoms):
    """Three indices, the last one repeated in molecules with fewer atoms."""
    atoms = list(atoms[:3])
    return tuple(atoms + atoms[-1:] * (3 - len(atoms)))


def automatic_limits(coords, plane, chosen, margin):
    """The automatic low and high limits along both directions of *plane*."""
    flat = plane.project(coords)
    inside = np.abs(flat[:, 2]) < _IN_PLANE
    inside[list(chosen)] = True
    return (
        flat[inside, :2].min(axis=0) - margin,
        flat[inside, :2].max(axis=0) + margin,
    )


def axes(coords, plane, chosen, margin, size, short=0, window=(None,) * 4):
    """The grid positions along both directions of the map.

    *size* is the number of grid points along the longer side, *short* along the other
    one. Without *short* the points of the shorter side are at most as far apart as those
    of the longer one. Both sides end exactly at the limits of the map. *window*
    can replace these limits: low and high along the first and second direction.
    """
    low, high = automatic_limits(coords, plane, chosen, margin)
    low = np.array([a if x is None else x for a, x in zip(low, window[::2])])
    high = np.array([b if x is None else x for b, x in zip(high, window[1::2])])
    if (high <= low).any():
        raise ValueError("The range of the map is empty.")
    spacing = float((high - low).max()) / (size - 1)
    out = [
        np.linspace(a, b, int(np.ceil((b - a) / spacing - 1e-9)) + 1)
        for a, b in zip(low, high)
    ]
    if short:
        k = int((high - low).argmin()) if np.ptp(high - low) > 1e-9 else 1
        out[k] = np.linspace(low[k], high[k], short)
    return tuple(out)


def compute(
    wfn, plane, chosen, margin, size, progress=None, short=0, window=(None,) * 4
):
    """Evaluate *wfn* on *plane*, around the *chosen* atoms and others close to it.

    *size* and *short* are the numbers of grid points and *window* the limits, see `axes`.
    """
    a1, a2 = axes(wfn.coords, plane, chosen, margin, size, short, window)
    points = grid_points(plane, a1, a2).reshape(-1, 3)
    rho, laplacian = np.empty(len(points)), np.empty(len(points))
    for k in range(0, len(points), _BATCH):
        if progress is not None:
            progress("Calculating the map...", k / len(points))
        part = slice(k, k + _BATCH)
        rho[part], _, hessian, _ = wfn.derivatives(points[part])
        laplacian[part] = np.trace(hessian, axis1=1, axis2=2)
    shape = (len(a2), len(a1))
    return Section(plane, a1, a2, rho.reshape(shape), laplacian.reshape(shape))


def value_range(quantity, scale="powers", low=None, high=None):
    """The lowest and highest level; those that are None are chosen here."""
    automatic = {
        ("rho", "powers"): (0.001, 80.0),
        ("rho", "equal"): (0.0, 0.4),
        ("laplacian", "powers"): (-80.0, 80.0),
        ("laplacian", "equal"): (-1.0, 1.0),
    }[quantity, scale]
    return tuple(a if x is None else x for a, x in zip(automatic, (low, high)))


def levels(quantity, scale="powers", low=None, high=None, steps=20):
    """Where the colors and contour lines change, in ascending order.

    "powers" are the usual contour values of QTAIM maps: 2, 4, 8 times powers of ten.
    "equal" divides the range from *low* to *high* into *steps*.
    """
    low, high = value_range(quantity, scale, low, high)
    if low >= high or (quantity == "rho" and high <= 0):
        raise ValueError("The range of the values is empty.")
    if scale == "equal":
        out = np.linspace(low, high, steps + 1)
        out[np.abs(out) < 1e-9 * (high - low)] = 0.0
        return out
    # Powers of ten never reach zero, so there is a smallest value.
    least = min(0.002, max(abs(low), abs(high)) / 1000)
    if quantity == "rho":
        least = low if low > 0 else min(0.001, high / 1000)
    up = np.array([m * 10.0**e for e in range(-12, 7) for m in (2, 4, 8)])
    up = up[up > least * (1 - 1e-9)]
    if quantity == "rho":
        out = np.concatenate([[least], up[up > least * (1 + 1e-9)]])
    else:
        out = np.concatenate([-up[::-1], [0.0], up])
    room = 1e-9 * max(abs(low), abs(high))
    out = out[(out >= low - room) & (out <= high + room)]
    return out if len(out) > 1 else np.array([low, high])


def to_csv(section):
    """One line per grid point: in-plane and Cartesian position, both quantities."""
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        ["u / A", "v / A", "x / A", "y / A", "z / A", "rho / a.u.", "Laplacian / a.u."]
    )
    points = section.points * BOHR_TO_ANGSTROM
    for j, v in enumerate(section.a2 * BOHR_TO_ANGSTROM):
        for i, u in enumerate(section.a1 * BOHR_TO_ANGSTROM):
            writer.writerow(
                [f"{x:.5f}" for x in (u, v, *points[j, i])]
                + [f"{section.rho[j, i]:.8e}", f"{section.laplacian[j, i]:.8e}"]
            )
    return out.getvalue()
