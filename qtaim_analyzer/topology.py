"""Critical points of the electron density and the bond paths between atoms.

No Qt here. Atomic units throughout.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations

import numpy as np

from . import PLUGIN_VERSION

KINDS = {-3: "NCP", -1: "BCP", 1: "RCP", 3: "CCP"}
KIND_NAMES = {
    "NCP": "Nuclear",
    "BCP": "Bond",
    "RCP": "Ring",
    "CCP": "Cage",
}
#: A maximum this close to a nucleus is the nucleus itself.
_NUCLEUS_RADIUS = 0.1
#: Without a cusp, the maximum of a light atom lies this far from it at most.
_MAXIMUM_SHIFT = 0.3
_SAME_POINT = 0.01
_MIN_DENSITY = 1e-6
_PAIR_RANGE = 12.0
_TRIPLE_RANGE = 7.0
_FINE_GRID = 0.4  # bohr, for the last search
_TOGETHER = 20000


@dataclass
class CriticalPoint:
    """One critical point, with the local properties usually reported for it."""

    kind: str
    position: np.ndarray
    rho: float
    laplacian: float
    eigenvalues: np.ndarray
    kinetic: float  # Lagrangian kinetic energy density G
    name: str = ""  # kind and number, e.g. BCP1
    axis: np.ndarray = None  # direction of the bond path at a bond critical point
    atoms: tuple = ()
    paths: list = field(default_factory=list)

    @property
    def potential(self):
        """Potential energy density V, by the local virial theorem."""
        return 0.25 * self.laplacian - 2 * self.kinetic

    @property
    def energy(self):
        """Total energy density H = G + V."""
        return self.kinetic + self.potential

    @property
    def ellipticity(self):
        """lambda1 / lambda2 - 1, defined for bond critical points only."""
        if self.kind != "BCP":
            return None
        if self.eigenvalues[1] == 0:
            return float("nan")
        return float(self.eigenvalues[0] / self.eigenvalues[1] - 1)

    @property
    def path_length(self):
        """Length of the bond path, or None if it was not followed to two atoms."""
        if len(self.paths) != 2:
            return None
        return float(
            sum(np.linalg.norm(np.diff(p, axis=0), axis=1).sum() for p in self.paths)
        )


@dataclass
class Topology:
    """Critical points of one molecule and whether the set is consistent."""

    points: list
    n_nuclei: int
    version: str = PLUGIN_VERSION  # that calculated it; empty if unknown
    core_laplacian_at_bcp: bool = False
    #: Atoms where the density has no maximum, as their core electrons are not known.
    hollow: tuple = ()

    def of_kind(self, kind):
        return [p for p in self.points if p.kind == kind]

    @property
    def counts(self):
        """Numbers of nuclear (with non-nuclear maxima), bond, ring and cage points."""
        return (
            self.n_nuclei + len(self.of_kind("NCP")),
            *(len(self.of_kind(k)) for k in ("BCP", "RCP", "CCP")),
        )

    @property
    def euler(self):
        """n - b + r - c, which is 1 for a complete set (Poincare-Hopf)."""
        n, b, r, c = self.counts
        return n - b + r - c

    @property
    def complete(self):
        return (
            self.euler == 1
            and not self.hollow
            and (not self.of_kind("CCP") or bool(self.of_kind("RCP")))
        )

    def belongs_to(self, wfn):
        """Whether *wfn* has the densities noted at the points."""
        if not self.points:
            return True
        rho = wfn.density(np.array([p.position for p in self.points]))
        return bool(np.allclose(rho, [p.rho for p in self.points], rtol=1e-3, atol=0))


def _newton(wfn, points, advance, steps=80):
    """Stationary points reached from *points* by damped Newton steps.

    *advance* is told the fraction of the points that is finished.
    """
    x = np.array(points, dtype=float).reshape(-1, 3)
    if not len(x):
        return np.zeros((0, 3))
    total = max(len(x), 1)
    low = wfn.coords.min(axis=0) - 6.0
    high = wfn.coords.max(axis=0) + 6.0
    found = []
    for _ in range(steps):
        advance(1 - len(x) / total)
        if not len(x):
            break
        rho, grad, hess, _ = wfn.derivatives(x)
        values, vectors = np.linalg.eigh(hess)
        safe = np.where(np.abs(values) < 1e-12, 1e-12, values)
        step = -np.einsum(
            "nij,nj->ni", vectors, np.einsum("nji,nj->ni", vectors, grad) / safe
        )
        length = np.linalg.norm(step, axis=1)
        done = length < 1e-7
        x = x + step * np.minimum(1.0, 0.25 / np.maximum(length, 1e-30))[:, None]
        found.append(x[done & (rho > _MIN_DENSITY)])
        inside = ((x > low) & (x < high)).all(axis=1)
        x = x[~done & inside & (rho > _MIN_DENSITY * 1e-2)]
    return np.concatenate(found) if found else np.zeros((0, 3))


def _nuclear_maxima(wfn):
    """The density maximum that belongs to each nucleus, ghost atoms left out.

    Gaussian functions have no cusp: in small basis sets the maximum of a hydrogen atom
    is up to 0.2 bohr away from the nucleus, towards the bond. The nucleus itself stands
    in where the density has no maximum near it.
    """
    nuclei = wfn.coords[wfn.charges > 0]
    if not len(nuclei):
        return np.zeros((0, 3))
    x = nuclei.copy()
    done = np.zeros(len(x), dtype=bool)
    for _ in range(60):
        _, grad, hess, _ = wfn.derivatives(x)
        values, vectors = np.linalg.eigh(hess)
        inner = np.einsum("nji,nj->ni", vectors, grad)
        # Uphill in every direction, also where the density is not concave yet.
        step = np.einsum(
            "nij,nj->ni", vectors, inner / np.maximum(np.abs(values), 1e-12)
        )
        length = np.linalg.norm(step, axis=1)
        done = (length < 1e-6) & (values < 0).all(axis=1)
        x = x + step * np.minimum(1.0, 0.05 / np.maximum(length, 1e-30))[:, None]
        if done.all():
            break
    near = np.linalg.norm(x - nuclei, axis=1) < _MAXIMUM_SHIFT
    return np.where((done & near)[:, None], x, nuclei)


def _directions(count):
    """Unit vectors spread evenly over the sphere (a Fibonacci lattice)."""
    k = np.arange(count) + 0.5
    z = 1 - 2 * k / count
    turn = np.pi * (1 + np.sqrt(5)) * k
    flat = np.sqrt(1 - z**2)
    return np.stack([flat * np.cos(turn), flat * np.sin(turn), z], axis=1)


def _ecp_radii(wfn):
    """Exclusion and bond-path capture radii for real nuclei (bohr).

    Without core electrons in the file, an ECP atom has a density hole or valence shell
    around its nucleus; stationary points inside that shell are artifacts, and bond paths
    end at the outer falling sphere when one exists. Where none does, the capture radius
    is zero; the numbers of these atoms are the third result.
    """
    real = np.flatnonzero(wfn.charges > 0)
    exclude = np.zeros(len(real))
    capture = np.zeros(len(real))
    missing = set(wfn.missing_cores())
    hollow = []
    if not missing:
        return exclude, capture, ()
    unit = _directions(64)
    trial = np.arange(0.05, 3.05, 0.05)
    coords = wfn.coords[real]
    for row, atom in enumerate(real):
        if atom not in missing:
            continue
        center = wfn.coords[atom]
        points = center + trial[:, None, None] * unit[None]
        rho, grad = wfn.gradient(points.reshape(-1, 3))
        grad = grad.reshape(points.shape)
        falls = (np.einsum("rni,ni->rn", grad, unit) < 0).all(axis=1)
        others = np.linalg.norm(np.delete(coords, row, axis=0) - center, axis=1)
        nearest_other = others.min(initial=np.inf)
        falls &= trial < nearest_other
        med = np.median(rho.reshape(len(trial), -1), axis=1)
        in_atom = trial < 0.5 * nearest_other
        if not in_atom.any():
            in_atom = trial < nearest_other
        shell = int(np.where(in_atom, med, -np.inf).argmax())
        # The orbitals of some potentials, those of Gd for one, have a peak at the nucleus
        # that is higher than the shell around it: take the outermost clear maximum.
        for k in range(shell + 2, int(in_atom.sum()) - 1):
            peak = med[k] > med[k - 1] and med[k] >= med[k + 1]
            if peak and med[k] > 1.2 * med[shell:k].min():
                shell = k
        falls[:shell] = False
        if falls[shell : shell + 5].any():
            first = shell + int(falls[shell:].argmax())
            exclude[row] = max(_NUCLEUS_RADIUS, float(trial[first]))
            cap_idx = (
                first + 1 if first + 1 < len(trial) and falls[first + 1] else first
            )
            capture[row] = max(_NUCLEUS_RADIUS, float(trial[cap_idx]))
        else:
            exclude[row] = max(_NUCLEUS_RADIUS, 1.05 * float(trial[shell]))
            hollow.append(int(atom))
    return exclude, capture, tuple(hollow)


def _merge(wfn, maxima, known, new, exclude=None):
    """*known* with the points of *new* that are neither in it nor belong to a nucleus."""
    points = list(known)
    if not len(new):
        return points
    real = wfn.coords[wfn.charges > 0]
    if len(real):
        if exclude is not None and (exclude > 0).any():
            ecp_dist = np.linalg.norm(new[:, None] - real[None], axis=2)
            new = new[~(ecp_dist < exclude[None]).any(axis=1)]
            if not len(new):
                return points
        nuclei = np.vstack([real, maxima])
        near_mask = (
            np.linalg.norm(new[:, None] - nuclei[None], axis=2) < _NUCLEUS_RADIUS
        ).any(axis=1)
    else:
        near_mask = np.zeros(len(new), dtype=bool)
    is_max = np.zeros(len(new), dtype=bool)
    if near_mask.any():
        _, _, hess, _ = wfn.derivatives(new[near_mask])
        vals = np.linalg.eigvalsh(hess)
        # Only (3,-3) maxima belong to a nucleus; keep BCP/RCP/CCP even near a shifted H maximum.
        is_max[near_mask] = (vals < 0).all(axis=1)
    for x, nuclear_max in zip(new, is_max):
        if nuclear_max:
            continue
        if points and np.linalg.norm(np.array(points) - x, axis=1).min() < _SAME_POINT:
            continue
        points.append(x)
    return points


def _atom_seeds(coords):
    """Points on the lines between atoms and the centres of atom triples."""
    n = len(coords)
    dist = np.linalg.norm(coords[:, None] - coords[None], axis=2)
    seeds = [
        coords[i] + t * (coords[j] - coords[i])
        for i, j in combinations(range(n), 2)
        if dist[i, j] < _PAIR_RANGE
        for t in ((0.25, 0.5, 0.75) if dist[i, j] < _TRIPLE_RANGE else (0.5,))
    ]
    near = [
        np.flatnonzero((dist[i] < _TRIPLE_RANGE) & (np.arange(n) > i)) for i in range(n)
    ]
    seeds += [
        (coords[i] + coords[j] + coords[k]) / 3
        for i in range(n)
        for j, k in combinations(near[i], 2)
        if dist[j, k] < _TRIPLE_RANGE
    ]
    return np.array(seeds).reshape(-1, 3)


def _ghost_seeds(wfn, radii=(0.02, 0.1, 0.3), count=20):
    """Points at the ghost atoms and close around them.

    Their basis functions can give the density a maximum there that is as sharp as a
    core, or a dimple with points around it. The other seeds may be too far away.
    """
    real = wfn.coords[wfn.charges > 0]
    seeds = []
    for ghost in wfn.coords[wfn.charges <= 0]:
        lines = real - ghost
        away = np.linalg.norm(lines, axis=1)
        order = [k for k in np.argsort(away)[:3] if away[k] > _SAME_POINT]
        lines = lines[order] / away[order, None]
        unit = np.vstack([_directions(count), lines, -lines])
        seeds += [ghost[None], *(ghost + r * unit for r in radii)]
    return np.vstack(seeds) if seeds else np.zeros((0, 3))


def _grid_seeds(coords, spacing=0.8, margin=2.0):
    """A regular grid over the molecule, for what the atom seeds missed."""
    if not len(coords):
        return np.zeros((0, 3))
    low, high = coords.min(axis=0) - margin, coords.max(axis=0) + margin
    axes = [np.arange(a, b + spacing, spacing) for a, b in zip(low, high)]
    grid = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    nearest = np.min([np.linalg.norm(grid - c, axis=1) for c in coords], axis=0)
    return grid[(nearest < 5.0) & (nearest > 0.5)]


def _near_stationary(wfn, points, reach):
    """Those of *points* whose first Newton step is not longer than *reach*.

    One evaluation each leaves few points of a fine grid for the full search.
    """
    kept = []
    for start in range(0, len(points), _TOGETHER):
        part = points[start : start + _TOGETHER]
        rho, grad, hess, _ = wfn.derivatives(part)
        values, vectors = np.linalg.eigh(hess)
        along = np.einsum("nji,nj->ni", vectors, grad)
        step = along / np.maximum(np.abs(values), 1e-12)
        short = np.linalg.norm(step, axis=1) <= reach
        kept.append(part[short & (rho > _MIN_DENSITY)])
    return np.concatenate(kept) if kept else np.zeros((0, 3))


def _classify(wfn, positions):
    points = []
    if not len(positions):
        return points
    rho, _, hess, kinetic = wfn.derivatives(np.array(positions))
    values, vectors = np.linalg.eigh(hess)
    for x, r, val, vec, g in zip(positions, rho, values, vectors, kinetic):
        if np.abs(val).min() < 1e-8:
            continue  # degenerate: not a point of rank three
        kind = KINDS[int(np.sign(val).sum())]
        axis = vec[:, 2] if kind == "BCP" else None
        points.append(
            CriticalPoint(kind, x, float(r), float(val.sum()), val, float(g), axis=axis)
        )
    return points


def _trace(
    wfn, starts, attractors, ends_at, advance, capture=None, step=0.04, limit=1500
):
    """Follow the density uphill from *starts*; (path, attractor index or None) each.

    A path ends near an attractor or its point of *ends_at*, which completes it. One
    that comes from the far side of a hydrogen atom passes the nucleus first.
    """
    x = np.array(starts, dtype=float)
    paths = [[p.copy()] for p in x]
    ends = [None] * len(x)
    active = np.arange(len(x))
    reach = (
        np.full(len(attractors), 2 * step)
        if capture is None
        else np.maximum(capture, 2 * step)
    )

    def direction(at):
        grad = wfn.gradient(at)[1]
        return grad / np.maximum(np.linalg.norm(grad, axis=1), 1e-30)[:, None]

    def distances(at):
        return np.minimum(
            np.linalg.norm(at[:, None] - attractors[None], axis=2),
            np.linalg.norm(at[:, None] - ends_at[None], axis=2),
        )

    prev_dist = distances(x)
    step_floor = 1e-4 if capture is None else np.where(capture[None, :] > 0, 2e-3, 1e-4)
    for _ in range(limit):
        advance(1 - len(active) / len(x))
        if not len(active):
            break
        at = x[active]
        prev = prev_dist[active]
        gap = prev if capture is None else np.maximum(0.0, prev - capture[None, :])
        h = np.minimum(step, np.maximum(0.25 * gap, step_floor).min(axis=1))[:, None]
        k1 = direction(at)
        k2 = direction(at + 0.5 * h * k1)
        k3 = direction(at + 0.5 * h * k2)
        k4 = direction(at + h * k3)
        at = at + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        x[active] = at
        dist = distances(at)
        prev_dist[active] = dist
        inside = (dist < reach[None, :]) & (dist < prev)
        hit = inside.any(axis=1)
        for row, index in enumerate(active):
            paths[index].append(at[row].copy())
            if hit[row]:
                ends[index] = int(np.where(inside[row], dist[row], np.inf).argmin())
                paths[index].append(ends_at[ends[index]].copy())
        active = active[~hit]
    return [(np.array(p), e) for p, e in zip(paths, ends)]


def _bond_paths(wfn, nuclear, points, advance, capture=None):
    bonds = [p for p in points if p.kind == "BCP"]
    if not bonds:
        return
    maxima = [p.position for p in points if p.kind == "NCP"]
    # Ghost atoms attract nothing; the numbers of the others stay as in the file.
    real = np.flatnonzero(wfn.charges > 0)
    numbers = [*real, *range(len(wfn.coords), len(wfn.coords) + len(maxima))]
    others = [m[None] for m in maxima]
    attractors = np.vstack([nuclear, *others])
    if not len(attractors):
        return
    ends_at = np.vstack([wfn.coords[real], *others])
    radii = (
        None if capture is None else np.concatenate([capture, np.zeros(len(maxima))])
    )
    starts = []
    for b in bonds:
        dist = np.minimum(
            np.linalg.norm(b.position - attractors, axis=1),
            np.linalg.norm(b.position - ends_at, axis=1),
        )
        if radii is not None:
            dist = np.maximum(0.0, dist - radii)
        offset = max(1e-5, min(0.02, 0.25 * float(dist.min())))
        for s in (-1, 1):
            starts.append(b.position + s * offset * b.axis)
    traced = _trace(wfn, starts, attractors, ends_at, advance, radii)
    for bond, first, second in zip(bonds, traced[::2], traced[1::2]):
        halves = [
            (np.vstack([bond.position, path]), end) for path, end in (first, second)
        ]
        if any(end is None for _, end in halves) or halves[0][1] == halves[1][1]:
            continue
        halves.sort(key=lambda half: half[1])
        bond.paths = [path for path, _ in halves]
        bond.atoms = tuple(int(numbers[end]) for _, end in halves)


def _core_laplacian_at_bcp(wfn, points):
    """Whether EDF core density contributes significantly to ∇²ρ at any BCP."""
    if not len(wfn.core_centers):
        return False
    bonds = [p for p in points if p.kind == "BCP"]
    if not bonds:
        return False
    _, _, core_hess = wfn.core_derivatives(np.array([p.position for p in bonds]))
    core_lap = np.trace(core_hess, axis1=1, axis2=2)
    for point, cl in zip(bonds, core_lap):
        scale = max(abs(point.laplacian), abs(point.laplacian - cl), 1e-12)
        if abs(cl) > 0.01 * scale:
            return True
    return False


def analyze(wfn, progress=None):
    """Find the critical points and bond paths of *wfn*.

    *progress* gets the name of the stage and the finished fraction of that stage.
    """

    def stage(text):
        def advance(fraction):
            if progress is not None:
                progress(text, fraction)

        advance(0.0)
        return advance

    real = wfn.charges > 0  # ghost atoms are no maxima
    n_nuclei = int(real.sum())
    advance = stage("Searching between the atoms...")
    nuclear = _nuclear_maxima(wfn)
    exclude, capture, hollow = _ecp_radii(wfn)
    seeds = np.vstack([_atom_seeds(wfn.coords), _ghost_seeds(wfn)])
    positions = _merge(wfn, nuclear, [], _newton(wfn, seeds, advance), exclude)
    points = _classify(wfn, positions)
    rings = [p.position for p in points if p.kind == "RCP"]
    if len(rings) > 1:
        advance = stage("Searching between the rings...")
        seeds = [(a + b) / 2 for a, b in combinations(rings, 2)] + [
            np.mean(rings, axis=0)
        ]
        positions = _merge(
            wfn, nuclear, positions, _newton(wfn, seeds, advance), exclude
        )
        points = _classify(wfn, positions)
    if not Topology(points, n_nuclei).complete:
        advance = stage("Searching on a grid...")
        # The grid leaves out the surroundings of the atoms, ghost atoms included.
        close = _ghost_seeds(wfn, (0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5), 60)
        seeds = np.vstack([_grid_seeds(wfn.coords), close])
        found = _newton(wfn, seeds, advance)
        positions = _merge(wfn, nuclear, positions, found, exclude)
        points = _classify(wfn, positions)
    if not Topology(points, n_nuclei).complete:
        advance = stage("Searching on a finer grid...")
        seeds = _near_stationary(wfn, _grid_seeds(wfn.coords, _FINE_GRID), _FINE_GRID)
        found = _newton(wfn, seeds, advance)
        positions = _merge(wfn, nuclear, positions, found, exclude)
        points = _classify(wfn, positions)
    points.sort(key=lambda p: -p.rho)  # numbers the maxima as in the final order
    _bond_paths(wfn, nuclear, points, stage("Following the bond paths..."), capture)
    order = list(KIND_NAMES)
    points.sort(key=lambda p: (order.index(p.kind), p.atoms or (10**9,), -p.rho))
    numbers = dict.fromkeys(KIND_NAMES, 0)
    for point in points:
        numbers[point.kind] += 1
        prefix = "NNA" if point.kind == "NCP" else point.kind
        point.name = f"{prefix}{numbers[point.kind]}"
    return Topology(
        points,
        n_nuclei,
        core_laplacian_at_bcp=_core_laplacian_at_bcp(wfn, points),
        hollow=hollow,
    )
