"""Atomic basins: electrons, charges, localization and delocalization indices.

From every nucleus rays run outward. Where a ray leaves the basin is found by following
the density uphill from points on it; between nucleus and surface the ray is integrated
by quadrature. The gradient for these searches comes from a uniform grid, the integrated
quantities are evaluated directly. No Qt here; atomic units throughout.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass

import numpy as np

from . import PLUGIN_VERSION
from .topology import _nuclear_maxima

_SPACING = 0.15
_MARGIN = 7.0
_REACH = 9.0  # longest ray
_INNER = 0.3
_CUTS = (0.04, _INNER, 1.2, 3.0)  # the quadrature starts anew at these radii
_MIN_DENSITY = 1e-6  # rays are searched for the surface down to here
_STEP = 0.12  # length of a step uphill
# Closer to a nucleus the gradient is not interpolated (hydrogen, other elements).
_NEAR = (0.8, 1.2)
_COARSE_STEP = 0.25  # where only the interval with the surface is looked for
_MAX_STEPS = 400
_HALVINGS = 7
_TOGETHER = 2000  # points handled by one thread at a time
_ORBITALS = 16  # of a grid plane held in memory at a time
_THREADS = min(4, os.cpu_count() or 1)  # more were slower
_RAYS = 600  # from each maximum
_GAUSSIAN_CUTOFF = 36.0
_MAX_POINTS = 40_000_000


@dataclass
class Basins:
    """Integrated properties; the last axes run over nuclei, then other maxima."""

    electrons: np.ndarray
    charges: np.ndarray
    laplacian: np.ndarray  # its integral; zero for an exact basin
    delocalization: np.ndarray = None  # (basin, basin), None if spins are unknown
    version: str = PLUGIN_VERSION  # that calculated it; empty if unknown

    @property
    def localization(self):
        return None if self.delocalization is None else np.diag(self.delocalization)


def _in_threads(function, items, report=lambda done: None):
    """[function(item) for item in items], calculated side by side.

    NumPy releases the interpreter lock while it calculates. *report* gets the finished
    fraction, in the calling thread. The first error, or the end of the calculation that
    the function raises, is raised here once the calls under way have ended.
    """
    with ThreadPoolExecutor(_THREADS) as pool:
        calls = [pool.submit(function, item) for item in items]
        try:
            out = []
            for call in calls:
                report(len(out) / len(calls))
                out.append(call.result())
            return out
        finally:
            for call in calls:
                call.cancel()


class _Grid:
    """Uniform grid around the molecule with the orbitals in factorized form."""

    def __init__(self, wfn, spacing):
        low, high = wfn.coords.min(axis=0) - _MARGIN, wfn.coords.max(axis=0) + _MARGIN
        self.axes = [np.arange(a, b + spacing, spacing) for a, b in zip(low, high)]
        self.shape = tuple(len(a) for a in self.axes)
        self.spacing = spacing
        if np.prod(self.shape, dtype=float) > _MAX_POINTS:
            raise ValueError("The molecule is too large to integrate its basins.")
        self.wfn = wfn
        self.factors = [
            _factors(x, wfn.coords[wfn.centers, k], wfn.exponents, wfn.powers[:, k])
            for k, x in enumerate(self.axes)
        ]
        centers = wfn.coords[wfn.core_centers]
        zero = np.zeros(len(wfn.core_exponents), dtype=int)
        self.core = [
            _factors(x, centers[:, k], wfn.core_exponents, zero)
            for k, x in enumerate(self.axes)
        ]

    def plane(self, i, orbitals=slice(None)):
        """Orbitals (orbital, y, z) at x number *i* and their first derivatives."""
        (fx, dx), (fy, dy), (fz, dz) = self.factors
        size = np.maximum(np.abs(fx[:, i]), np.abs(dx[:, i]))
        used = np.flatnonzero(size > 1e-12)
        weights = self.wfn.coefficients[orbitals][:, used]
        fy, dy, fz, dz = (f[used] for f in (fy, dy, fz, dz))

        def product(x, y, z):
            # One orbital at a time: together they would take gigabytes.
            return np.stack([(y.T * (c * x[used, i])) @ z for c in weights])

        return [
            product(x, y, z)
            for x, y, z in ((fx, fy, fz), (dx, fy, fz), (fx, dy, fz), (fx, fy, dz))
        ]

    def core_plane(self, i):
        """Core density (y, z) at x number *i* and its first derivatives."""
        (fx, dx), (fy, dy), (fz, dz) = self.core
        c = self.wfn.core_coefficients
        return [
            (y * (c * x[:, i])[:, None]).T @ z
            for x, y, z in ((fx, fy, fz), (dx, fy, fz), (fx, dy, fz), (fx, fy, dz))
        ]


def _factors(x, center, alpha, power):
    """x^l exp(-a x^2) and its derivative, shape (primitive, point)."""
    d = x[None, :] - center[:, None]
    a, n = alpha[:, None], power[:, None]
    gauss = np.where(a * d * d < _GAUSSIAN_CUTOFF, np.exp(-a * d * d), 0.0)
    lower = np.where(n > 0, d ** np.maximum(n - 1, 0), 0.0)
    return d**n * gauss, (n * lower - 2 * a * d ** (n + 1)) * gauss


def _directions(count):
    """Unit vectors spread evenly over the sphere (a Fibonacci lattice)."""
    k = np.arange(count) + 0.5
    z = 1 - 2 * k / count
    turn = np.pi * (1 + np.sqrt(5)) * k
    flat = np.sqrt(1 - z**2)
    return np.stack([flat * np.cos(turn), flat * np.sin(turn), z], axis=1)


class _Field:
    """The density and its gradient, interpolated from the uniform grid."""

    def __init__(self, grid, report, check, maxima=()):
        occ = grid.wfn.occupations
        n = grid.shape[0]
        self.low = np.array([a[0] for a in grid.axes])
        self.shape = np.array(grid.shape)
        self.spacing = grid.spacing
        values = np.empty((*grid.shape, 3), dtype=np.float32)
        rho = np.empty(grid.shape, dtype=np.float32)

        def fill(i):
            total, *slopes = grid.core_plane(i)
            # Not all orbitals at once: for 150 atoms they would take gigabytes.
            for start in range(0, len(occ), _ORBITALS):
                check()
                some = slice(start, start + _ORBITALS)
                phi, *first = grid.plane(i, some)
                weighted = phi * occ[some, None, None]
                total += np.einsum("iyz,iyz->yz", weighted, phi)
                for slope, change in zip(slopes, first):
                    slope += 2 * np.einsum("iyz,iyz->yz", weighted, change)
            rho[i] = total
            values[i] = np.stack(slopes, axis=-1)

        _in_threads(
            fill, range(n), lambda done: report("Calculating the density...", done)
        )
        self.wfn = grid.wfn
        extra = [np.reshape(m, (1, 3)) for m in maxima]
        self.centers = np.vstack([grid.wfn.coords, *extra])
        self.near = np.concatenate(
            [
                np.where(grid.wfn.charges > 1, _NEAR[1], _NEAR[0]),
                np.full(len(extra), _NEAR[0]),
            ]
        )
        # Four neighbours along z, three numbers each, lie together in memory.
        self.runs = np.lib.stride_tricks.sliding_window_view(values.ravel(), 12)
        self.rho = rho.ravel()
        self.strides = np.array([grid.shape[1] * grid.shape[2], grid.shape[2], 1])
        near = np.arange(-1, 3)
        rows = near[:, None] * self.strides[0] + near * self.strides[1]
        self.offsets = rows.ravel() - 1  # where the 16 runs around a point start

    def _inside(self, points):
        at = (points - self.low) / self.spacing
        return at, ((at >= 1.0) & (at < self.shape - 2)).all(axis=1)

    def _cells(self, points):
        at = (points - self.low) / self.spacing
        cell = np.clip(np.floor(at).astype(np.int64), 1, self.shape - 3)
        return at - cell, cell @ self.strides

    def density(self, points):
        """The density at the lower corner of the cell of each point, or exact outside."""
        at, inside = self._inside(points)
        out = np.empty(len(points))
        if inside.any():
            cell = np.clip(np.floor(at[inside]).astype(np.int64), 1, self.shape - 3)
            out[inside] = self.rho[cell @ self.strides]
        if not inside.all():
            out[~inside] = self.wfn.density(points[~inside])
        return out

    def direction(self, points):
        """Unit vectors uphill at *points*.

        Near the nuclei and other maxima the grid is too coarse for the interpolation,
        and outside the grid interior interpolation would extrapolate; there the
        gradient comes from the wavefunction.
        """
        away = np.linalg.norm(points[:, None] - self.centers[None], axis=2)
        near = (away < self.near).any(axis=1)
        _, inside = self._inside(points)
        exact = near | ~inside
        out = np.empty((len(points), 3))
        if exact.any():
            out[exact] = self.wfn.gradient(points[exact])[1]
        if not exact.all():
            out[~exact] = self._interpolated(points[~exact])
        return out / np.maximum(np.linalg.norm(out, axis=1), 1e-30)[:, None]

    def _interpolated(self, points):
        """The gradient by cubic interpolation inside the grid, exact outside."""
        at, inside = self._inside(points)
        out = np.empty((len(points), 3))
        if not inside.all():
            out[~inside] = self.wfn.gradient(points[~inside])[1]
        if not inside.any():
            return out
        cell = np.clip(np.floor(at[inside]).astype(np.int64), 1, self.shape - 3)
        t = (at[inside] - cell).astype(np.float32)
        index = cell @ self.strides
        a, b, c = t + 1, t - 1, t - 2
        w = np.stack(  # Lagrange polynomials for the nodes -1, 0, 1, 2
            [-t * b * c / 6, a * b * c / 2, -a * t * c / 2, a * t * b / 6], axis=2
        )
        weights = (w[:, 0, :, None] * w[:, 1, None, :]).reshape(len(t), 1, 16)
        runs = self.runs[3 * (index[:, None] + self.offsets)]
        along_z = np.matmul(weights, runs).reshape(len(t), 4, 3)
        out[inside] = np.matmul(w[:, 2, None], along_z)[:, 0]
        return out


def _capture_radii(wfn, centers, unit, lacking=None):
    """Radius around each maximum within which the density only falls outward.

    A path uphill that enters such a sphere cannot leave it. No sphere reaches another
    maximum: around a hydrogen without a maximum of its own the density may fall only
    outside of the whole molecule. Where core electrons are
    missing the density first rises to the outermost shell of the file, and the sphere has
    to contain that shell. ValueError if there is no such sphere.
    """
    if lacking is None:
        missing_coords = {tuple(wfn.coords[k]) for k in wfn.missing_cores()}
        lacking = {a for a, c in enumerate(centers) if tuple(c) in missing_coords}
    else:
        lacking = set(lacking)
    radii = np.zeros(len(centers))
    for a, center in enumerate(centers):
        no_core = a in lacking
        others = np.linalg.norm(np.delete(centers, a, axis=0) - center, axis=1)
        nearest_other = others.min(initial=np.inf)
        limit = 0.45 * nearest_other
        if no_core:
            trial = np.arange(0.05, 3.05, 0.05)
            if 0.05 < limit < 3.0:
                trial = np.unique(np.append(trial, limit))
        else:
            trial = np.concatenate(
                [
                    [0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.075],
                    np.arange(0.1, 1.6, 0.1),
                ]
            )
            if 0.002 < limit < 1.5:
                trial = np.unique(np.append(trial, limit))
        points = center + trial[:, None, None] * unit[None]
        rho, grad = wfn.gradient(points.reshape(-1, 3))
        grad = grad.reshape(points.shape)
        falls = (np.einsum("rni,ni->rn", grad, unit) < 0).all(axis=1)
        if no_core:
            falls &= trial < nearest_other
            med = np.median(rho.reshape(len(trial), -1), axis=1)
            in_atom = trial < 0.5 * nearest_other
            if not in_atom.any():
                in_atom = trial < nearest_other
            shell = int(np.where(in_atom, med, -np.inf).argmax())
            falls[:shell] = False
            near_shell = (trial >= trial[shell]) & (trial <= trial[shell] + 0.35)
            if not (falls & near_shell).any():
                raise ValueError(
                    "The file lacks the core electrons of an atom, and without them the "
                    "density does not fall outward around its nucleus. The atoms cannot "
                    "be integrated."
                )
        else:
            falls &= trial <= limit
        first = int(falls.argmax())
        rises = np.flatnonzero(~falls[first:])
        last = first + (rises[0] if len(rises) else len(falls) - first) - 1
        if falls[first]:
            radius = min(max(0.9 * trial[last], trial[first]), limit)
            _, clamped_grad = wfn.gradient(center + radius * unit)
            clamped_falls = (np.einsum("ni,ni->n", clamped_grad, unit) < 0).all()
            if clamped_falls:
                radii[a] = radius
        if no_core and radii[a] < trial[shell]:
            raise ValueError(
                "The file lacks the core electrons of an atom, and without them no "
                "capture sphere outside its valence shell fits before the nearest "
                "neighbour. The atoms cannot be integrated."
            )
    return radii


def _owner(field, points, centers, radii, check, step=_STEP):
    """The maximum to which each point belongs, -1 if its path ends nowhere."""
    x = points.copy()
    owner = np.full(len(x), -1)
    active = np.arange(len(x))
    for _ in range(_MAX_STEPS):
        away = np.linalg.norm(x[active, None] - centers[None], axis=2)
        inside = away < radii
        hit = inside.any(axis=1)
        if hit.any():
            owner[active[hit]] = np.where(inside[hit], away[hit], np.inf).argmin(axis=1)
        active = active[~hit]
        if not len(active):
            break
        check()
        at = x[active]
        # The paths bend more sharply near the maxima and capture spheres.
        nearest = (away[~hit] - radii).min(axis=1)
        length = step * np.clip(nearest / _NEAR[1], 0.08, 1.0)[:, None]
        d1 = field.direction(at)
        middle = at + 0.5 * length * d1
        d2 = field.direction(middle)
        flip = (d1 * d2).sum(axis=1) < 0
        if flip.any():
            avg = d1 + d2
            norm = np.linalg.norm(avg, axis=1, keepdims=True)
            turn = np.where(norm > 1e-4, avg / np.maximum(norm, 1e-30), d1)
            move = np.where(flip[:, None], 0.25 * length * turn, length * d2)
        else:
            move = length * d2
        x[active] = at + move
    return owner


def _surfaces(field, centers, radii, unit, report, check):
    """For each maximum and ray, the radii at which the ray enters or leaves the basin."""
    if not len(centers):
        return []
    text = "Finding the surfaces of the atoms..."

    def search(a):
        """Rays, two radii between which the owner changes, and whether the first is a's."""
        if radii[a] <= 0:
            empty_i = np.zeros(0, dtype=int)
            empty_f = np.zeros(0, dtype=float)
            return empty_i, empty_i, empty_f, empty_f, np.zeros(0, dtype=bool)
        trial = np.concatenate(
            [np.arange(radii[a], 4.0, 0.25), np.arange(4.0, _REACH + 0.1, 0.5)]
        )
        points = centers[a] + trial[:, None, None] * unit[None]
        rho = field.density(points.reshape(-1, 3)).reshape(len(trial), -1)
        dense = rho > _MIN_DENSITY
        mine = np.ones(dense.shape, dtype=bool)
        todo = dense.copy()
        todo[0] = False
        mine[todo] = (
            _owner(field, points[todo], centers, radii, check, _COARSE_STEP) == a
        )
        # Beyond the last dense point nothing changes any more.
        for k in range(1, len(trial)):
            mine[k] = np.where(dense[k], mine[k], mine[k - 1])
        row, ray = np.nonzero(mine[1:] != mine[:-1])
        return np.full(len(ray), a), ray, trial[row], trial[row + 1], mine[row, ray]

    found = _in_threads(
        search, range(len(centers)), lambda done: report(text, 0.5 * done)
    )
    # The intervals of all maxima are halved together, in fewer and larger steps.
    a, ray, low, high, first = (np.concatenate(x) for x in zip(*found))

    def halve(part):
        below, above, own = low[part], high[part], a[part]
        for _ in range(_HALVINGS):
            middle = 0.5 * (below + above)
            at = centers[own] + middle[:, None] * unit[ray[part]]
            same = (_owner(field, at, centers, radii, check) == own) == first[part]
            below = np.where(same, middle, below)
            above = np.where(same, above, middle)
        return 0.5 * (below + above)

    parts = [slice(k, k + _TOGETHER) for k in range(0, len(a), _TOGETHER)]
    ends = _in_threads(halve, parts, lambda done: report(text, 0.5 + 0.5 * done))
    crossings = [[[] for _ in unit] for _ in centers]
    for number, k, r in zip(a, ray, np.concatenate([[], *ends])):
        crossings[number][k].append(r)
    return [[sorted(c) for c in rows] for rows in crossings]


def _ray_nodes(crossings, order):
    """Quadrature nodes, weights and ray numbers for the parts inside the basin."""
    t, w = np.polynomial.legendre.leggauss(order)
    t, w = 0.5 * (t + 1), 0.5 * w
    nodes, weights, rays = [], [], []
    for ray, ends in enumerate(crossings):
        ends = [0.0, *ends]
        if len(ends) % 2:
            ends.append(_REACH)
        for low, high in zip(ends[::2], ends[1::2]):
            cuts = [low, *(c for c in _CUTS if low < c < high), high]
            for k in range(1, len(cuts)):
                p, q = cuts[k - 1], cuts[k]
                r = p + (q - p) * (t**2 if p == 0 else t)
                jacobian = (q - p) * (2 * t if p == 0 else 1.0)
                nodes.append(r)
                weights.append(w * jacobian * r**2)
                rays.append(np.full(order, ray))
    return tuple(np.concatenate(x) for x in (nodes, weights, rays))


def _core_laplacian(wfn, a, points, r):
    """Laplacian of the core density, without that of atom *a* itself close to it.

    There it is too steep for the quadrature; _inner_flux has its integral.
    """
    total = np.zeros(len(points))
    for atom in np.unique(wfn.core_centers):
        mine = wfn.core_centers == atom
        alpha, factor = wfn.core_exponents[mine], wfn.core_coefficients[mine]
        square = ((points - wfn.coords[atom]) ** 2).sum(axis=1)[:, None]
        value = (np.exp(-alpha * square) * (4 * alpha**2 * square - 6 * alpha)) @ factor
        total += np.where(r < _INNER, 0.0, value) if atom == a else value
    return total


def _inner_flux(wfn, center, unit):
    """The integral of the Laplacian within _INNER of *center*, by the divergence theorem.

    The 1s electrons of heavier atoms are too steep there for the quadrature.
    """
    slope = np.einsum("ni,ni->n", wfn.gradient(center + _INNER * unit)[1], unit)
    return 4 * np.pi * _INNER**2 * slope.mean()


def _core_flux(wfn, a):
    """As _inner_flux, but only of the core density of atom *a*."""
    mine = wfn.core_centers == a
    alpha, factor = wfn.core_exponents[mine], wfn.core_coefficients[mine]
    slope = (-2 * alpha * _INNER * np.exp(-alpha * _INNER**2)) @ factor
    return 4 * np.pi * _INNER**2 * slope


def integrate(wfn, maxima=(), rays=_RAYS, order=12, progress=None):
    """The Basins of *wfn*; *maxima* are the positions of its non-nuclear maxima.

    *rays* start at each maximum, and each part of a ray has *order* points.
    """

    def check():
        if wfn.before_chunk is not None:
            wfn.before_chunk()

    def report(text, fraction):
        check()
        if progress is not None:
            progress(text, fraction)

    n_nuclei, n_orb = len(wfn.coords), len(wfn.occupations)
    real_nuclei = wfn.charges > 0
    centers = np.vstack([wfn.coords, *(np.reshape(m, (1, 3)) for m in maxima)])
    real = np.concatenate([real_nuclei, np.ones(len(maxima), dtype=bool)])
    where = np.flatnonzero(real)
    electrons, laplacian = np.zeros(len(centers)), np.zeros(len(centers))
    overlap = np.zeros((len(centers), n_orb, n_orb))
    nuclear = np.zeros(len(centers))
    nuclear[:n_nuclei] = wfn.charges
    cores = wfn.core_coefficients * (np.pi / wfn.core_exponents) ** 1.5
    np.add.at(nuclear, wfn.core_centers, cores)
    if not len(where):
        return Basins(electrons, nuclear - electrons, laplacian, _sharing(wfn, overlap))

    missing = set(wfn.missing_cores())
    if real_nuclei.any():
        shifted = _nuclear_maxima(wfn)
        for row, atom in enumerate(np.flatnonzero(real_nuclei)):
            if atom not in missing:
                centers[atom] = shifted[row]

    extra = [
        centers[a]
        for a in where
        if a >= n_nuclei or not np.allclose(centers[a], wfn.coords[a])
    ]
    field = _Field(_Grid(wfn, _SPACING), report, check, extra)
    lacking = {number for number, atom in enumerate(where) if atom in missing}
    radii = _capture_radii(wfn, centers[where], _directions(128), lacking)

    unit = _directions(rays)
    crossings = _surfaces(field, centers[where], radii, unit, report, check)
    for number, a in enumerate(where):
        text = f"Integrating basin {number + 1} of {len(where)}..."
        report(text, number / len(where))
        if radii[number] <= 0:
            continue
        r, weight, ray = _ray_nodes(crossings[number], order)
        points = centers[a] + r[:, None] * unit[ray]
        weight = weight * 4 * np.pi / rays
        # The usual case, but hydrogen can have its surface closer than that.
        whole = all(not ends or ends[0] > _INNER for ends in crossings[number])
        laplacian[a] += (
            _inner_flux(wfn, centers[a], unit) if whole else _core_flux(wfn, a)
        )

        def share(part, a=a, points=points, r=r, weight=weight, whole=whole):
            density, second, phi = wfn.values(points[part])
            second = second + _core_laplacian(wfn, a, points[part], r[part])
            if whole:
                second = np.where(r[part] < _INNER, 0.0, second)
            w = weight[part]
            return w @ density, w @ second, (phi * w[:, None]).T @ phi

        parts = [slice(k, k + _TOGETHER) for k in range(0, len(points), _TOGETHER)]
        for one, two, three in _in_threads(share, parts):
            electrons[a] += one
            laplacian[a] += two
            overlap[a] += three
    return Basins(electrons, nuclear - electrons, laplacian, _sharing(wfn, overlap))


def _sharing(wfn, overlap):
    """Localization indices on the diagonal, delocalization indices elsewhere."""
    spins = wfn.spin_occupations()
    if spins is None:
        return None
    out = np.zeros((len(overlap), len(overlap)))
    for occupation in spins:
        root = np.sqrt(np.maximum(occupation, 0))
        scaled = overlap * np.sqrt(np.outer(root, root))
        flat = scaled.reshape(len(overlap), -1)
        out += flat @ flat.T
    off = ~np.eye(len(out), dtype=bool)
    out[off] *= 2
    return out
