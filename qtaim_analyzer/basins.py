"""Atomic basins: electrons, charges, localization and delocalization indices.

From every nucleus rays run outward. Where a ray leaves the basin is found by following
the density uphill from points on it; between nucleus and surface the ray is integrated
by quadrature. The gradient for these searches comes from a uniform grid, the integrated
quantities are evaluated directly. No Qt here; atomic units throughout.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import pairwise

import numpy as np

_SPACING = 0.15
_MARGIN = 7.0
_REACH = 9.0  # longest ray
_CUTS = (0.04, 0.3, 1.2, 3.0)  # the quadrature starts anew at these radii
_MIN_DENSITY = 1e-6  # rays are searched for the surface down to here
_STEP = 0.12  # length of a step uphill
_COARSE_STEP = 0.25  # where only the interval with the surface is looked for
_MAX_STEPS = 400
_HALVINGS = 7
_CELLS = 4  # cells of directions from pole to pole, twice as many around
_TOLERANCE = 5e-4  # electrons, for each cell of directions
_MAX_SPLITS = 5
_GAUSSIAN_CUTOFF = 36.0
_MAX_POINTS = 40_000_000


@dataclass
class Basins:
    """Integrated properties; the last axes run over nuclei, then other maxima."""

    electrons: np.ndarray
    charges: np.ndarray
    laplacian: np.ndarray  # integral for the orbitals; zero for an exact basin
    delocalization: np.ndarray = None  # (basin, basin), None if spins are unknown

    @property
    def localization(self):
        return None if self.delocalization is None else np.diag(self.delocalization)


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

    def plane(self, i):
        """Orbitals (orbital, y, z) at x number *i* and their first derivatives."""
        (fx, dx), (fy, dy), (fz, dz) = self.factors
        size = np.maximum(np.abs(fx[:, i]), np.abs(dx[:, i]))
        used = np.flatnonzero(size > 1e-12)
        weights = self.wfn.coefficients[:, used]
        fy, dy, fz, dz = (f[used] for f in (fy, dy, fz, dz))

        def product(x, y, z):
            left = (weights * x[used, i])[:, :, None] * y[None]
            return np.matmul(left.transpose(0, 2, 1), z)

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


def _first_cells(count):
    """Equal cells (cos theta, phi, width of both) that cover all directions."""
    u, phi = np.meshgrid(
        -1 + (2 * np.arange(count) + 1) / count,
        (np.arange(2 * count) + 0.5) * np.pi / count,
        indexing="ij",
    )
    size = np.ones(u.size)
    return np.stack(
        [u.ravel(), phi.ravel(), 2 / count * size, np.pi / count * size], axis=1
    )


def _split(cells):
    """The four quarters of each cell, one cell after the other."""
    signs = np.array([(i, j) for i in (-0.25, 0.25) for j in (-0.25, 0.25)])
    out = np.repeat(cells, 4, axis=0)
    out[:, :2] += np.tile(signs, (len(cells), 1)) * out[:, 2:]
    out[:, 2:] /= 2
    return out


def _directions(cells):
    """Four Gauss points in each cell: unit vectors, and the weight of each."""
    g = 0.5 / np.sqrt(3)
    signs = np.array([(i, j) for i in (-g, g) for j in (-g, g)])
    at = np.repeat(cells, 4, axis=0)
    u, phi = (at[:, :2] + np.tile(signs, (len(cells), 1)) * at[:, 2:]).T
    sine = np.sqrt(1 - u**2)
    unit = np.stack([sine * np.cos(phi), sine * np.sin(phi), u], axis=1)
    return unit, at[:, 2] * at[:, 3] / 4


class _Field:
    """The density and its gradient, interpolated from the uniform grid."""

    def __init__(self, grid, report):
        occ = grid.wfn.occupations
        n = grid.shape[0]
        self.low = np.array([a[0] for a in grid.axes])
        self.shape = np.array(grid.shape)
        self.spacing = grid.spacing
        values = np.empty((*grid.shape, 3), dtype=np.float32)
        rho = np.empty(grid.shape, dtype=np.float32)
        for i in range(n):
            report("Calculating the density...", i / n)
            phi, *first = grid.plane(i)
            weighted = phi * occ[:, None, None]
            core, *core_first = grid.core_plane(i)
            rho[i] = np.einsum("iyz,iyz->yz", weighted, phi) + core
            for k in range(3):
                change = 2 * np.einsum("iyz,iyz->yz", weighted, first[k])
                values[i, :, :, k] = change + core_first[k]
        self.values = values.reshape(-1, 3)
        self.rho = rho.ravel()
        self.strides = np.array([grid.shape[1] * grid.shape[2], grid.shape[2], 1])
        near = np.stack(np.meshgrid(*[np.arange(-1, 3)] * 3, indexing="ij"), axis=-1)
        self.offsets = near.reshape(-1, 3) @ self.strides

    def _cells(self, points):
        at = (points - self.low) / self.spacing
        cell = np.clip(at.astype(np.int64), 1, self.shape - 3)
        return at - cell, cell @ self.strides

    def density(self, points):
        """The density at the lower corner of the cell of each point."""
        return self.rho[self._cells(points)[1]]

    def direction(self, points):
        """Unit vectors uphill at *points*, by cubic interpolation."""
        t, index = self._cells(points)
        t = t.astype(np.float32)
        a, b, c = t + 1, t - 1, t - 2
        w = np.stack(  # Lagrange polynomials for the nodes -1, 0, 1, 2
            [-t * b * c / 6, a * b * c / 2, -a * t * c / 2, a * t * b / 6], axis=2
        )
        weights = w[:, 0, :, None, None] * w[:, 1, None, :, None] * w[:, 2, None, None]
        nodes = self.values[index[:, None] + self.offsets]
        grad = np.matmul(weights.reshape(len(t), 1, -1), nodes)[:, 0]
        return grad / np.maximum(np.linalg.norm(grad, axis=1), 1e-30)[:, None]


def _capture_radii(wfn, centers, unit):
    """Radius around each maximum within which the density only falls outward.

    A path uphill that enters such a sphere cannot leave it. Where core electrons are
    missing the density first rises, and the sphere is one around the shell.
    """
    trial = np.arange(0.1, 1.6, 0.1)
    radii = np.full(len(centers), 0.05)
    for a, center in enumerate(centers):
        points = center + trial[:, None, None] * unit[None]
        grad = wfn.gradient(points.reshape(-1, 3))[1].reshape(points.shape)
        falls = (np.einsum("rni,ni->rn", grad, unit) < 0).all(axis=1)
        first = int(falls.argmax())
        rises = np.flatnonzero(~falls[first:])
        last = first + (rises[0] if len(rises) else len(falls) - first) - 1
        if falls[first]:
            radii[a] = max(0.9 * trial[last], trial[first])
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
        owner[active[hit]] = inside[hit].argmax(axis=1)
        active = active[~hit]
        if not len(active):
            break
        check()
        at = x[active]
        middle = at + 0.5 * step * field.direction(at)
        x[active] = at + step * field.direction(middle)
    return owner


def _surfaces(field, a, centers, radii, unit, check):
    """Radii at which each ray from maximum *a* enters or leaves its basin."""
    start = radii[a]
    trial = np.concatenate(
        [np.arange(start, 4.0, 0.25), np.arange(4.0, _REACH + 0.1, 0.5)]
    )
    points = centers[a] + trial[:, None, None] * unit[None]
    rho = field.density(points.reshape(-1, 3)).reshape(len(trial), -1)
    dense = rho > _MIN_DENSITY
    mine = np.ones(dense.shape, dtype=bool)
    mine[1:] = False
    todo = dense.copy()
    todo[0] = False
    mine[todo] = _owner(field, points[todo], centers, radii, check, _COARSE_STEP) == a
    # Beyond the last dense point nothing changes any more.
    for k in range(1, len(trial)):
        mine[k] = np.where(dense[k], mine[k], mine[k - 1])
    row, ray = np.nonzero(mine[1:] != mine[:-1])
    low, high, first = trial[row], trial[row + 1], mine[row, ray]
    for _ in range(_HALVINGS):
        middle = 0.5 * (low + high)
        at = centers[a] + middle[:, None] * unit[ray]
        same = (_owner(field, at, centers, radii, check) == a) == first
        low, high = np.where(same, middle, low), np.where(same, high, middle)
    crossings = [[] for _ in unit]
    for k, r in zip(ray, 0.5 * (low + high)):
        crossings[k].append(r)
    return [sorted(c) for c in crossings]


def _ray_nodes(crossings, order):
    """Quadrature nodes, weights and ray numbers for the parts inside the basin."""
    t, w = np.polynomial.legendre.leggauss(order)
    t, w = 0.5 * (t + 1), 0.5 * w
    nodes, weights, rays = [], [], []
    for k, ends in enumerate(crossings):
        ends = [0.0, *ends]
        if len(ends) % 2:
            ends.append(_REACH)
        for low, high in zip(ends[::2], ends[1::2]):
            cuts = [low, *(c for c in _CUTS if low < c < high), high]
            for p, q in pairwise(cuts):
                r = p + (q - p) * (t**2 if p == 0 else t)
                jacobian = (q - p) * (2 * t if p == 0 else 1.0)
                nodes.append(r)
                weights.append(w * jacobian * r**2)
                rays.append(np.full(order, k))
    return tuple(np.concatenate(x) for x in (nodes, weights, rays))


def integrate(wfn, maxima=(), tolerance=_TOLERANCE, order=12, progress=None):
    """The Basins of *wfn*; *maxima* are the positions of its non-nuclear maxima.

    Cells of directions are split until that changes their electrons by less than
    *tolerance*. Each part of a ray has *order* points.
    """

    def check():
        if wfn.before_chunk is not None:
            wfn.before_chunk()

    def report(text, fraction):
        check()
        if progress is not None:
            progress(text, fraction)

    field = _Field(_Grid(wfn, _SPACING), report)
    n_nuclei, n_orb = len(wfn.coords), len(wfn.occupations)
    centers = np.vstack([wfn.coords, *(np.reshape(m, (1, 3)) for m in maxima)])
    real = np.concatenate([wfn.charges > 0, np.ones(len(maxima), dtype=bool)])
    where = np.flatnonzero(real)
    radii = _capture_radii(wfn, centers[where], _directions(_first_cells(8))[0])
    electrons, laplacian = np.zeros(len(centers)), np.zeros(len(centers))
    overlap = np.zeros((len(centers), n_orb, n_orb))

    def follow(number, cells):
        """The values at the quadrature points of *cells*; the electrons of each ray."""
        unit, solid = _directions(cells)
        crossings = _surfaces(field, number, centers[where], radii, unit, check)
        r, weight, ray = _ray_nodes(crossings, order)
        points = centers[where[number]] + r[:, None] * unit[ray]
        density, second, phi = wfn.values(points)
        weight = weight * solid[ray]
        inside = np.bincount(ray, weight * density, len(unit)).reshape(-1, 4)
        return (weight, density, second, phi), ray // 4, inside

    def add(a, weight, density, second, phi):
        electrons[a] += weight @ density
        laplacian[a] += weight @ second
        overlap[a] += (phi * weight[:, None]).T @ phi

    for number, a in enumerate(where):
        report(
            f"Integrating basin {number + 1} of {len(where)}...", number / len(where)
        )
        cells = _first_cells(_CELLS)
        values, cell, inside = follow(number, cells)
        # Only cells whose rays differ can gain from being split.
        split = 4 * np.ptp(inside, axis=1) > tolerance
        for _ in range(_MAX_SPLITS):
            if not split.any():
                break
            keep = ~split[cell]
            add(a, *(v[keep] for v in values))
            before = inside[split].sum(axis=1)
            cells = _split(cells[split])
            values, cell, inside = follow(number, cells)
            change = np.abs(inside.sum(axis=1).reshape(-1, 4).sum(axis=1) - before)
            split = np.repeat(change > tolerance, 4)
            split &= 4 * np.ptp(inside, axis=1) > tolerance / 4
        add(a, *values)
    nuclear = np.zeros(len(centers))
    nuclear[:n_nuclei] = wfn.charges
    cores = wfn.core_coefficients * (np.pi / wfn.core_exponents) ** 1.5
    np.add.at(nuclear, wfn.core_centers, cores)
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
