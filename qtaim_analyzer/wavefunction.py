"""Reader for AIMPAC wavefunction files (.wfn) and the density they describe.

A .wfn file lists primitive Cartesian Gaussians, so the density and its
derivatives follow directly from it, without contraction or spherical harmonics.
Everything here is in atomic units.
"""

from __future__ import annotations

import re

import numpy as np

BOHR_TO_ANGSTROM = 0.529177210903

#: Powers of x, y, z for the type numbers 1-35, s to g in AIMPAC order. Programs
#: do not agree on h functions, so files with them are refused.
TYPE_POWERS = (
    [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    + [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)]
    + [(3, 0, 0), (0, 3, 0), (0, 0, 3), (2, 1, 0), (2, 0, 1), (0, 2, 1)]
    + [(1, 2, 0), (1, 0, 2), (0, 1, 2), (1, 1, 1)]
    + [(4, 0, 0), (0, 4, 0), (0, 0, 4), (3, 1, 0), (3, 0, 1), (1, 3, 0)]
    + [(0, 3, 1), (1, 0, 3), (0, 1, 3), (2, 2, 0), (2, 0, 2), (0, 2, 2)]
    + [(2, 1, 1), (1, 2, 1), (1, 1, 2)]
)

_REAL = re.compile(r"[-+]?\d*\.\d+(?:[DdEe][-+]?\d+)?")
_HEADER = re.compile(
    r"(\d+)\s+MOL(?:ECULAR)?\s+ORBITALS?\s+(\d+)\s+PRIMITIVES?\s+(\d+)\s+NUCLEI",
    re.IGNORECASE,
)
_ATOM = re.compile(
    r"^\s*([A-Za-z]+)\s*\d*\s*\(\s*CENTRE\s*\d+\s*\)(.*)$", re.IGNORECASE
)
_OCCUPATION = re.compile(r"OCC\s*NO\s*=\s*([-+\d.DdEe]+)", re.IGNORECASE)

#: Exponents beyond this contribute less than 1e-17 and are not evaluated.
_EXPONENT_CUTOFF = 40.0
#: Below this share of Z^3 the density at a nucleus lacks the 1s electrons.
_CORE_SHARE = 0.05


class WfnError(ValueError):
    """The file is not a wavefunction file this reader can use."""


def _number(text):
    return float(text.replace("D", "E").replace("d", "e"))


def _integers(lines, count, highest):
    """The integers of an ASSIGNMENTS block; large ones touch in the I3 columns."""
    bodies = [line[20:].rstrip("\r\n") for line in lines]
    values = " ".join(bodies).split()
    if len(values) != count or max(map(int, values)) > highest:
        values = [
            body[k : k + 3] for body in bodies for k in range(0, len(body.rstrip()), 3)
        ]
    try:
        numbers = [int(value) for value in values]
    except ValueError as exc:
        raise WfnError("An assignment block of the file cannot be read.") from exc
    if len(numbers) != count or min(numbers) < 1 or max(numbers) > highest:
        raise WfnError("An assignment block does not match the header of the file.")
    return np.array(numbers)


class Wavefunction:
    """Primitive Gaussians, occupied orbitals and nuclei of one calculation."""

    def __init__(
        self, symbols, coords, charges, centers, types, exponents, coefficients, occ
    ):
        self.symbols = list(symbols)
        self.coords = np.asarray(coords, dtype=float).reshape(-1, 3)
        self.charges = np.asarray(charges, dtype=float)
        self.centers = np.asarray(centers, dtype=int)  # zero-based
        self.exponents = np.asarray(exponents, dtype=float)
        self.powers = np.array([TYPE_POWERS[t - 1] for t in types], dtype=int)
        self.coefficients = np.asarray(
            coefficients, dtype=float
        )  # (orbital, primitive)
        self.occupations = np.asarray(occ, dtype=float)
        self.title = ""
        self.before_chunk = None  # called often in a long evaluation; may raise

    @property
    def electrons(self):
        """Number of electrons according to the occupations."""
        return float(self.occupations.sum())

    def missing_cores(self):
        """Indices of the atoms whose core electrons are not in the file (ECP)."""
        heavy = np.flatnonzero(self.charges > 2)
        if not len(heavy):
            return []
        rho = self.density(self.coords[heavy])
        return [
            int(k) for k, r in zip(heavy, rho) if r < _CORE_SHARE * self.charges[k] ** 3
        ]

    def _orbitals(self, points, order):
        """Orbital values and derivatives: list of arrays (point, orbital).

        order 0: [phi]; 1: + x, y, z; 2: + xx, yy, zz, xy, xz, yz.
        """
        delta = points[:, None, :] - self.coords[None, :, :]
        nearest = (delta**2).sum(axis=2).min(axis=0)
        used = np.flatnonzero(self.exponents * nearest[self.centers] < _EXPONENT_CUTOFF)
        delta = delta[:, self.centers[used], :]
        alpha = self.exponents[used]
        powers = self.powers[used]
        factor = []  # per axis: value and derivatives of x^l, with those of the Gaussian
        for axis in range(3):
            x = delta[:, :, axis]
            power = powers[:, axis]
            table = [np.ones_like(x)]
            for _ in range(power.max(initial=0) + 2):
                table.append(table[-1] * x)
            table = np.stack(table)
            column = np.arange(len(used))

            def monomial(shift, power=power, table=table, column=column):
                return table[np.maximum(power + shift, 0), :, column].T

            value = monomial(0)
            terms = [value]
            if order >= 1:
                terms.append(power * monomial(-1) - 2 * alpha * monomial(1))
            if order >= 2:
                terms.append(
                    power * (power - 1) * monomial(-2)
                    - 2 * alpha * (2 * power + 1) * value
                    + 4 * alpha**2 * monomial(2)
                )
            factor.append(terms)
        gauss = np.exp(-alpha * (delta**2).sum(axis=2))
        wanted = [(0, 0, 0)]
        if order >= 1:
            wanted += [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        if order >= 2:
            wanted += [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)]
        matrix = self.coefficients[:, used].T
        return [
            (gauss * factor[0][a] * factor[1][b] * factor[2][c]) @ matrix
            for a, b, c in wanted
        ]

    def _chunks(self, points):
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        size = max(1, 2_000_000 // max(1, len(self.exponents)))
        for k in range(0, len(points), size):
            if self.before_chunk is not None:
                self.before_chunk()
            yield points[k : k + size]

    def density(self, points):
        """Electron density at *points*, shape (N,)."""
        parts = [
            (self._orbitals(part, 0)[0] ** 2) @ self.occupations
            for part in self._chunks(points)
        ]
        return np.concatenate(parts) if parts else np.zeros(0)

    def gradient(self, points):
        """Density (N,) and its gradient (N, 3)."""
        rho, grad = [], []
        for part in self._chunks(points):
            phi, *first = self._orbitals(part, 1)
            weighted = phi * self.occupations
            rho.append((weighted * phi).sum(axis=1))
            grad.append(
                np.stack([2 * (weighted * d).sum(axis=1) for d in first], axis=1)
            )
        return np.concatenate(rho), np.concatenate(grad)

    def derivatives(self, points):
        """Density (N,), gradient (N, 3), Hessian (N, 3, 3) and kinetic energy G (N,)."""
        out = [[], [], [], []]
        occ = self.occupations
        for part in self._chunks(points):
            phi, *rest = self._orbitals(part, 2)
            first, second = rest[:3], rest[3:]
            weighted = phi * occ
            hessian = np.empty((len(part), 3, 3))
            for (i, j), dd in zip(
                [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)], second
            ):
                value = 2 * ((first[i] * occ * first[j]) + weighted * dd).sum(axis=1)
                hessian[:, i, j] = hessian[:, j, i] = value
            out[0].append((weighted * phi).sum(axis=1))
            out[1].append(
                np.stack([2 * (weighted * d).sum(axis=1) for d in first], axis=1)
            )
            out[2].append(hessian)
            out[3].append(0.5 * sum((d * d) @ occ for d in first))
        return tuple(np.concatenate(part) for part in out)


def parse_wfn(text):
    """The Wavefunction described by the text of a .wfn file."""
    lines = text.splitlines()
    start, header = next(
        (
            (k, m)
            for k, m in ((k, _HEADER.search(x)) for k, x in enumerate(lines[:5]))
            if m
        ),
        (None, None),
    )
    if header is None:
        raise WfnError("This is not a .wfn file: its header line is missing.")
    if re.match(r"\s*SLATER", lines[start], re.IGNORECASE):
        raise WfnError("Wavefunction files with Slater functions are not supported.")
    n_orbitals, n_primitives, n_nuclei = map(int, header.groups())

    symbols, coords, charges = [], [], []
    blocks = {"CENTRE": [], "TYPE": [], "EXPONENTS": []}
    orbitals, occupations = [], []
    ended = False
    for line in lines[start + 1 :]:
        word = line.split(None, 1)[0].upper() if line.strip() else ""
        atom = _ATOM.match(line) if len(symbols) < n_nuclei else None
        if atom:
            values = [_number(v) for v in _REAL.findall(atom.group(2))]
            if len(values) != 4:
                raise WfnError(f"The line of atom {len(symbols) + 1} cannot be read.")
            symbols.append(atom.group(1).capitalize())
            coords.append(values[:3])
            charges.append(values[3])
        elif word in blocks:
            blocks[word].append(line)
        elif word == "MO":
            occupation = _OCCUPATION.search(line)
            if not occupation:
                raise WfnError("An orbital of the file has no occupation number.")
            occupations.append(_number(occupation.group(1)))
            orbitals.append([])
        elif word == "END":
            ended = True
            break
        elif orbitals:
            orbitals[-1].extend(_number(v) for v in _REAL.findall(line))
    if not ended:
        raise WfnError("The file ends early: its END DATA line is missing.")
    if len(symbols) != n_nuclei or len(orbitals) != n_orbitals:
        raise WfnError(
            "The file does not hold the atoms and orbitals its header announces."
        )
    exponents = [
        _number(v) for line in blocks["EXPONENTS"] for v in _REAL.findall(line[9:])
    ]
    if len(exponents) != n_primitives or any(len(o) != n_primitives for o in orbitals):
        raise WfnError(
            "The exponents or coefficients do not match the header of the file."
        )
    centers = _integers(blocks["CENTRE"], n_primitives, n_nuclei)
    types = _integers(blocks["TYPE"], n_primitives, 999)
    if types.max() > len(TYPE_POWERS):
        raise WfnError("The file has functions beyond g, which are not supported.")
    wfn = Wavefunction(
        symbols, coords, charges, centers - 1, types, exponents, orbitals, occupations
    )
    wfn.title = lines[0].strip() if start else ""
    return wfn


def read_wfn(path):
    """The Wavefunction in the .wfn file at *path*."""
    with open(path, encoding="utf-8", errors="replace") as handle:
        return parse_wfn(handle.read())
