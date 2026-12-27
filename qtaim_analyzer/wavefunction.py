"""Reader for AIMPAC wavefunction files (.wfn, .wfx) and the density they describe.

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

#: Fortran leaves out the letter of an exponent with three digits: 0.123-100.
_REAL = re.compile(r"[-+]?\d*\.\d+(?:[DdEe][-+]?\d+|[-+]\d{3}(?![\d.]))?")
_NO_LETTER = re.compile(r"(?<=[\d.])(?=[-+]\d{3}$)")
_HEADER = re.compile(
    r"(\d+)\s+MOL(?:ECULAR)?\s+ORBITALS?\s+(\d+)\s+PRIMITIVES?\s+(\d+)\s+NUCLEI",
    re.IGNORECASE,
)
_ATOM = re.compile(
    r"^\s*([A-Za-z]+)\s*\d*\s*\(\s*CENTRE\s*\d+\s*\)(.*)$", re.IGNORECASE
)
_ENERGY = re.compile(r"ORB\.?\s*ENERGY\s*=\s*([-+\d.DdEe]+)", re.IGNORECASE)
_OCCUPATION = re.compile(r"OCC\s*NO\s*=\s*([-+\d.DdEe]+)", re.IGNORECASE)

#: Exponents beyond this contribute less than 1e-17 and are not evaluated.
_EXPONENT_CUTOFF = 40.0
#: Below this share of Z^3 the density at a nucleus lacks the 1s electrons.
_CORE_SHARE = 0.05
#: Elements for which a charge of 1 or 2 is that of the whole nucleus.
_NO_CORE = ("H", "D", "T", "He")


class WfnError(ValueError):
    """The file is not a wavefunction file this reader can use."""


def _number(text):
    return float(_NO_LETTER.sub("E", text.replace("D", "E").replace("d", "e")))


def _atom_values(text):
    """The coordinates and the charge behind the centre number of an atom line.

    From 100 bohr on, a coordinate fills its F12.8 column and touches the last one, so
    the numbers are told apart by their decimals, as many as the last one has.
    """
    place, _, charge = text.upper().partition("CHARGE")
    decimals = re.search(r"\.(\d+)\s*$", place)
    found = []
    if decimals:
        found = re.findall(rf"[-+]?\d*\.\d{{{len(decimals.group(1))}}}", place)
    if "".join(found) != "".join(place.split()):  # exponents, or uneven decimals
        found = _REAL.findall(place)
    values = [_number(word) for word in found + _REAL.findall(charge)]
    return values if len(values) == 4 else None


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
        self.energies = None  # of the orbitals, if the file has them
        self.spins = None  # "a", "b" or "ab" for each orbital, if the file has them
        # Density of the electrons that an effective core potential replaces:
        # sum of c exp(-a r^2) around the given atoms.
        self.core_centers = np.zeros(0, dtype=int)
        self.core_exponents = np.zeros(0)
        self.core_coefficients = np.zeros(0)
        self.before_chunk = None  # called often in a long evaluation; may raise

    @property
    def electrons(self):
        """Number of electrons according to the occupations."""
        return float(self.occupations.sum())

    @property
    def all_electrons(self):
        """The same with the core electrons that the file gives as a density."""
        cores = self.core_coefficients * (np.pi / self.core_exponents) ** 1.5
        return self.electrons + float(cores.sum())

    def spin_occupations(self):
        """Occupations of the orbitals by alpha and by beta electrons, or None.

        A .wfn file does not name the spin. Without doubly occupied orbitals it lists
        the alpha orbitals first, so the energy falls once where the beta ones begin.
        """
        occ = self.occupations
        full = occ > 1e-6  # empty orbitals say nothing about the spins
        if self.spins is not None:
            alpha = np.array([{"a": 1.0, "b": 0.0}.get(s, 0.5) for s in self.spins])
            return occ * alpha, occ * (1 - alpha)
        if occ.max(initial=0) > 1 + 1e-6:
            single = np.abs(occ - 1) < 1e-6
            if single.any() and not np.isin(np.round(occ[full], 6), (1.0, 2.0)).all():
                return None
            alpha = np.where(single, 1.0, occ / 2)
            return alpha, occ - alpha
        if self.energies is None or not np.allclose(occ[full], 1):
            return None
        falls = np.flatnonzero(np.diff(self.energies[full]) < -1e-6)
        if len(falls) > 1 or (len(falls) == 0 and full.sum() > 1):
            return None
        alpha = np.cumsum(full) <= (falls[0] if len(falls) else 0) + 1
        return occ * alpha, occ * ~alpha

    def missing_cores(self):
        """Indices of the atoms whose core electrons are not in the file (ECP)."""
        # Not through density(), whose hook belongs to a running calculation.
        phi = self._orbitals(self.coords, 0)[0]
        rho = (phi * phi) @ self.occupations + self._core(self.coords)[0]
        return [
            k
            for k, (symbol, charge, r) in enumerate(
                zip(self.symbols, self.charges, rho)
            )
            if (charge > 2 and r < _CORE_SHARE * charge**3)
            or (
                0 < charge <= 2
                and symbol not in _NO_CORE
                and k not in self.core_centers
            )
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

    def _core(self, points):
        """Density, gradient and Hessian of the replaced core electrons."""
        delta = points[:, None, :] - self.coords[self.core_centers][None]
        a = self.core_exponents
        value = self.core_coefficients * np.exp(-a * (delta**2).sum(axis=2))
        hessian = 4 * np.einsum("nk,nki,nkj->nij", value * a * a, delta, delta)
        hessian -= 2 * (value @ a)[:, None, None] * np.eye(3)
        return (
            value.sum(axis=1),
            -2 * np.einsum("nk,nki->ni", value * a, delta),
            hessian,
        )

    def values(self, points):
        """Density (N,), Laplacian of the orbital part (N,), orbitals (N, orbital)."""
        out = [[], [], []]
        for part in self._chunks(points):
            phi, first, curve = self._fast_terms(part, True)
            out[0].append((phi * phi) @ self.occupations + self._core(part)[0])
            curve = 2 * (sum(d * d for d in first) + phi * curve) @ self.occupations
            out[1].append(curve)
            out[2].append(phi)
        return tuple(np.concatenate(part) for part in out)

    def _fast_terms(self, points, curved):
        """Orbitals, their three first derivatives and, if *curved*, their Laplacians.

        As _orbitals, but every Gaussian of a shell is calculated only once, and there
        is one array for the Laplacian instead of six.
        """
        delta = points[:, None, :] - self.coords[None, :, :]
        square = (delta**2).sum(axis=2)
        nearest = square.min(axis=0)
        used = np.flatnonzero(self.exponents * nearest[self.centers] < _EXPONENT_CUTOFF)
        center, alpha, power = (
            self.centers[used],
            self.exponents[used],
            self.powers[used],
        )
        shells, shell = np.unique(
            np.stack([center, alpha]), axis=1, return_inverse=True
        )
        far = square[:, shells[0].astype(int)]
        gauss = np.exp(-shells[1] * far)[:, shell.ravel()]
        matrix = self.coefficients[:, used].T
        highest = power.max(initial=0)
        table = np.ones((highest + 1, *delta.shape))  # power, point, atom, axis
        for n in range(1, highest + 1):
            table[n] = table[n - 1] * delta

        def monomial(powers, rows):
            out = gauss[:, rows]
            for axis in range(3):
                some = np.flatnonzero(powers[:, axis])
                if len(some):
                    columns = powers[some, axis], center[rows[some]]
                    out[:, some] *= table[columns[0], :, columns[1], axis].T
            return out

        value = monomial(power, np.arange(len(used)))
        slope = value * (-2 * alpha)
        # x - X is the same for all primitives of an atom, so one product serves all axes.
        atoms = [np.flatnonzero(center == c) for c in np.unique(center)]
        slopes = [(center[own[0]], slope[:, own] @ matrix[own]) for own in atoms]
        first = []
        for axis in range(3):
            total = np.zeros((len(points), matrix.shape[1]))
            for atom, product in slopes:
                total += product * delta[:, atom, axis, None]
            rows = np.flatnonzero(power[:, axis] > 0)
            if len(rows):
                lower = power[rows].copy()
                lower[:, axis] -= 1
                total += monomial(lower, rows) @ (
                    matrix[rows] * power[rows, axis, None]
                )
            first.append(total)
        if not curved:
            return value @ matrix, first, None
        degree = 2 * power.sum(axis=1) + 3
        curve = slope @ (matrix * degree[:, None])
        for own in atoms:
            product = slope[:, own] @ (matrix[own] * (-2 * alpha[own, None]))
            curve += product * square[:, center[own[0]], None]
        for axis in range(3):
            n = power[:, axis]
            rows = np.flatnonzero(n > 1)
            if len(rows):
                lower = power[rows].copy()
                lower[:, axis] -= 2
                factor = (n[rows] * (n[rows] - 1))[:, None]
                curve += monomial(lower, rows) @ (matrix[rows] * factor)
        return value @ matrix, first, curve

    def density(self, points):
        """Electron density at *points*, shape (N,)."""
        parts = [
            (self._orbitals(part, 0)[0] ** 2) @ self.occupations + self._core(part)[0]
            for part in self._chunks(points)
        ]
        return np.concatenate(parts) if parts else np.zeros(0)

    def gradient(self, points):
        """Density (N,) and its gradient (N, 3)."""
        rho, grad = [], []
        for part in self._chunks(points):
            phi, first, _ = self._fast_terms(part, False)
            weighted = phi * self.occupations
            core = self._core(part)
            rho.append((weighted * phi).sum(axis=1) + core[0])
            grad.append(
                np.stack([2 * (weighted * d).sum(axis=1) for d in first], axis=1)
                + core[1]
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
            core = self._core(part)
            out[0].append((weighted * phi).sum(axis=1) + core[0])
            out[1].append(
                np.stack([2 * (weighted * d).sum(axis=1) for d in first], axis=1)
                + core[1]
            )
            out[2].append(hessian + core[2])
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
    orbitals, occupations, energies = [], [], []
    ended = extra = False
    for line in lines[start + 1 :]:
        word = line.split(None, 1)[0].upper() if line.strip() else ""
        atom = _ATOM.match(line) if len(symbols) < n_nuclei else None
        if atom:
            values = _atom_values(atom.group(2))
            if values is None:
                raise WfnError(f"The line of atom {len(symbols) + 1} cannot be read.")
            symbols.append(atom.group(1).capitalize())
            coords.append(values[:3])
            charges.append(values[3])
        elif word in blocks:
            # With an effective core potential Gaussian adds a second set of blocks for
            # the core density, but not its coefficients, so it is of no use.
            extra = extra or (word == "CENTRE" and bool(blocks["EXPONENTS"]))
            if not extra:
                blocks[word].append(line)
        elif word == "MO":
            occupation = _OCCUPATION.search(line)
            if not occupation:
                raise WfnError("An orbital of the file has no occupation number.")
            occupations.append(_number(occupation.group(1)))
            energy = _ENERGY.search(line)
            energies.append(_number(energy.group(1)) if energy else np.nan)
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
    if np.isfinite(energies).all():
        wfn.energies = np.array(energies)
    return wfn


class _Sections:
    """The sections of a .wfx file, each from <Name> on its own line to </Name>.

    ORCA writes some closing tags behind the last numbers of the section.
    """

    def __init__(self, text):
        self.found = {}
        for name, body in re.findall(
            r"^[ \t]*<([^/<>\n][^\n]*)>[ \t]*\n(.*?)</\1>",
            text,
            re.DOTALL | re.MULTILINE,
        ):
            self.found.setdefault(name.strip().lower(), []).append(body)

    def words(self, name, kind=float, count=None):
        bodies = self.found.get(name.lower())
        if not bodies:
            raise WfnError(f"The file has no section <{name}>.")
        try:
            values = [kind(word) for word in bodies[0].split()]
        except ValueError as exc:
            raise WfnError(f"The section <{name}> cannot be read.") from exc
        if count is not None and len(values) != count:
            raise WfnError(f"The section <{name}> does not hold {count} values.")
        if kind is float and not np.isfinite(values).all():
            raise WfnError(f"The section <{name}> holds values that are no numbers.")
        return np.array(values)


def parse_wfx(text):
    """The Wavefunction described by the text of a .wfx file."""
    sections = _Sections(text)
    n_nuclei, n_primitives, n_orbitals = (
        int(sections.words(f"Number of {what}", int, 1)[0])
        for what in ("Nuclei", "Primitives", "Occupied Molecular Orbitals")
    )
    if "GTO" not in sections.words("Keywords", str):
        raise WfnError("Only .wfx files with Gaussian functions are supported.")
    names = sections.words("Nuclear Names", str, n_nuclei)
    symbols = [re.match(r"[A-Za-z]*", name).group().capitalize() for name in names]
    types = sections.words("Primitive Types", int, n_primitives)
    centers = sections.words("Primitive Centers", int, n_primitives)
    if types.min(initial=1) < 1 or types.max(initial=1) > len(TYPE_POWERS):
        raise WfnError("The file has functions beyond g, which are not supported.")
    body = sections.found.get("molecular orbital primitive coefficients", [""])[0]
    body = re.sub(
        r"<MO Number>.*?</MO Number>", "", body, flags=re.DOTALL | re.IGNORECASE
    )
    try:
        coefficients = np.array([float(word) for word in body.split()])
        coefficients = coefficients.reshape(n_orbitals, n_primitives)
    except ValueError as exc:
        raise WfnError("The orbital coefficients of the file cannot be read.") from exc
    if not np.isfinite(coefficients).all():
        raise WfnError("The file has orbital coefficients that are no numbers.")
    wfn = Wavefunction(
        symbols,
        sections.words("Nuclear Cartesian Coordinates", float, 3 * n_nuclei),
        sections.words("Nuclear Charges", float, n_nuclei),
        _atoms(centers, n_nuclei),
        types,
        sections.words("Primitive Exponents", float, n_primitives),
        coefficients,
        sections.words("Molecular Orbital Occupation Numbers", float, n_orbitals),
    )
    wfn.title = " ".join(sections.found.get("title", [""])[0].split())
    spins = {"alpha": "a", "beta": "b", "alpha and beta": "ab"}
    lines = sections.found.get("molecular orbital spin types", [""])[0].splitlines()
    named = [
        spins.get(" ".join(line.lower().split())) for line in lines if line.strip()
    ]
    if len(named) == n_orbitals and all(named):
        wfn.spins = named
    cores = [
        _Sections(body)
        for body in sections.found.get("additional electron density function (edf)", [])
    ]
    parts = []
    for core in cores:
        n = int(core.words("Number of EDF Primitives", int, 1)[0])
        if n == 0:
            continue
        if (core.words("EDF Primitive Types", int, n) != 1).any():
            raise WfnError("The core density of the file has functions other than s.")
        parts.append(
            (
                _atoms(core.words("EDF Primitive Centers", int, n), n_nuclei),
                core.words("EDF Primitive Exponents", float, n),
                core.words("EDF Primitive Coefficients", float, n),
            )
        )
    if parts:
        wfn.core_centers, wfn.core_exponents, wfn.core_coefficients = (
            np.concatenate(columns) for columns in zip(*parts)
        )
    return wfn


def _atoms(numbers, n_nuclei):
    if len(numbers) and not 1 <= numbers.min() <= numbers.max() <= n_nuclei:
        raise WfnError("A function of the file belongs to no atom.")
    return numbers - 1


def read_wfn(path):
    """The Wavefunction in the .wfn or .wfx file at *path*."""
    with open(path, encoding="utf-8", errors="replace") as handle:
        text = handle.read()
    if re.search(r"^\s*<Number of Nuclei>", text, re.IGNORECASE | re.MULTILINE):
        return parse_wfx(text)
    return parse_wfn(text)
