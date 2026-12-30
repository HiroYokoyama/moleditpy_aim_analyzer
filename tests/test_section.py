"""Planes through molecules and the values on them."""

import csv
import io
import os

import numpy as np
import pytest

from qtaim_analyzer import section
from qtaim_analyzer.topology import analyze
from qtaim_analyzer.wavefunction import BOHR_TO_ANGSTROM, read_wfn

FOLDER = os.path.join(os.path.dirname(__file__), "sample_outputs")


def load(name):
    return read_wfn(os.path.join(FOLDER, name))


def test_plane_geometry():
    a, b, c = np.array([[1.0, 2, 3], [2, 2, 3], [5, 6, 3]])
    plane = section.plane_through(a, b, c, offset=0.5)
    frame = np.stack([plane.axis1, plane.axis2, plane.normal])
    assert np.allclose(frame @ frame.T, np.eye(3)) and not plane.arbitrary
    assert np.allclose(plane.project([a, b, c])[:, 2], -0.5)
    assert np.allclose(plane.project(c), [[4, 4, -0.5]])


@pytest.mark.parametrize("c", [[0, 0, 2.0], [0, 0, 0], [0, 0, 1.0]])
def test_atoms_on_a_line(c):
    plane = section.plane_through([0, 0, 0], [0, 0, 1.0], c)
    assert plane.arbitrary and np.allclose(plane.axis1, [0, 0, 1])
    assert np.allclose(np.linalg.norm([plane.axis2, plane.normal], axis=1), 1)


def test_one_atom():
    zero = [1.0, 1, 1]
    plane = section.plane_through(zero, zero, zero)
    assert plane.arbitrary and np.allclose(plane.project(zero), 0)
    assert section.default_atoms(np.array([zero]), [2]) == (0, 0, 0)
    assert len(section.default_atoms(np.eye(3)[:2], [1, 1])) == 3


def test_values_and_window():
    wfn = load("h2o_ccpvqz.wfn")
    atoms = section.default_atoms(wfn.coords, wfn.charges)
    assert sorted(atoms) == [0, 1, 2] and wfn.symbols[atoms[0]] == "O"
    plane = section.plane_through(*wfn.coords[list(atoms)], offset=0.3)
    seen = []
    done = section.compute(wfn, plane, atoms, 2.0, 60, lambda *a: seen.append(a))
    assert max(done.rho.shape) == 60 and done.rho.shape == (len(done.a2), len(done.a1))
    steps = [axis[1] - axis[0] for axis in (done.a1, done.a2)]
    assert np.allclose(steps, max(steps), rtol=0.05)
    flat = plane.project(wfn.coords)
    for k, axis in enumerate((done.a1, done.a2)):
        assert np.isclose(axis[0], flat[:, k].min() - 2)
        assert np.isclose(axis[-1], flat[:, k].max() + 2)
    assert seen and all(0 <= f < 1 for _, f in seen)
    # An independent look at some points, by finite differences of the density.
    h = 1e-3
    for j, i in ((5, 7), (20, 30), (done.rho.shape[0] - 1, 59)):
        x = done.points[j, i]
        assert np.isclose(plane.project(x)[0, 2], 0)
        around = [x + s * h * e for e in np.eye(3) for s in (-1, 1)]
        rho = wfn.density(np.array([x, *around]))
        assert np.isclose(done.rho[j, i], rho[0], rtol=1e-12)
        second = (rho[1:].sum() - 6 * rho[0]) / h**2
        assert np.isclose(done.laplacian[j, i], second, rtol=1e-3, atol=1e-5)


def test_flux_through_the_plane_of_symmetry():
    """In the molecular plane of water the density does not change along the normal."""
    wfn = load("h2o_ccpvqz.wfn")
    plane = section.plane_through(*wfn.coords[:3])
    done = section.compute(wfn, plane, (0, 1, 2), 2.0, 40)
    gradient = wfn.gradient(done.points.reshape(-1, 3))[1]
    assert np.abs(gradient @ plane.normal).max() < 1e-4


@pytest.mark.parametrize("name", ["benzene.wfn", "cubane.wfn", "water_dimer.wfn"])
def test_plane_of_a_critical_point(name):
    wfn = load(name)
    for point in analyze(wfn).points:
        atoms = section.atoms_for_point(wfn.coords, point)
        assert len(set(atoms)) == 3 and set(point.atoms) <= set(atoms)
        plane = section.plane_through(*wfn.coords[list(atoms)])
        assert not plane.arbitrary
        assert abs(plane.project(point.position)[0, 2]) < 0.1, point.name


def test_levels_and_csv():
    for quantity in ("rho", "laplacian"):
        values = section.levels(quantity)
        assert (np.diff(values) > 0).all()
    assert np.allclose(values, -values[::-1])
    wfn = load("h2o_631gd.wfn")
    plane = section.plane_through(*wfn.coords[:3])
    done = section.compute(wfn, plane, (0, 1, 2), 1.0, 12)
    rows = list(csv.reader(io.StringIO(section.to_csv(done))))
    assert len(rows) == done.rho.size + 1
    last = [float(x) for x in rows[-1]]
    assert np.allclose(last[2:5], done.points[-1, -1] * BOHR_TO_ANGSTROM, atol=1e-5)
    assert np.isclose(last[5], done.rho[-1, -1]) and len(last) == len(rows[0])


def test_grid_points_of_both_sides():
    wfn = load("h2o_631gd.wfn")
    plane = section.plane_through(*wfn.coords[:3])
    first = section.axes(wfn.coords, plane, (0, 1, 2), 2.0, 60)
    k = int(len(first[0]) > len(first[1]))  # the shorter side
    assert len(first[1 - k]) == 60 and len(first[k]) < 60
    fine, coarse = np.diff(first[k])[0], np.diff(first[1 - k])[0]
    assert coarse * (1 - 1 / (len(first[k]) - 1)) < fine <= coarse * (1 + 1e-9)
    done = section.compute(wfn, plane, (0, 1, 2), 2.0, 60, short=25)
    sides = (done.a1, done.a2)
    assert len(sides[k]) == 25 and np.array_equal(sides[1 - k], first[1 - k])
    assert done.rho.shape == (len(done.a2), len(done.a1))
    flat = plane.project(wfn.coords)[:, k]
    assert np.isclose(sides[k][0], flat.min() - 2) and np.isclose(
        sides[k][-1], flat.max() + 2
    )
    assert np.isclose(done.rho[3, 7], wfn.density(done.points[3, 7][None])[0])


def test_levels_of_a_range():
    old = [m * 10.0**e for e in range(-3, 2) for m in (2, 4, 8)]
    assert np.allclose(section.levels("rho"), [0.001, *old])
    assert np.allclose(section.levels("laplacian")[15:], [0, *old])
    assert np.allclose(
        section.levels("rho", low=0.01, high=0.1), [0.01, 0.02, 0.04, 0.08]
    )
    assert np.allclose(section.levels("rho", "equal", 0, 1, 4), [0, 0.25, 0.5, 0.75, 1])
    for quantity in ("rho", "laplacian"):
        for scale in ("powers", "equal"):
            for low, high in ((None, None), (0, 1e-5), (-3, 7), (1, 1e6), (0.3, 0.31)):
                values = section.levels(quantity, scale, low, high, 7)
                assert len(values) > 1 and (np.diff(values) > 0).all()
                assert np.isfinite(values).all()
    values = section.levels("laplacian", "equal", -0.3, 0.3, 6)
    assert values[3] == 0
    with pytest.raises(ValueError):
        section.levels("rho", low=2, high=1)
    for scale in ("powers", "equal"):
        with pytest.raises(ValueError):
            section.levels("rho", scale, low=-2, high=-1)
        with pytest.raises(ValueError):
            section.levels("rho", scale, low=-1, high=0)


def test_limits_of_the_map():
    wfn = load("h2o_631gd.wfn")
    plane = section.plane_through(*wfn.coords[:3])
    a1, a2 = section.axes(
        wfn.coords, plane, (0, 1, 2), 2.0, 50, window=(-1, 1, None, 0.5)
    )
    whole = section.axes(wfn.coords, plane, (0, 1, 2), 2.0, 50)
    assert np.isclose(a1[0], -1) and 1 <= a1[-1] < 1 + a1[1] - a1[0]
    assert np.isclose(a2[0], whole[1][0]) and max(len(a1), len(a2)) == 50
    with pytest.raises(ValueError):
        section.axes(wfn.coords, plane, (0, 1, 2), 2.0, 50, window=(1, -1, None, None))


def test_map_ends_at_the_chosen_limits():
    """The shorter side must not reach past its range by part of a grid step."""
    wfn = load("water_dimer.wfn")
    plane = section.plane_through(*wfn.coords[:3])
    for window in ((-1.0, 7.0, -0.2, 0.3), (-0.2, 0.3, -1.0, 7.0), (None,) * 4):
        done = section.compute(wfn, plane, (0, 1, 2), 2.0, 40, window=window)
        low, high = section.automatic_limits(wfn.coords, plane, (0, 1, 2), 2.0)
        wanted = [low[0], high[0], low[1], high[1]]
        wanted = [a if x is None else x for a, x in zip(wanted, window)]
        found = [done.a1[0], done.a1[-1], done.a2[0], done.a2[-1]]
        assert np.allclose(found, wanted, rtol=0, atol=1e-9)
        steps = [np.diff(a).max() for a in (done.a1, done.a2)]
        longer = max(wanted[1] - wanted[0], wanted[3] - wanted[2])
        assert np.isclose(max(steps), longer / 39)  # nowhere coarser than asked for
        assert max(len(done.a1), len(done.a2)) == 40


#: Printed by Multiwfn 3.8(dev), 8 December 2024, for a map through atoms 1, 2 and 3
#: of the water dimer: point (angstrom, five decimals), rho, Laplacian.
MULTIWFN_MAP = [
    ([-2.87290, 0.66234, 0.0], 0.00588794, 0.02585194),
    ([-0.54350, -0.40039, 0.0], 0.07852997, 0.21483151),
    ([-2.11958, -0.77703, 0.0], 0.07351966, 0.27669537),
    ([-2.73033, 0.62061, 0.0], 0.01189406, 0.05389682),
    ([-2.15224, 1.28936, 0.0], 0.01979801, 0.08982479),
    ([-2.19592, -0.60232, 0.0], 0.09794615, 0.35079835),
]


def test_map_agrees_with_multiwfn():
    wfn = load("water_dimer.wfn")
    points, rho, laplacian = zip(*MULTIWFN_MAP)
    points = np.array(points) / BOHR_TO_ANGSTROM
    plane = section.plane_through(*wfn.coords[:3])
    assert np.abs(plane.project(points)[:, 2]).max() < 2e-5

    for point, value, second in zip(points, rho, laplacian):
        u, v, _ = plane.project(point)[0]
        window = (u, u + 1, v, v + 1)  # its first point is this one
        done = section.compute(wfn, plane, (0, 1, 2), 4.0, 5, window=window)
        # The rounded coordinates change the values by up to 1e-5.
        assert done.rho[0, 0] == pytest.approx(value, abs=1e-5)
        assert done.laplacian[0, 0] == pytest.approx(second, abs=1e-4)
