import os

import numpy as np
import pytest

from aim_analyzer import report
from aim_analyzer.topology import analyze
from aim_analyzer.wavefunction import read_wfn

FOLDER = os.path.join(os.path.dirname(__file__), "sample_outputs")


def load(name):
    return read_wfn(os.path.join(FOLDER, name + ".wfn"))


@pytest.mark.parametrize(
    "name, counts",
    [
        ("h2o_631gd", (3, 2, 0, 0)),
        ("h2o_ccpvqz", (3, 2, 0, 0)),
        ("ch2_triplet", (3, 2, 0, 0)),
        ("water_dimer", (6, 5, 0, 0)),
        ("benzene", (12, 12, 1, 0)),
        ("cubane", (16, 20, 6, 1)),
    ],
)
def test_known_topologies(name, counts):
    wfn = load(name)
    topology = analyze(wfn)
    assert topology.counts == counts
    assert topology.complete
    for point in topology.points:
        assert np.linalg.norm(wfn.gradient(point.position)[1]) < 1e-7
    assert all(len(p.atoms) == 2 for p in topology.of_kind("BCP"))


def test_symmetric_points():
    """Points that symmetry fixes, and equal values for equivalent bonds."""
    benzene = analyze(load("benzene"))
    assert np.abs(benzene.of_kind("RCP")[0].position).max() < 1e-6
    cubane = analyze(load("cubane"))
    assert np.abs(cubane.of_kind("CCP")[0].position).max() < 1e-6
    for topology, expected in ((benzene, 2), (cubane, 2)):
        values = sorted(p.rho for p in topology.of_kind("BCP"))
        assert sum(np.diff(values) > 1e-5) + 1 == expected


def test_hydrogen_bond():
    wfn = load("water_dimer")
    weak = min(analyze(wfn).of_kind("BCP"), key=lambda p: p.rho)
    assert [report.atom_label(wfn, a) for a in weak.atoms] == ["H3", "O4"]
    assert weak.laplacian > 0 and weak.rho < 0.04
    apart = np.linalg.norm(wfn.coords[2] - wfn.coords[3])
    assert apart <= weak.path_length < 1.05 * apart


def test_local_energies():
    point = analyze(load("h2o_631gd")).of_kind("BCP")[0]
    assert 0.25 * point.laplacian == pytest.approx(2 * point.kinetic + point.potential)
    assert point.energy == pytest.approx(point.kinetic + point.potential)


def test_incomplete_set_is_reported():
    wfn = load("benzene")
    topology = analyze(wfn)
    assert "consistent" in report.summary(wfn, topology)
    topology.points = [p for p in topology.points if p.kind != "RCP"]
    assert "missing" in report.summary(wfn, topology)


def test_csv():
    wfn = load("h2o_631gd")
    lines = report.to_csv(wfn, analyze(wfn)).splitlines()
    assert len(lines) == 3
    assert lines[1].startswith("BCP1,O1 - H2,0.355")
    assert len(lines[1].split(",")) == len(lines[0].split(","))


def test_label_texts():
    point = analyze(load("h2o_631gd")).of_kind("BCP")[0]
    assert report.label(point, "name", 3) == "BCP1"
    assert report.label(point, "rho", 3) == "0.355"
    assert report.label(point, "name_rho", 2) == "BCP1: 0.36"
    ring = analyze(load("benzene")).of_kind("RCP")[0]
    assert report.label(ring, "ellipticity", 3) == ""
