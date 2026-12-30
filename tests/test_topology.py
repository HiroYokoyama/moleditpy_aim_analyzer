import csv
import gzip
import os

import numpy as np
import pytest

from qtaim_analyzer import project, report
from qtaim_analyzer.basins import Basins
from qtaim_analyzer.topology import analyze
from qtaim_analyzer.wavefunction import Wavefunction, parse_wfn, read_wfn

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
        ("gaussian_h2o_ccpvqz", (3, 2, 0, 0)),
        ("gaussian_ch2_triplet", (3, 2, 0, 0)),
        ("gaussian_water_dimer", (6, 5, 0, 0)),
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


def reference_points():
    systems = {}
    with open(os.path.join(FOLDER, "critical_points.csv"), encoding="utf-8") as handle:
        for line in csv.DictReader(handle):
            systems.setdefault(line["system"], []).append(line)
    return systems


@pytest.mark.parametrize("name, expected", reference_points().items())
def test_values_of_every_critical_point(name, expected):
    """Values noted by tools/make_reference_points.py; the order may differ."""
    points = list(analyze(load(name)).points)
    assert len(points) == len(expected)
    for line in expected:
        position = np.array([float(line[axis]) for axis in "xyz"])
        point = min(points, key=lambda p: np.linalg.norm(p.position - position))
        points.remove(point)
        assert np.abs(point.position - position).max() < 1e-5
        assert point.kind == line["kind"]
        assert "-".join(str(a + 1) for a in sorted(point.atoms)) == line["atoms"]
        for key, tolerance in (
            ("rho", 1e-7),
            ("laplacian", 1e-5),
            ("ellipticity", 1e-5),
            ("kinetic", 1e-6),
            ("potential", 1e-5),
            ("energy", 1e-5),
            ("path_length", 1e-3),
        ):
            value = getattr(point, key)
            if line[key] == "":
                assert value is None
            else:
                assert value == pytest.approx(float(line[key]), abs=tolerance), key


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


def with_ghost(name, position):
    wfn = load(name)
    wfn.symbols.append("Bq")
    wfn.coords = np.vstack([wfn.coords, position])
    wfn.charges = np.append(wfn.charges, 0.0)
    return wfn


def test_ghost_atoms_change_nothing():
    """A ghost atom in the ring centre (NICS) or on a bond point is no nucleus."""
    from qtaim_analyzer import project

    plain = analyze(load("benzene"))
    ring = plain.of_kind("RCP")[0].position
    bond = plain.of_kind("BCP")[0]
    for position in (ring, bond.position, bond.paths[0][len(bond.paths[0]) // 2]):
        wfn = with_ghost("benzene", position)
        found = analyze(wfn)
        assert found.counts == plain.counts == (12, 12, 1, 0)
        assert sorted(p.atoms for p in found.points) == sorted(
            p.atoms for p in plain.points
        )
        assert project.unpack(project.pack(wfn, found))[1].complete


def test_points_around_ghost_atoms_are_found():
    """Water with the functions of the other molecule of the dimer (counterpoise).

    The oxygen functions without a nucleus make a small hollow in the density, with
    other points around it. Reference: positions of Multiwfn, started from many points
    around the ghost atoms.
    """
    wfn = load("water_counterpoise")
    found = analyze(wfn)
    assert found.counts == (4, 3, 2, 2) and found.complete
    ghosts = {
        "NNA1": (-3.026623, -0.274475, 0),
        "BCP3": (-2.904332, -0.412769, 0),
        "RCP1": (-2.920093, -0.013188, 0),
        "RCP2": (-4.161052, 0.033696, 0),
        "CCP1": (-2.926807, -0.214671, 0),
        "CCP2": (-2.872728, -0.189048, 0),
    }
    points = {p.name: p for p in found.points}
    assert set(points) == {"BCP1", "BCP2", *ghosts}
    for name, position in ghosts.items():
        assert np.allclose(points[name].position, position, atol=2e-6)
    assert [p.atoms for p in found.of_kind("BCP")] == [(3, 4), (3, 5), (3, 6)]


def test_paths_end_at_nuclei_without_a_cusp():
    """In a small basis set the maximum of hydrogen is 0.1 bohr off its nucleus."""
    wfn = load("h2o_def2svp")
    bonds = analyze(wfn).of_kind("BCP")
    assert [p.atoms for p in bonds] == [(0, 1), (0, 2)]
    for bond in bonds:
        straight = np.linalg.norm(np.subtract(*wfn.coords[list(bond.atoms)]))
        assert straight - 1e-6 <= bond.path_length < straight + 0.01
        ends = [path[-1] for path in bond.paths]
        assert np.allclose(ends, wfn.coords[list(bond.atoms)])


@pytest.mark.parametrize("atoms", [[-9, 0], [0, 3], [10**30, 0]])
def test_saved_atoms_must_exist(atoms):
    from qtaim_analyzer import project

    wfn = load("h2o_631gd")
    data = project.pack(wfn, analyze(wfn))
    data["points"][0]["atoms"] = atoms
    with pytest.raises(ValueError):
        project.unpack(data)


@pytest.mark.parametrize(
    "saved, text",
    [("0.9.9", "v0.9.9"), (None, "0.5.0 or earlier"), ("1\n2", "0.5.0 or earlier")],
)
def test_version_of_saved_results(saved, text):
    from qtaim_analyzer import PLUGIN_VERSION, project

    wfn = load("h2o_631gd")
    data = project.pack(wfn, analyze(wfn))
    assert data["version"] == PLUGIN_VERSION
    data["version"] = saved
    if saved is None:
        del data["version"]
    version = project.unpack(data)[1].version
    lines = report.csv_header("folder/water.wfn", version).splitlines()
    assert len(lines) == 3 and "Calculated with" in lines[2] and text in lines[2]
    assert project.pack(wfn, project.unpack(data)[1])["version"] == version
    assert len(report.csv_header("water.wfn").splitlines()) == 2


def test_ecp_without_core_density():
    """Small-core ECPs keep bond paths; large-core ECPs without a BCP are not consistent."""
    small = read_wfn(os.path.join(FOLDER, "gaussian_hi_ecp.wfx"))
    small.core_centers = np.zeros(0, dtype=int)
    small.core_exponents = small.core_coefficients = np.zeros(0)
    found = analyze(small)
    assert found.counts == (2, 1, 0, 0) and found.complete
    bond = found.of_kind("BCP")[0]
    assert bond.atoms == (0, 1) and bond.path_length == pytest.approx(3.0406, abs=1e-3)

    for name in ("hi_lanl2dz.wfx", "gaussian_hi_lanl2dz.wfn"):
        large = read_wfn(os.path.join(FOLDER, name))
        incomplete = analyze(large)
        assert not incomplete.complete
        assert "The density has no maximum at I2" in report.summary(large, incomplete)


def test_li2_non_nuclear_attractor_and_pyrene_cation():
    """Real ORCA wavefunctions with a non-nuclear attractor (Li2) and 105 MOs (pyrene+)."""
    li2 = load("li2")
    found = analyze(li2)
    assert found.counts == (3, 2, 0, 0) and found.complete
    ncps = found.of_kind("NCP")
    assert len(ncps) == 1 and ncps[0].name == "NNA1"
    assert np.allclose(ncps[0].position, 0.0, atol=1e-6)
    assert ncps[0].rho == pytest.approx(0.01379607, abs=1e-7)
    assert ncps[0].laplacian == pytest.approx(-0.01278396, abs=1e-6)
    assert ncps[0].kinetic == pytest.approx(0.00015355, abs=1e-6)
    bonds = found.of_kind("BCP")
    assert {b.atoms for b in bonds} == {(0, 2), (1, 2)}
    assert sorted(b.position[2] for b in bonds) == pytest.approx(
        [-0.723107, 0.723107], abs=1e-5
    )
    for b in bonds:
        assert b.rho == pytest.approx(0.01316859, abs=1e-7)
        assert b.laplacian == pytest.approx(0.00425010, abs=1e-6)
        assert b.kinetic == pytest.approx(0.00374502, abs=1e-6)
        assert b.potential == pytest.approx(-0.00642751, abs=1e-6)
        assert b.energy == pytest.approx(-0.00268249, abs=1e-6)

    pyrene = load("pyrene_cation")
    pyrene_top = analyze(pyrene)
    assert pyrene_top.counts == (26, 29, 4, 0) and pyrene_top.complete
    bcp_rho = sorted(b.rho for b in pyrene_top.of_kind("BCP"))
    assert bcp_rho[0] == pytest.approx(0.2825835, abs=1e-6)
    assert bcp_rho[-1] == pytest.approx(0.3230115, abs=1e-6)
    rcps = sorted(pyrene_top.of_kind("RCP"), key=lambda c: c.rho)
    assert [c.rho for c in rcps] == pytest.approx(
        [0.0192172, 0.0192172, 0.0195820, 0.0195820], abs=1e-5
    )
    assert [c.laplacian for c in rcps] == pytest.approx(
        [0.1556886, 0.1556889, 0.1589757, 0.1589764], abs=1e-5
    )


def test_newton_convergence_precision_and_self_loop_guard(monkeypatch):
    """Newton search updates x before breaking (|grad| < 1e-12); _bond_paths rejects self-loops."""
    from qtaim_analyzer import topology as top_mod

    for name in ("h2o_631gd", "li2"):
        wfn = load(name)
        top = analyze(wfn)
        for point in top.points:
            assert np.linalg.norm(wfn.gradient(point.position)[1]) < 1e-12

    wfn = load("h2o_631gd")
    top = analyze(wfn)
    bond = top.of_kind("BCP")[0]
    bond.atoms, bond.paths = (), []
    monkeypatch.setattr(
        top_mod,
        "_trace",
        lambda _w, starts, *_a, **_kw: [(np.array([s]), 0) for s in starts],
    )
    top_mod._bond_paths(wfn, top_mod._nuclear_maxima(wfn), [bond], lambda _: None)
    assert bond.atoms == () and bond.paths == []


def test_polar_xh_bcp_within_nucleus_radius_of_shifted_h_max():
    """A (3,-1) BCP within 0.1 bohr of a shifted H maximum is kept by _merge."""
    from qtaim_analyzer import topology as top_mod
    from qtaim_analyzer.wavefunction import Wavefunction

    ac, ax, ah, oh = 50.0, 0.35, 2.5, 0.093
    nc, nx, nh = (
        (2 * ac / np.pi) ** 0.75,
        (2 * ax / np.pi) ** 0.75,
        (2 * ah / np.pi) ** 0.75,
    )
    wfn = Wavefunction(
        ["O", "H"],
        [[0.0, 0.0, 0.0], [0.0, 0.0, 1.7]],
        [8.0, 1.0],
        [0, 0, 1],
        [1, 1, 1],
        [ac, ax, ah],
        [[nc, 0, 0], [0, nx, 0], [0, 0, nh]],
        [2.0, 7.0 - oh, oh],
    )
    nuclear = top_mod._nuclear_maxima(wfn)
    assert np.linalg.norm(nuclear[1] - wfn.coords[1]) > 0.2
    found = analyze(wfn)
    assert found.counts == (2, 1, 0, 0) and found.complete
    bcp = found.of_kind("BCP")[0]
    assert bcp.atoms == (0, 1)
    assert np.linalg.norm(bcp.position - nuclear[1]) < top_mod._NUCLEUS_RADIUS


def test_large_core_edf_laplacian_caveat():
    """Large-core ECP .wfx triggers the EDF Laplacian caveat; small-core does not."""
    from qtaim_analyzer import project

    large = read_wfn(os.path.join(FOLDER, "gaussian_hi_lanl2dz.wfx"))
    top_large = analyze(large)
    assert top_large.core_laplacian_at_bcp is True
    note = report.edf_laplacian_note(top_large)
    assert "valence-only G" in note and "|V|/G" in note
    assert note in report.summary(large, top_large)
    header = report.csv_header("gaussian_hi_lanl2dz.wfx", "", note)
    assert note in header
    packed = project.pack(large, top_large)
    assert packed["core_laplacian_at_bcp"] is True
    assert project.unpack(packed)[1].core_laplacian_at_bcp is True

    small = read_wfn(os.path.join(FOLDER, "gaussian_hi_ecp.wfx"))
    top_small = analyze(small)
    assert top_small.core_laplacian_at_bcp is False
    assert report.edf_laplacian_note(top_small) == ""


def test_all_ghost_atoms_topology_and_project_guards():
    """All-ghost-atom wfn does not crash; project rejects bool format; zero lambda2 ellipticity is safe."""
    import warnings

    from qtaim_analyzer import project
    from qtaim_analyzer.topology import CriticalPoint
    from qtaim_analyzer.wavefunction import Wavefunction

    alpha = 1.0
    norm = (2 * alpha / np.pi) ** 0.75
    wfn = Wavefunction(
        ["Bq", "Bq"],
        [[0.0, 0.0, -1.0], [0.0, 0.0, 1.0]],
        [0.0, 0.0],
        [0],
        [1],
        [alpha],
        [[norm]],
        [2.0],
    )
    top = analyze(wfn)
    assert top.n_nuclei == 0
    unpacked_mol, unpacked_top, _ = project.unpack(project.pack(wfn, top))
    assert unpacked_top.n_nuclei == 0 and unpacked_mol.symbols == ["Bq", "Bq"]

    water = load("h2o_631gd")
    data = project.pack(water, analyze(water))
    data["format"] = True
    with pytest.raises(ValueError):
        project.unpack(data)

    bcp = CriticalPoint(
        kind="BCP",
        position=np.zeros(3),
        rho=0.1,
        laplacian=0.0,
        eigenvalues=np.array([-0.1, 0.0, 0.1]),
        kinetic=0.05,
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        assert np.isnan(bcp.ellipticity)


def test_ecp_enclosed_by_ligand_shell_topology():
    """An ECP atom inside a ligand cage (M@C12) keeps all 12 M-C BCPs and bond paths."""
    from qtaim_analyzer import topology as top_mod
    from qtaim_analyzer.wavefunction import Wavefunction

    a_m = 1.0 / (2.0 * 0.55**2)
    norm_p = 1.0 / np.sqrt((np.pi / (2 * a_m)) ** 1.5 / (4 * a_m))
    phi_g = (1 + np.sqrt(5)) / 2
    ico = np.array(
        [
            [0, 1, phi_g],
            [0, -1, phi_g],
            [0, 1, -phi_g],
            [0, -1, -phi_g],
            [1, phi_g, 0],
            [-1, phi_g, 0],
            [1, -phi_g, 0],
            [-1, -phi_g, 0],
            [phi_g, 0, 1],
            [-phi_g, 0, 1],
            [phi_g, 0, -1],
            [-phi_g, 0, -1],
        ],
        dtype=float,
    )
    ico = ico / np.linalg.norm(ico, axis=1, keepdims=True) * 1.9
    coords = np.vstack([[0.0, 0.0, 0.0], ico])
    a_c, a_v = 20.0, 1.2
    nc, nv = (2 * a_c / np.pi) ** 0.75, (2 * a_v / np.pi) ** 0.75
    centers, types, exponents = [0, 0, 0], [2, 3, 4], [a_m, a_m, a_m]
    for k in range(1, 13):
        centers += [k, k]
        types += [1, 1]
        exponents += [a_c, a_v]
    n_prim = len(exponents)
    coeffs, occ = [], []
    for m in range(3):
        row = [0.0] * n_prim
        row[m] = norm_p
        coeffs.append(row)
        occ.append(0.8)
    for k in range(12):
        r1 = [0.0] * n_prim
        r1[3 + 2 * k] = nc
        r2 = [0.0] * n_prim
        r2[3 + 2 * k + 1] = nv
        coeffs += [r1, r2]
        occ += [2.0, 4.0]
    wfn = Wavefunction(
        ["I"] + ["C"] * 12,
        coords,
        [7.0] + [6.0] * 12,
        centers,
        types,
        exponents,
        coeffs,
        occ,
    )
    exclude, capture, _ = top_mod._ecp_radii(wfn)
    assert 0.55 <= exclude[0] < 0.90 and 0.55 <= capture[0] < 0.90
    top = analyze(wfn)
    assert top.complete
    mc_bcps = [b for b in top.of_kind("BCP") if 0 in b.atoms]
    assert {b.atoms for b in mc_bcps} == {(0, k) for k in range(1, 13)}
    for b in mc_bcps:
        assert b.path_length == pytest.approx(1.9, abs=1e-4)


@pytest.mark.parametrize("oh", [0.09250, 0.09220, 0.09215])
def test_bond_path_close_to_shifted_h_max_no_overshoot_or_drop(oh):
    """BCPs within <0.04 bohr of a shifted H maximum keep exact bond atoms and path_length."""
    from qtaim_analyzer.wavefunction import Wavefunction

    ac, ax, ah = 50.0, 0.35, 2.5
    nc, nx, nh = (
        (2 * ac / np.pi) ** 0.75,
        (2 * ax / np.pi) ** 0.75,
        (2 * ah / np.pi) ** 0.75,
    )
    wfn = Wavefunction(
        ["O", "H"],
        [[0.0, 0.0, 0.0], [0.0, 0.0, 1.7]],
        [8.0, 1.0],
        [0, 0, 1],
        [1, 1, 1],
        [ac, ax, ah],
        [[nc, 0, 0], [0, nx, 0], [0, 0, nh]],
        [2.0, 7.0 - oh, oh],
    )
    top = analyze(wfn)
    assert top.counts == (2, 1, 0, 0) and top.complete
    bcp = top.of_kind("BCP")[0]
    assert bcp.atoms == (0, 1)
    assert bcp.path_length == pytest.approx(1.7, abs=1e-5)
    # Neither half-path backtracks along z.
    o_half, h_half = bcp.paths
    assert (np.diff(o_half[:, 2]) <= 1e-12).all()
    assert (np.diff(h_half[:, 2]) >= -1e-12).all()


def test_atom_without_a_density_maximum_is_named():
    """BiH3 with a large-core potential: H-H "bonds" on the hollow shell of Bi."""
    wfn = load("gamess_bih3_sbkjc")
    found = analyze(wfn)
    assert found.euler == 1 and found.hollow == (0,) and not found.complete
    text = report.summary(wfn, found)
    assert "no maximum at Bi1" in text and "consistent" not in text
    assert "no maximum at Bi1" in " ".join(report.point_notes(wfn, found))
    assert "core electrons of Bi1" in " ".join(report.file_notes(wfn))
    _, restored, _ = project.unpack(project.pack(wfn, found))
    assert restored.hollow == (0,) and not restored.complete
    for name in ("h2o_631gd", "ch2_triplet"):
        assert analyze(load(name)).hollow == ()


def test_equivalent_points_missed_by_the_coarse_grid():
    """A made-up density on a centered cube, where that grid finds 3 of 6 cage points."""
    corners = np.array(
        [[x, y, z] for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)], dtype=float
    )
    places = np.vstack([np.zeros(3), corners])
    exponents = np.repeat([4.0, 0.036, 0.29], 9)
    scale = (2 * exponents / np.pi) ** 0.75
    orbitals = [np.r_[np.eye(9)[k], np.zeros(18)] for k in range(9)]
    orbitals.append(np.r_[np.zeros(9), 0.51, np.full(8, 0.69), -0.54, np.full(8, 0.1)])
    for x in corners.T:
        orbitals.append(np.r_[np.zeros(9), 0, 0.3 * x, 0, 0.1 * x])
    orbitals.append(np.r_[np.zeros(9), 0, 0.3 * corners.prod(axis=1), np.zeros(9)])
    wfn = Wavefunction(
        ["Li"] * 9, 3.82 * places, [3.0] * 9, np.tile(np.arange(9), 3), [1] * 27,
        exponents, np.array(orbitals) * scale, [2.0] * 10 + [1.0] * 3 + [2.0],
    )  # fmt: skip
    assert analyze(wfn).counts == (9, 20, 18, 6)


def test_ghost_atoms_have_no_values_in_the_table_of_atoms():
    wfn = load("water_counterpoise")
    basins = Basins(np.zeros(7), np.zeros(7), np.zeros(7), None)
    rows = report.atom_rows(wfn, basins)
    assert rows[0] == ["Bq1 (ghost)", "", "", "", ""]
    assert rows[3][:2] == ["O4", "0.0000"] and len(rows) == 7


def test_incomplete_set_is_named_in_the_csv_file():
    wfn = load("h2o_631gd")
    found = analyze(wfn)
    assert report.point_notes(wfn, found) == ("", "")
    del found.points[0]
    head = report.csv_header(
        "C:\\work\\a.wfn", report.PLUGIN_VERSION, *report.point_notes(wfn, found)
    )
    assert "# Poincaré–Hopf: n − b + r − c = 2, not 1" in head
    assert "# Source: a.wfn\n" in head


#: Atoms at the ends of the bond paths, from Multiwfn 3.8(dev), 8 December 2024.
MULTIWFN_BONDS = {
    "water_dimer": "1-2 1-3 3-4 4-5 4-6",
    "ch2_triplet": "1-2 1-3",
    "benzene": "1-2 1-3 1-11 3-4 3-5 5-6 5-7 7-8 7-9 9-10 9-11 11-12",
    "cubane": "1-2 1-3 1-5 1-9 3-4 3-7 3-11 5-6 5-7 5-13 7-8 7-15 9-10 9-11 9-13 11-12 11-15 13-14 13-15 15-16",
}


@pytest.mark.parametrize("name", MULTIWFN_BONDS)
def test_bond_atoms_agree_with_multiwfn(name):
    bonds = analyze(load(name)).of_kind("BCP")
    found = sorted("-".join(str(a + 1) for a in sorted(b.atoms)) for b in bonds)
    assert found == sorted(MULTIWFN_BONDS[name].split())


def test_bonds_of_a_core_potential_with_density_at_the_nucleus():
    """The 4s orbital of Gd leaves 4013 a.u. at the nucleus, without any core electron.

    The density has a second maximum there, inside the shell of the 4s and 4p electrons,
    at which the bond paths end.
    """
    with gzip.open(os.path.join(FOLDER, "gdcl3_ecp.wfn.gz"), "rt") as handle:
        wfn = parse_wfn(handle.read())
    assert wfn.density(wfn.coords[:1])[0] > 0.05 * wfn.charges[0] ** 3
    assert wfn.missing_cores() == [0]
    topology = analyze(wfn)
    assert topology.counts == (4, 3, 0, 0)
    assert {b.atoms for b in topology.of_kind("BCP")} == {(0, 1), (0, 2), (0, 3)}
