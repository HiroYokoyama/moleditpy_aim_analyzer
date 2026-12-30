"""Core densities of .wfx files and the integration of atomic basins."""

import os
from types import SimpleNamespace

import numpy as np
import pytest

from qtaim_analyzer import basins, project, report
from qtaim_analyzer.basins import integrate
from qtaim_analyzer.topology import analyze
from qtaim_analyzer.wavefunction import WfnError, parse_wfx, read_wfn

FOLDER = os.path.join(os.path.dirname(__file__), "sample_outputs")


def load(name):
    return read_wfn(os.path.join(FOLDER, name))


@pytest.fixture(scope="module")
def water():
    wfn = load("h2o_631gd.wfn")
    return wfn, integrate(wfn, rays=500)


@pytest.fixture(scope="module")
def iodide():
    wfn = load("gaussian_hi_ecp.wfx")
    return wfn, integrate(wfn, rays=300)


def test_wfx_and_wfn_of_orca_agree():
    """ORCA writes some closing tags of the .wfx file behind the last number."""
    one, two = load("h2o_def2svp.wfx"), load("h2o_def2svp.wfn")
    points = one.coords[0] + np.random.default_rng(2).normal(size=(50, 3))
    for a, b in zip(one.derivatives(points), two.derivatives(points)):
        np.testing.assert_allclose(a, b, rtol=1e-5, atol=1e-6)
    assert one.symbols == two.symbols == ["O", "H", "H"]


def test_core_density_replaces_the_missing_electrons():
    wfn = load("gaussian_hi_ecp.wfx")
    assert wfn.electrons == pytest.approx(26, abs=1e-6)
    assert wfn.all_electrons == pytest.approx(54, abs=1e-3)  # 28 of iodine
    assert wfn.missing_cores() == []
    points = wfn.coords[1] + np.random.default_rng(4).normal(size=(40, 3))
    _, grad, hess, _ = wfn.derivatives(points)
    np.testing.assert_allclose(wfn.gradient(points)[1], grad, rtol=1e-9)
    h = 1e-4
    for k, e in enumerate(np.eye(3) * h):
        slope = (wfn.density(points + e) - wfn.density(points - e)) / (2 * h)
        np.testing.assert_allclose(slope, grad[:, k], rtol=1e-4, atol=1e-5)
        bend = (wfn.gradient(points + e)[1] - wfn.gradient(points - e)[1]) / (2 * h)
        np.testing.assert_allclose(bend, hess[:, k], rtol=1e-4, atol=1e-4)
    wfn.core_coefficients = 0 * wfn.core_coefficients
    assert wfn.missing_cores() == [1]


def test_values_match_the_derivatives():
    wfn = load("gaussian_h2o_ccpvqz.wfn")
    points = np.random.default_rng(5).normal(size=(300, 3))
    rho, _, hess, _ = wfn.derivatives(points)
    density, laplacian, phi = wfn.values(points)
    np.testing.assert_allclose(density, rho, rtol=1e-12)
    np.testing.assert_allclose(laplacian, np.trace(hess, axis1=1, axis2=2), atol=1e-8)
    np.testing.assert_allclose(phi**2 @ wfn.occupations, rho, rtol=1e-12)


@pytest.mark.parametrize(
    "old, new",
    [
        ("<Primitive Exponents>", "<Something Else>"),
        ("</Primitive Types>", ""),
        ("<Number of Nuclei>\n 2", "<Number of Nuclei>\n 3"),
    ],
)
def test_damaged_wfx_is_refused(old, new):
    with open(os.path.join(FOLDER, "gaussian_hi_ecp.wfx"), encoding="utf-8") as handle:
        text = handle.read()
    assert old in text
    with pytest.raises(WfnError):
        parse_wfx(text.replace(old, new))


def test_basins_of_water(water):
    _, basins = water
    assert basins.electrons.sum() == pytest.approx(10, abs=2e-3)
    # The value to which more rays, points and shorter steps converge.
    np.testing.assert_allclose(basins.charges, [-1.1651, 0.5826, 0.5826], atol=2e-3)
    np.testing.assert_allclose(basins.laplacian, 0, atol=5e-3)
    shared = basins.delocalization
    np.testing.assert_allclose(shared, shared.T, atol=1e-12)
    # A single determinant: every electron is either localized or shared.
    total = basins.localization + (shared.sum(axis=1) - basins.localization) / 2
    np.testing.assert_allclose(total, basins.electrons, atol=2e-3)


def test_basins_with_core_density(iodide):
    wfn, basins = iodide
    assert basins.electrons.sum() == pytest.approx(wfn.all_electrons, abs=5e-3)
    assert basins.charges.sum() == pytest.approx(0, abs=5e-3)
    assert basins.charges[0] == pytest.approx(-0.115, abs=5e-3)


def test_open_shell_is_split_by_spin():
    wfn = load("ch2_triplet.wfn")
    basins = integrate(wfn, rays=200)
    alpha, beta = wfn.spin_occupations()
    assert (alpha.sum(), beta.sum()) == (5, 3)
    shared = basins.delocalization
    total = (np.diag(shared) + shared.sum(axis=1)) / 2
    np.testing.assert_allclose(total, basins.electrons, atol=5e-3)


def test_cancelling(water):
    class Stop(Exception):
        pass

    def progress(text, _fraction):
        if "surfaces" in text:
            raise Stop

    with pytest.raises(Stop):
        integrate(water[0], rays=50, progress=progress)


def test_tables_and_project(water):
    wfn, basins = water
    topology = analyze(wfn)
    rows = report.atom_rows(wfn, basins)
    assert [r[0] for r in rows] == ["O1", "H2", "H3"]
    pairs = report.pair_rows(wfn, topology, basins)
    assert pairs[0][0] == "O1" and float(pairs[0][2]) == pytest.approx(0.667, abs=5e-3)
    assert report.table_csv(report.ATOM_COLUMNS, rows).count("\n") == 4
    data = project.pack(wfn, topology, basins)
    molecule, _, again = project.unpack(data)
    np.testing.assert_allclose(again.charges, basins.charges, atol=1e-7)
    np.testing.assert_allclose(again.delocalization, basins.delocalization, atol=1e-5)
    assert molecule.all_electrons == pytest.approx(10)
    del data["basins"], data["all_electrons"]  # as written by 0.2.0
    assert project.unpack(data)[2] is None
    data["basins"] = {"electrons": [1.0]}
    with pytest.raises(ValueError):
        project.unpack(data)


def test_small_effective_charges_lack_cores():
    wfn = load("gaussian_hi_ecp.wfx")
    wfn.symbols[1], wfn.charges[1] = "Na", 1.0
    assert wfn.missing_cores() == []  # the file gives the core density
    wfn.core_centers = wfn.core_centers[:0]
    wfn.core_exponents = wfn.core_exponents[:0]
    wfn.core_coefficients = wfn.core_coefficients[:0]
    assert wfn.missing_cores() == [1]


def test_empty_core_density():
    with open(os.path.join(FOLDER, "h2o_def2svp.wfx"), encoding="utf-8") as handle:
        text = handle.read()
    name = "Additional Electron Density Function (EDF)"
    empty = "<Number of EDF Primitives>\n0\n</Number of EDF Primitives>"
    wfn = parse_wfx(f"{text}\n<{name}>\n{empty}\n</{name}>\n")
    assert wfn.density(np.zeros((1, 3)))[0] > 0


def test_infinite_numbers_in_a_project(water):
    data = project.pack(water[0], analyze(water[0]))
    data["missing_cores"] = [float("inf")]
    with pytest.raises(ValueError):
        project.unpack(data)


def test_large_core_potential():
    """Only the .wfx file of Gaussian has the core density; without it iodine has a
    hole at the nucleus, and no basin.
    """
    wfn = load("gaussian_hi_lanl2dz.wfx")
    basins = integrate(wfn, rays=200)
    assert wfn.missing_cores() == []
    np.testing.assert_allclose(basins.electrons, [1.052, 52.948], atol=5e-3)
    np.testing.assert_allclose(basins.laplacian, 0, atol=5e-3)
    for name in ("gaussian_hi_lanl2dz.wfn", "hi_lanl2dz.wfx"):
        bare = load(name)
        assert bare.electrons == pytest.approx(8) and bare.missing_cores() == [1]
        with pytest.raises(ValueError, match="core electrons"):
            integrate(bare, rays=50)


def test_laplacian_with_core_density(iodide):
    np.testing.assert_allclose(iodide[1].laplacian, 0, atol=5e-3)


def test_open_shell_of_gaussian():
    one, two = load("gaussian_ch3.wfx"), load("gaussian_ch3.wfn")
    for wfn in (one, two):
        assert [round(o.sum(), 6) for o in wfn.spin_occupations()] == [5, 4]
    points = np.random.default_rng(6).normal(size=(40, 3))
    np.testing.assert_allclose(one.density(points), two.density(points), rtol=1e-5)
    basins = integrate(one, rays=300)
    assert basins.electrons.sum() == pytest.approx(9, abs=5e-3)
    np.testing.assert_allclose(basins.charges[1:], basins.charges[1], atol=2e-3)


def test_threads(monkeypatch):
    """Their number changes nothing, and an error or a cancellation gets out of them."""
    wfn = load("h2o_631gd.wfn")
    seen = []
    several = integrate(wfn, rays=60, progress=lambda text, part: seen.append(part))
    assert all(0 <= part <= 1 for part in seen)
    monkeypatch.setattr(basins, "_THREADS", 1)
    single = integrate(wfn, rays=60)
    np.testing.assert_allclose(several.charges, single.charges, rtol=0, atol=1e-12)
    np.testing.assert_allclose(
        several.delocalization, single.delocalization, atol=1e-12
    )

    monkeypatch.setattr(basins, "_THREADS", 4)
    for allowed in (5, 60, 300, 600):
        calls = []

        def stop(calls=calls, allowed=allowed):
            calls.append(1)
            if len(calls) > allowed:
                raise KeyError("cancelled")

        wfn.before_chunk = stop
        with pytest.raises(KeyError):
            integrate(wfn, rays=60)


def test_laplacian_of_a_heavier_atom():
    """The 1s electrons of chlorine are too steep for the quadrature."""
    result = integrate(load("hcl.wfn"), rays=300)
    np.testing.assert_allclose(result.laplacian, 0, atol=2e-3)
    assert result.electrons.sum() == pytest.approx(18, abs=1e-3)


def test_hydrogen_without_a_maximum():
    """It must not take the electrons of its neighbour as well."""
    result = integrate(load("heh_sto.wfn"), rays=300)
    assert result.electrons.sum() == pytest.approx(2, abs=2e-3)
    assert result.electrons[0] > 1.95


def test_ratio_of_the_energy_densities_is_positive():
    """Far out, the virial theorem can give a positive V with Gaussian functions."""
    wfn = load("h2o_631gd.wfn")
    point = analyze(wfn).of_kind("BCP")[0]
    column = report.COLUMNS.index("|V|/G")
    before = report.row(wfn, point)[column]
    assert float(before) > 0
    point = SimpleNamespace(
        **{name: getattr(point, name) for name in dir(point) if name[0] != "_"}
    )
    point.potential = -point.potential
    assert report.row(wfn, point)[column] == before


def test_orbitals_on_the_grid():
    wfn = load("h2o_631gd.wfn")
    grid = basins._Grid(wfn, 0.6)
    i = grid.shape[0] // 2
    y, z = np.meshgrid(grid.axes[1], grid.axes[2], indexing="ij")
    points = np.stack([np.full(y.size, grid.axes[0][i]), y.ravel(), z.ravel()], axis=1)
    orbitals = wfn._orbitals(points, 1)[:4]
    for found, expected in zip(grid.plane(i), orbitals):
        np.testing.assert_allclose(found.reshape(len(found), -1).T, expected, atol=1e-7)


def test_density_grid_holds_few_orbitals_at_once(monkeypatch):
    """All orbitals of a plane together took gigabytes for 150 atoms."""
    wfn = load("benzene.wfn")
    grid = basins._Grid(wfn, 0.8)
    sizes = []
    plane = basins._Grid.plane

    def recorded(self, *args):
        found = plane(self, *args)
        sizes.append(len(found[0]))
        return found

    monkeypatch.setattr(basins._Grid, "plane", recorded)
    field = basins._Field(grid, lambda *_: None, lambda: None, [])
    assert len(wfn.occupations) == 21 and set(sizes) == {16, 5}
    i, j, k = (n // 2 for n in grid.shape)
    point = np.array([[grid.axes[0][i], grid.axes[1][j], grid.axes[2][k]]])
    found = field.rho.reshape(grid.shape)[i, j, k]
    np.testing.assert_allclose(found, wfn.density(point)[0], rtol=1e-5)


def test_shallow_non_nuclear_attractors():
    """Closely spaced NNAs with stiff ridges keep all electrons and symmetry."""
    from qtaim_analyzer.wavefunction import Wavefunction

    alpha, dist = 0.08, 5.0
    core, valence = (2 * 2.0 / np.pi) ** 0.75, (2 * alpha / np.pi) ** 0.75
    weight = 1.0 / np.sqrt(2 * (1 + np.exp(-0.5 * alpha * dist**2)))
    wfn = Wavefunction(
        ["Li", "Li"],
        [[0, 0, -2.5], [0, 0, 2.5]],
        [3.0, 3.0],
        [0, 0, 1, 1],
        [1, 1, 1, 1],
        [2.0, alpha, 2.0, alpha],
        [[core, 0, 0, 0], [0, 0, core, 0], [0, weight * valence, 0, weight * valence]],
        [2.0, 2.0, 2.0],
    )
    ncps = analyze(wfn).of_kind("NCP")
    assert [p.name for p in ncps] == ["NNA1", "NNA2"]
    maxima = [p.position for p in ncps]
    result = integrate(wfn, maxima, rays=300)
    assert result.electrons.sum() == pytest.approx(6.0, abs=3e-3)
    assert result.electrons[2] == pytest.approx(result.electrons[3], abs=2e-3)


def test_li2_real_non_nuclear_attractor_basins():
    """Real ORCA Li2 (RHF/6-311G(d)): symmetric Li basins and ~1.11 e in NNA1."""
    wfn = load("li2.wfn")
    ncps = analyze(wfn).of_kind("NCP")
    assert [p.name for p in ncps] == ["NNA1"]
    result = integrate(wfn, [p.position for p in ncps], rays=600)
    assert result.electrons[0] == pytest.approx(result.electrons[1], abs=1e-3)
    assert result.electrons[0] == pytest.approx(2.439, abs=5e-3)
    assert result.electrons[2] == pytest.approx(1.111, abs=5e-3)
    assert result.electrons.sum() == pytest.approx(5.988, abs=5e-3)
    assert np.abs(result.laplacian).max() < 0.01


def test_ecp_hollow_shell_capture_radius_clamp():
    """Hollow-shell ECP: d=2.50 finds a valid falling capture sphere; d=2.30 raises."""
    from qtaim_analyzer.wavefunction import Wavefunction

    alpha_m = 1.0 / (2.0 * 1.054**2)
    norm_p = 1.0 / np.sqrt((np.pi / (2 * alpha_m)) ** 1.5 / (4 * alpha_m))
    alpha_h = 2.0
    norm_h = (2 * alpha_h / np.pi) ** 0.75

    def make_mh(d):
        return Wavefunction(
            ["I", "H"],
            [[0.0, 0.0, 0.0], [0.0, 0.0, d]],
            [7.0, 1.0],
            [0, 0, 0, 1],
            [2, 3, 4, 1],
            [alpha_m, alpha_m, alpha_m, alpha_h],
            [
                [norm_p, 0, 0, 0],
                [0, norm_p, 0, 0],
                [0, 0, norm_p, 0],
                [0, 0, 0, norm_h],
            ],
            [2.0, 2.0, 2.0, 1.0],
        )

    ok = make_mh(2.50)
    assert ok.missing_cores() == [0]
    res = integrate(ok, rays=200)
    assert res.electrons.sum() == pytest.approx(7.0, abs=5e-3)
    assert np.abs(res.laplacian).max() < 0.02

    too_short = make_mh(2.30)
    assert too_short.missing_cores() == [0]
    with pytest.raises(ValueError, match="core electrons"):
        integrate(too_short, rays=100)


def test_field_exact_outside_grid_and_no_spurious_outer_crossings():
    """Points beyond _MARGIN use exact wavefunction values; no spurious outer crossings."""
    for name in ("li2.wfn", "h2o_631gd.wfn"):
        wfn = load(name)
        top = analyze(wfn)
        maxima = [p.position for p in top.of_kind("NCP")]
        field = basins._Field(
            basins._Grid(wfn, basins._SPACING), lambda *_: None, lambda: None, maxima
        )
        low = wfn.coords.min(axis=0) - basins._MARGIN - 0.5
        high = wfn.coords.max(axis=0) + basins._MARGIN + 0.5
        far = np.array(
            [[high[0], 0.0, 0.0], [0.0, low[1], 0.0], [0.0, 0.0, high[2]]]
        )
        np.testing.assert_allclose(field.density(far), wfn.density(far), rtol=1e-12)
        np.testing.assert_allclose(
            field._interpolated(far), wfn.gradient(far)[1], rtol=1e-12
        )
        centers = np.vstack([wfn.coords, *(np.reshape(m, (1, 3)) for m in maxima)])
        where = np.flatnonzero(
            np.concatenate([wfn.charges > 0, np.ones(len(maxima), dtype=bool)])
        )
        radii = basins._capture_radii(wfn, centers[where], basins._directions(128))
        crossings = basins._surfaces(
            field, centers[where], radii, basins._directions(600), lambda *_: None, lambda: None
        )
        assert all(len(c) <= 1 for rows in crossings for c in rows)


def test_shifted_hydrogen_maximum_basins():
    """Polar X-H with shifted H maximum captures the H basin cleanly."""
    from qtaim_analyzer.wavefunction import Wavefunction

    ac, ax, ah, oh = 50.0, 0.35, 2.5, 0.093
    nc, nx, nh = (2 * ac / np.pi) ** 0.75, (2 * ax / np.pi) ** 0.75, (2 * ah / np.pi) ** 0.75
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
    res = integrate(wfn, rays=200)
    assert res.electrons.sum() == pytest.approx(9.0, abs=5e-3)
    assert res.electrons[1] > 0.15
    assert np.abs(res.laplacian).max() < 0.01


def test_all_ghost_atoms_basins():
    """An all-ghost-atom wavefunction (0 real nuclei) does not crash integrate()."""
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
    res = integrate(wfn, rays=60)
    assert len(res.electrons) == 2
    np.testing.assert_allclose(res.electrons, 0.0)
    np.testing.assert_allclose(res.charges, 0.0)


def test_non_ecp_atom_without_maximum_gets_no_capture_sphere():
    """Non-ECP atoms without a local maximum (compressed HeH+, H2+ with NNA) steal 0 electrons."""
    from qtaim_analyzer.topology import _nuclear_maxima
    from qtaim_analyzer.wavefunction import Wavefunction

    # Compressed HeH+ (STO-3G scaled 0.9x, renormalized): H has no density maximum.
    heh = load("heh_sto.wfn")
    heh.coords = heh.coords * 0.9
    heh.coefficients = heh.coefficients / np.sqrt(heh._orbital_overlap(0, 0))
    nuc = _nuclear_maxima(heh)
    rad = basins._capture_radii(heh, nuc, basins._directions(128))
    assert rad[0] > 0.0 and rad[1] == 0.0
    res_heh = integrate(heh, rays=300)
    np.testing.assert_allclose(res_heh.electrons, [2.0, 0.0], atol=2e-3)
    np.testing.assert_allclose(res_heh.charges, [0.0, 1.0], atol=2e-3)
    assert np.abs(res_heh.laplacian).max() < 5e-3

    # Symmetric H2+ with a single merged non-degenerate NNA at the midpoint.
    alpha = 0.45
    norm = (2 * alpha / np.pi) ** 0.75
    overlap = np.exp(-0.5 * alpha * 2.0**2)
    coeff = norm / np.sqrt(2 * (1 + overlap))
    h2p = Wavefunction(
        ["H", "H"],
        [[0.0, 0.0, -1.0], [0.0, 0.0, 1.0]],
        [1.0, 1.0],
        [0, 1],
        [1, 1],
        [alpha, alpha],
        [[coeff, coeff]],
        [1.0],
    )
    top = analyze(h2p)
    maxima = [p.position for p in top.of_kind("NCP")]
    assert len(maxima) == 1
    centers = np.vstack([_nuclear_maxima(h2p), *maxima])
    rad_h2p = basins._capture_radii(h2p, centers, basins._directions(128))
    assert rad_h2p[0] == 0.0 and rad_h2p[1] == 0.0 and rad_h2p[2] > 0.0
    res_h2p = integrate(h2p, maxima, rays=300)
    np.testing.assert_allclose(res_h2p.electrons, [0.0, 0.0, 1.0], atol=2e-3)
    assert np.abs(res_h2p.laplacian).max() < 5e-3


def test_ecp_enclosed_by_ligand_shell_basins():
    """An ECP atom surrounded by ligands (M@C12) picks its own valence shell, not the ligands."""
    from qtaim_analyzer.topology import _nuclear_maxima
    from qtaim_analyzer.wavefunction import Wavefunction

    a_m = 1.0 / (2.0 * 0.55**2)
    norm_p = 1.0 / np.sqrt((np.pi / (2 * a_m)) ** 1.5 / (4 * a_m))
    phi_g = (1 + np.sqrt(5)) / 2
    ico = np.array(
        [
            [0, 1, phi_g], [0, -1, phi_g], [0, 1, -phi_g], [0, -1, -phi_g],
            [1, phi_g, 0], [-1, phi_g, 0], [1, -phi_g, 0], [-1, -phi_g, 0],
            [phi_g, 0, 1], [-phi_g, 0, 1], [phi_g, 0, -1], [-phi_g, 0, -1],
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
    assert wfn.missing_cores() == [0]
    rad = basins._capture_radii(wfn, _nuclear_maxima(wfn), basins._directions(128))
    assert 0.55 <= rad[0] <= 0.45 * 1.9 + 1e-12
    res = integrate(wfn, rays=120)
    assert res.electrons.sum() == pytest.approx(wfn.all_electrons, abs=2e-2)
    assert res.electrons[0] == pytest.approx(2.35, abs=0.1)
