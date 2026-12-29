"""The density and its derivatives, against ORCA's and Gaussian's own results."""

import csv
import os
import re

import numpy as np
import pytest

from qtaim_analyzer.wavefunction import WfnError, parse_wfn, read_wfn

FOLDER = os.path.join(os.path.dirname(__file__), "sample_outputs")
SYSTEMS = ["h2o_631gd", "h2o_ccpvqz", "benzene", "cubane", "water_dimer", "ch2_triplet"]


def text_of(name):
    with open(os.path.join(FOLDER, name), encoding="utf-8") as handle:
        return handle.read()


def load(name):
    return read_wfn(os.path.join(FOLDER, name + ".wfn"))


def molecular_grid(coords, radial=60, polar=24, azimuthal=48):
    """Points and weights of a Becke-partitioned product grid."""
    t, wt = np.polynomial.legendre.leggauss(radial)
    r, wr = (1 + t) / (1 - t), wt * 2 / (1 - t) ** 2
    u, wu = np.polynomial.legendre.leggauss(polar)
    f = 2 * np.pi * np.arange(azimuthal) / azimuthal
    s = np.sqrt(1 - u**2)
    sphere = np.stack(
        [
            np.outer(s, np.cos(f)),
            np.outer(s, np.sin(f)),
            np.outer(u, np.ones(azimuthal)),
        ],
        -1,
    ).reshape(-1, 3)
    ws = np.repeat(wu, azimuthal) * 2 * np.pi / azimuthal
    local = (r[:, None, None] * sphere).reshape(-1, 3)
    volume = (wr * r**2)[:, None] * ws
    apart = np.linalg.norm(coords[:, None] - coords[None], axis=2)
    points, weights = [], []
    for a, center in enumerate(coords):
        x = center + local
        dist = np.linalg.norm(x[:, None] - coords, axis=2)
        cell = np.ones_like(dist)
        for i in range(len(coords)):
            for j in range(len(coords)):
                if i != j:
                    mu = (dist[:, i] - dist[:, j]) / apart[i, j]
                    for _ in range(3):
                        mu = 1.5 * mu - 0.5 * mu**3
                    cell[:, i] *= 0.5 * (1 - mu)
        points.append(x)
        weights.append(volume.ravel() * cell[:, a] / cell.sum(axis=1))
    return np.concatenate(points), np.concatenate(weights)


@pytest.mark.parametrize(
    "name", ["h2o_631gd", "h2o_ccpvqz", "water_dimer", "ch2_triplet", "li2"]
)
def test_integrals_match_orca(name):
    """The integral of rho is the electron count, that of G ORCA's kinetic energy."""
    wfn = load(name)
    points, weights = molecular_grid(wfn.coords)
    rho, _, hessian, kinetic = wfn.derivatives(points)
    printed = float(
        re.search(r"Kinetic Energy\s*:\s*(\S+) Eh", text_of(name + ".out"))[1]
    )
    assert weights @ rho == pytest.approx(wfn.electrons, abs=1e-3)
    assert weights @ kinetic == pytest.approx(printed, rel=1e-4)
    # The Laplacian of a density that vanishes at infinity integrates to zero.
    assert weights @ np.trace(hessian, axis1=1, axis2=2) == pytest.approx(0, abs=0.05)


def test_density_matches_orca_molden_file():
    """Values evaluated from the .molden.input that orca_2mkl wrote for the same job."""
    rows = list(csv.DictReader(text_of("orca_molden_density.csv").splitlines()))
    for name in SYSTEMS:
        mine = [r for r in rows if r["system"] == name]
        assert len(mine) == 60
        points = np.array([[float(r[k]) for k in "xyz"] for r in mine])
        expected = np.array([float(r["rho"]) for r in mine])
        np.testing.assert_allclose(load(name).density(points), expected, rtol=1e-6)


@pytest.mark.parametrize(
    "name", ["gaussian_h2o_ccpvqz", "gaussian_ch2_triplet", "gaussian_water_dimer"]
)
def test_integrals_match_gaussian(name):
    wfn = load(name)
    points, weights = molecular_grid(wfn.coords)
    rho, _, _, kinetic = wfn.derivatives(points)
    printed = re.findall(r"KE= *(\S+)", text_of(name + ".log"))[-1]
    assert weights @ rho == pytest.approx(wfn.electrons, abs=1e-3)
    assert weights @ kinetic == pytest.approx(float(printed.replace("D", "E")), 1e-5)


@pytest.mark.parametrize(
    "name, core", [("gaussian_h2o_ccpvqz", [0]), ("gaussian_ch2_triplet", [0, 5])]
)
def test_values_match_cubegen(name, core):
    """cubegen leaves the 1s core out of the density, but not out of the Laplacian.

    The tolerance is tight enough to notice g functions in a wrong order.
    """
    rows = csv.DictReader(text_of("gaussian_cubegen.csv").splitlines())
    mine = [r for r in rows if r["system"] == name]
    assert len(mine) == 60
    points = np.array([[float(r[k]) for k in "xyz"] for r in mine])
    valence, expected = (
        np.array([float(r[k]) for r in mine]) for k in ("valence_rho", "laplacian")
    )
    wfn = load(name)
    laplacian = np.trace(wfn.derivatives(points)[2], axis1=1, axis2=2)
    np.testing.assert_allclose(laplacian, expected, rtol=5e-5)
    wfn.occupations[core] = 0.0
    np.testing.assert_allclose(wfn.density(points), valence, rtol=5e-5)


@pytest.mark.parametrize("name", ["h2o_ccpvqz", "ch2_triplet"])
def test_derivatives_match_finite_differences(name):
    wfn = load(name)
    rng = np.random.default_rng(3)
    points = wfn.coords[rng.integers(len(wfn.coords), size=200)] + rng.normal(
        size=(200, 3)
    )
    points = points[
        np.linalg.norm(points[:, None] - wfn.coords, axis=2).min(axis=1) > 0.4
    ]
    _, grad, hess, _ = wfn.derivatives(points)
    np.testing.assert_allclose(wfn.gradient(points)[1], grad, atol=1e-12)
    h = 1e-4
    for k, e in enumerate(np.eye(3) * h):
        slope = (wfn.density(points + e) - wfn.density(points - e)) / (2 * h)
        np.testing.assert_allclose(slope, grad[:, k], atol=1e-5)
        bend = (wfn.gradient(points + e)[1] - wfn.gradient(points - e)[1]) / (2 * h)
        np.testing.assert_allclose(bend, hess[:, k], atol=1e-4)


def test_missing_core_electrons_are_noticed():
    wfn = load("h2o_631gd")
    assert wfn.missing_cores() == []
    wfn.occupations[0] = 0.0  # the oxygen 1s orbital
    assert wfn.missing_cores() == [0]


def test_touching_assignment_columns():
    """From centre 100 on, the I3 columns have no blanks between them."""
    from qtaim_analyzer.wavefunction import _integers

    line = "CENTRE ASSIGNMENTS  " + " 99100101102"
    assert _integers([line], 4, 102).tolist() == [99, 100, 101, 102]
    line = "CENTRE ASSIGNMENTS  " + "100101102"
    assert _integers([line], 3, 102).tolist() == [100, 101, 102]


def test_damaged_files_are_refused():
    text = text_of("h2o_631gd.wfn")
    lines = text.splitlines()
    for broken in (
        "nothing",
        "\n".join(lines[: len(lines) // 2]),
        text.replace("TYPE ASSIGNMENTS      1", "TYPE ASSIGNMENTS     36", 1),
        "\n".join(x for k, x in enumerate(lines) if k != 3),
    ):
        with pytest.raises(WfnError):
            parse_wfn(broken)


def test_exponents_without_a_letter():
    from qtaim_analyzer.wavefunction import _REAL, _number

    text = " 0.12345678-100-0.50000000D-03 0.1234-100.5678 0.25+102"
    values = [_number(v) for v in _REAL.findall(text)]
    assert values == [0.12345678e-100, -0.5e-3, 0.1234, -100.5678, 0.25e102]


def test_wfx_values_must_be_finite():
    from qtaim_analyzer.wavefunction import parse_wfx

    text = text_of("gaussian_ch3.wfx")
    head, tail = text.split("<Primitive Exponents>", 1)
    first = tail.split()[0]
    with pytest.raises(WfnError, match="no numbers"):
        parse_wfx(head + "<Primitive Exponents>" + tail.replace(first, "NaN", 1))


def test_wfx_coefficients_must_be_finite():
    from qtaim_analyzer.wavefunction import parse_wfx

    head, tail = text_of("gaussian_ch3.wfx").split("</MO Number>", 1)
    first = tail.split()[0]
    with pytest.raises(WfnError, match="no numbers"):
        parse_wfx(head + "</MO Number>" + tail.replace(first, "NaN", 1))


@pytest.mark.parametrize("form", ["12.8f", "13.9f", "10.6f", "16.8E"])
@pytest.mark.parametrize("shift", [110.5, -110.5, 1000.5])
@pytest.mark.parametrize("axis", [0, 1, 2])
def test_atoms_far_from_the_origin(axis, shift, form):
    """From 100 bohr on, the coordinates have no blanks between them."""
    text = text_of("h2o_631gd.wfn")

    def move(match):
        values = [float(x) for x in match.group(2).split()]
        values[axis] += shift
        body = "".join(f"{x:{form}}" for x in values)
        return match.group(1) + body + match.group(3)

    moved = re.sub(r"(?m)^(.*CENTRE +\d+\) )(.{36})(  CHARGE.*)$", move, text)
    expected = parse_wfn(text).coords + shift * np.eye(3)[axis]
    wfn = parse_wfn(moved)
    np.testing.assert_allclose(wfn.coords, expected, atol=1e-5)
    assert wfn.charges.tolist() == [8, 1, 1]


@pytest.mark.parametrize(
    "line, expected",
    [
        ("   0.0 1.42 -0.89036525  CHARGE =  1.0", [0, 1.42, -0.89036525, 1]),
        ("  -110.50000000-110.50000000-110.50000000  charge=1.0", [-110.5] * 3 + [1]),
        ("   0.00000000  1.40000000 -0.89000000  1.0", [0, 1.4, -0.89, 1]),
        ("   0.00000000************ -0.89000000  CHARGE =  1.0", None),
        ("   0.00000000 -0.89000000  CHARGE =  1.0", None),
    ],
)
def test_forms_of_an_atom_line(line, expected):
    from qtaim_analyzer.wavefunction import _atom_values

    assert _atom_values(line) == expected


def test_empty_orbitals_do_not_hide_the_spins():
    wfn = load("ch2_triplet")
    alpha, beta = wfn.spin_occupations()
    for place in (0, 3, 5, 8):
        more = load("ch2_triplet")
        for name, value in (("occupations", 0.0), ("energies", 9.0)):
            setattr(more, name, np.insert(getattr(more, name), place, value))
        found = more.spin_occupations()
        np.testing.assert_allclose(np.delete(found[0], place), alpha)
        np.testing.assert_allclose(np.delete(found[1], place), beta)
        assert found[0][place] == found[1][place] == 0


def test_open_shell_natural_orbitals_do_not_split_unpaired_spin():
    from qtaim_analyzer.wavefunction import parse_wfx

    text = text_of("gaussian_ch3.wfx")
    occ = [1.999, 1.982, 1.980, 1.980, 0.991, 0.022, 0.020, 0.020, 0.006]
    block = "\n".join(f" {x:.12e}" for x in occ)
    text = re.sub(
        r"(<Molecular Orbital Occupation Numbers>\n).*?(\n</Molecular Orbital Occupation Numbers>)",
        rf"\g<1>{block}\2",
        text,
        flags=re.DOTALL,
    )
    for spin_tag in ("Unknown", "Alpha and Beta"):
        tagged = re.sub(
            r"(<Molecular Orbital Spin Types>\n).*?(\n</Molecular Orbital Spin Types>)",
            rf"\g<1>{(' ' + spin_tag + chr(10)) * 9}</Molecular Orbital Spin Types>",
            text,
            flags=re.DOTALL,
        )
        wfn = parse_wfx(tagged)
        assert wfn.spin_occupations() is None
    wfn.spins = None
    assert wfn.spin_occupations() is None


def test_two_electron_uhf_and_overflowed_core_energies():
    from qtaim_analyzer.wavefunction import Wavefunction

    norm_s = (2 * 0.5 / np.pi) ** 0.75
    h2_bs = Wavefunction(
        ["H", "H"],
        [[0, 0, -2.0], [0, 0, 2.0]],
        [1, 1],
        [0, 1],
        [1, 1],
        [0.5, 0.5],
        [[norm_s, 0.0], [0.0, norm_s]],
        [1.0, 1.0],
    )
    h2_bs.energies = np.array([-0.5, -0.5])
    alpha, beta = h2_bs.spin_occupations()
    assert alpha.tolist() == [1.0, 0.0] and beta.tolist() == [0.0, 1.0]

    # Orthogonal degenerate 2p_x / 2p_y triplet orbitals must not be split as singlet.
    norm_p = norm_s * np.sqrt(2.0)
    he_triplet = Wavefunction(
        ["He"],
        [[0, 0, 0]],
        [2],
        [0, 0],
        [2, 3],
        [0.5, 0.5],
        [[norm_p, 0.0], [0.0, norm_p]],
        [1.0, 1.0],
    )
    he_triplet.energies = np.array([-0.2, -0.2])
    assert he_triplet.spin_occupations() is None

    # Deep core 1s orbital energies overflowing F12.6 to ************ keep UHF spins.
    overflowed = re.sub(
        r"(MO\s+[16]\s+.*?ORB\. ENERGY =\s*)\S+",
        r"\1************",
        text_of("ch2_triplet.wfn"),
    )
    alpha, beta = parse_wfn(overflowed).spin_occupations()
    assert (alpha.sum(), beta.sum()) == (5.0, 3.0)


def test_wfn_and_wfx_format_variants():
    from qtaim_analyzer.wavefunction import _integers, parse_wfx

    # MO100 / MO***** / NO headers and integer CHARGE = 8
    water = (
        text_of("h2o_631gd.wfn")
        .replace("MO  5", "MO100")
        .replace("CHARGE =  8.0", "CHARGE =  8")
    )
    assert len(parse_wfn(water).occupations) == 5
    natural = re.sub(r"(?m)^MO\s", "NO ", text_of("h2o_631gd.wfn"))
    assert len(parse_wfn(natural).occupations) == 5

    # Full element names (GAMESS) and custom atom labels (Ha2, 1H)
    heh = re.sub(
        r"He\s*1", "HELIUM 1", re.sub(r"H\s+2", "HYDROGEN2", text_of("heh_sto.wfn"))
    )
    parsed = parse_wfn(heh)
    assert parsed.symbols == ["He", "H"] and parsed.missing_cores() == []

    # Space-separated Fortran *** overflow and malformed MO header exponents -> WfnError
    with pytest.raises(WfnError):
        _integers(["CENTRE ASSIGNMENTS    1  2 ***"], 3, 1000)
    with pytest.raises(WfnError):
        parse_wfn(
            text_of("h2o_631gd.wfn").replace(
                "OCC NO =   2.00000000", "OCC NO = 2.0D", 1
            )
        )
    with pytest.raises(WfnError):
        parse_wfn(
            text_of("h2o_631gd.wfn").replace(
                "ORB. ENERGY = -20.55519269", "ORB. ENERGY = 2.0D", 1
            )
        )

    # .wfx 3-digit letterless exponents, single-line tags, mixed-case closing tags, <Atomic Numbers>
    wfx = text_of("h2o_def2svp.wfx")
    wfx = re.sub(
        r"<Number of Nuclei>\s*3\s*</Number of Nuclei>",
        "<Number of Nuclei> 3 </number of nuclei>",
        wfx,
    )
    wfx = wfx.replace("O1", "8Ow").replace("H2", "1Ha").replace("H3", "HYDROGEN")
    match = re.search(
        r"(<Molecular Orbital Primitive Coefficients>.*?)(-?\d+\.\d+E[-+]\d+)",
        wfx,
        re.DOTALL,
    )
    wfx = wfx[: match.start(2)] + "0.123456789012-105" + wfx[match.end(2) :]
    parsed_wfx = parse_wfx(wfx)
    assert parsed_wfx.symbols == ["O", "H", "H"] and parsed_wfx.missing_cores() == []


def test_real_orca_100_plus_orbitals():
    text = text_of("pyrene_cation.wfn")
    assert "\nMO100 " in text
    wfn = parse_wfn(text)
    assert len(wfn.symbols) == 26
    assert len(wfn.occupations) == 105
    assert wfn.electrons == pytest.approx(105.0)
    alpha, beta = wfn.spin_occupations()
    assert (alpha.sum(), beta.sum()) == (pytest.approx(53.0), pytest.approx(52.0))


def test_symbol_pdb_labels_and_full_element_names():
    from qtaim_analyzer.wavefunction import _symbol

    assert _symbol("CA1", 6.0) == "C"
    assert _symbol("CD1", 6.0) == "C"
    assert _symbol("CE1", 6.0) == "C"
    assert _symbol("CO1", 6.0) == "C"
    assert _symbol("ND1", 7.0) == "N"
    assert _symbol("NE1", 7.0) == "N"
    assert _symbol("NH1", 7.0) == "N"
    assert _symbol("OG1", 8.0) == "O"
    assert _symbol("SG1", 16.0) == "S"
    assert _symbol("CA1", 20.0) == "Ca"
    assert _symbol("Os1", 8.0) == "Os"
    assert _symbol("I1", 7.0) == "I"
    assert _symbol("GADOLINIUM", 64.0) == "Gd"
    assert _symbol("NEODYMIUM", 60.0) == "Nd"
    assert _symbol("SAMARIUM", 62.0) == "Sm"
    assert _symbol("RADON", 86.0) == "Rn"
    assert _symbol("PLUTONIUM", 94.0) == "Pu"
    assert _symbol("CURIUM", 96.0) == "Cm"
    assert _symbol("CALIFORNIUM", 98.0) == "Cf"


def test_parser_edge_cases_and_empty_evaluation():
    from qtaim_analyzer.wavefunction import _atom_values, _integers, parse_wfx

    assert _integers(["CENTRE ASSIGNMENTS 100101102"], 3, 102).tolist() == [100, 101, 102]
    assert _atom_values("  100.12345678100.12345678 -0.89000000  1.0") == [
        100.12345678,
        100.12345678,
        -0.89,
        1.0,
    ]
    assert _atom_values("  1.E-05  0.0  0.0  CHARGE = 1.E+00") == [1e-5, 0.0, 0.0, 1.0]
    assert _atom_values("  0.  1.  2.  CHARGE = 8.") == [0.0, 1.0, 2.0, 8.0]

    wfn = load("h2o_631gd")
    empty = np.zeros((0, 3))
    assert wfn.density(empty).shape == (0,)
    rho, grad = wfn.gradient(empty)
    assert rho.shape == (0,) and grad.shape == (0, 3)
    rho, grad, hess, kin = wfn.derivatives(empty)
    assert (rho.shape, grad.shape, hess.shape, kin.shape) == (
        (0,),
        (0, 3),
        (0, 3, 3),
        (0,),
    )
    rho, lap, phi = wfn.values(empty)
    assert (rho.shape, lap.shape, phi.shape) == (
        (0,),
        (0,),
        (0, len(wfn.occupations)),
    )
    cr, cg, ch = wfn.core_derivatives(empty)
    assert (cr.shape, cg.shape, ch.shape) == ((0,), (0, 3), (0, 3, 3))

    # Negative natural orbital occupation must return None from spin_occupations.
    neg_wfn = load("h2o_631gd")
    neg_wfn.occupations = np.append(neg_wfn.occupations, -0.005)
    assert neg_wfn.spin_occupations() is None

    # ROHF occupation slightly below 1.0 must not yield negative beta occupation.
    rohf = load("h2o_631gd")
    rohf.occupations = np.array([2.0, 2.0, 2.0, 2.0, 0.999999])
    alpha, beta = rohf.spin_occupations()
    assert (beta >= 0.0).all()
    np.testing.assert_allclose(alpha + beta, rohf.occupations)

    # Empty virtual orbital with Unknown spin should not break occupied spin assignment.
    wfx = parse_wfx(text_of("gaussian_ch3.wfx"))
    assert wfx.energies is not None and len(wfx.energies) == len(wfx.occupations)
    wfx.occupations = np.append(wfx.occupations, 0.0)
    wfx.spins = list(wfx.spins) + ["?"]
    alpha, beta = wfx.spin_occupations()
    assert (alpha.sum(), beta.sum()) == (pytest.approx(5.0), pytest.approx(4.0))

    # WFX nuclear names with spaces and lowercase gto keyword.
    spaced = (
        text_of("h2o_def2svp.wfx")
        .replace("O1", "O 1")
        .replace("H2", "H 2")
        .replace("H3", "H 3")
        .replace("<Keywords>\n GTO\n</Keywords>", "<Keywords>\n gto,\n</Keywords>")
    )
    parsed = parse_wfx(spaced)
    assert parsed.symbols == ["O", "H", "H"]

    # Non-positive exponents and zero-count headers raise WfnError.
    bad_exp = re.sub(
        r"(EXPONENTS\s+)([0-9]+\.[0-9]+[DdEe][+-]\d+)",
        r"\1-\2",
        text_of("h2o_631gd.wfn"),
        count=1,
    )
    assert bad_exp != text_of("h2o_631gd.wfn")
    with pytest.raises(WfnError):
        parse_wfn(bad_exp)
    zero_prim = re.sub(r"\d+\s+PRIMITIVES", "0 PRIMITIVES", text_of("h2o_631gd.wfn"), count=1)
    with pytest.raises(WfnError):
        parse_wfn(zero_prim)

