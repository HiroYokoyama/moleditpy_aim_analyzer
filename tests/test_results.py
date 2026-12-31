"""Result files and cube files, which all wavefunction analyzers read with the same code."""

import json
import os

import numpy as np
import pytest

from qtaim_analyzer.results import (
    Results,
    has_orbitals,
    is_result_file,
    load_results,
    read_cube,
    read_cube_pair,
    save_results,
    spacing_text,
)
from qtaim_analyzer.wavefunction import BOHR_TO_ANGSTROM, WfnError, read_wfn

FOLDER = os.path.join(os.path.dirname(__file__), "sample_outputs")


@pytest.mark.parametrize(
    "name", ["h2o_631gd.wfn", "gaussian_hi_ecp.wfx", "gaussian_ch3.wfx"]
)
def test_a_wavefunction_survives_a_result_file(name, tmp_path):
    wfn = read_wfn(os.path.join(FOLDER, name))
    grid = np.random.default_rng(1).normal(size=(3, 4, 5))
    results = Results({"wfn": wfn}, {"rho": grid}, {"settings": {"a": 0.1}}, "1.2.3")
    results.set_box(np.array([0.1, 0.2, 0.3]), 0.25)
    path = str(tmp_path / "results.npz")
    save_results(path, "Test", results)
    assert os.listdir(tmp_path) == ["results.npz"]
    loaded = load_results(path, "Test")
    assert loaded.version == "1.2.3" and loaded.options() == {"a": 0.1}
    assert np.allclose(loaded.array("rho", None, None, None), grid, rtol=1e-6)
    origin, spacing = loaded.box()
    assert origin.tolist() == [0.1, 0.2, 0.3] and spacing == 0.25
    again = loaded.wfn
    points = wfn.coords.mean(axis=0) + np.random.default_rng(2).normal(size=(20, 3))
    for new, old in zip(again.derivatives(points), wfn.derivatives(points)):
        assert np.array_equal(new, old)
    for key in ("symbols", "title", "spins", "alpha_electrons", "multiplicity"):
        assert getattr(again, key) == getattr(wfn, key), key
    assert again.missing_cores() == wfn.missing_cores()
    assert again.all_electrons == wfn.all_electrons


def test_unusable_result_files_are_refused(tmp_path):
    wfn = read_wfn(os.path.join(FOLDER, "h2o_631gd.wfn"))
    path = str(tmp_path / "results.npz")
    save_results(path, "Test", Results({"wfn": wfn}, {"rho": np.zeros((2, 2, 2))}))
    with pytest.raises(WfnError, match="results of the Test"):
        load_results(path, "Other")
    loaded = load_results(path, "Test")
    for name, shape in (("rho", (2, 2, 3)), ("rdg", (None,)), ("rho", (None,))):
        with pytest.raises(WfnError):
            loaded.array(name, *shape)
    with pytest.raises(WfnError):
        loaded.box()

    with np.load(path) as archive:
        content = {key: archive[key] for key in archive.files}

    def refused(match, **changes):
        changed = str(tmp_path / "changed.npz")
        kept = {
            key: val for key, val in {**content, **changes}.items() if val is not None
        }
        np.savez(changed, **kept)
        with pytest.raises(WfnError, match=match):
            load_results(changed, "Test")

    header = json.loads(str(content["header"]))
    newer = np.array(json.dumps({**header, "format_version": 99}))
    refused("newer version", header=newer)
    refused("not a result file", header=None)
    refused("not a result file", **{"wfn.coords": None})
    refused("cannot be read", **{"wfn.coords": np.zeros((1, 3))})
    refused("cannot be read", **{"wfn.centers": content["wfn.centers"] + 9})
    # A pickled object could run code when it is read.
    refused("cannot be read", **{"wfn.coords": np.array([{}], dtype=object)})
    whole = (tmp_path / "results.npz").read_bytes()
    for text in (b"", b"no archive", whole[:2000]):
        broken = tmp_path / "broken.npz"
        broken.write_bytes(text)
        with pytest.raises(WfnError):
            load_results(str(broken), "Test")
    with pytest.raises(OSError):
        load_results(str(tmp_path / "missing.npz"), "Test")


def test_a_failed_save_keeps_the_old_file(tmp_path):
    path = tmp_path / "results.npz"
    path.write_bytes(b"old")
    wfn = read_wfn(os.path.join(FOLDER, "h2o_631gd.wfn"))
    with pytest.raises(TypeError):
        save_results(str(path), "Test", Results({"wfn": wfn}, data={"x": object()}))
    assert path.read_bytes() == b"old" and os.listdir(tmp_path) == ["results.npz"]


def cube_text(values, steps=(0.2, 0.3, 0.4), atoms=None, sign=1, extra="", dset=""):
    atoms = atoms or ["8 0.0 0.0 0.0 0.1", "1 1.0 0.0 1.4 1.2"]
    lines = ["title", "comment", f"{len(atoms) * (-1 if dset else 1)} -1 -2 -3 {extra}"]
    for axis, (n, step) in enumerate(zip(values.shape, steps)):
        lines.append(
            f"{sign * n} " + " ".join(str(step * (axis == k)) for k in range(3))
        )
    lines += [*atoms, *([dset] if dset else [])]
    lines += ["  ".join(f"{v:.6E}" for v in row) for row in values.reshape(-1, 5)]
    return "\n".join(lines) + "\n"


def write(tmp_path, name, text):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return str(path)


def test_cube_files(tmp_path):
    values = np.linspace(-1, 1, 30).reshape(2, 3, 5)
    cube = read_cube(write(tmp_path, "a.cube", cube_text(values)))
    assert np.allclose(cube.values, values, atol=1e-6)
    assert cube.origin.tolist() == [-1, -2, -3]
    assert np.allclose(cube.spacing, [0.2, 0.3, 0.4])
    assert spacing_text(cube.spacing) == "0.20 × 0.30 × 0.40"
    assert cube.atoms.symbols == ["O", "H"] and not has_orbitals(cube.atoms)
    assert cube.atoms.charges.tolist() == [8, 1]  # the file says 0 for O
    assert np.allclose(cube.atoms.coords[1], [0, 1.4, 1.2])
    same = read_cube(write(tmp_path, "b.cube", cube_text(values, (0.2,) * 3)))
    assert same.spacing == pytest.approx(0.2) and spacing_text(same.spacing) == "0.20"
    orbital = read_cube(write(tmp_path, "c.cube", cube_text(values, dset="1 21")))
    assert np.allclose(orbital.values, values, atol=1e-6)
    angstrom = read_cube(write(tmp_path, "d.cube", cube_text(values, sign=-1)))
    assert np.allclose(angstrom.origin * BOHR_TO_ANGSTROM, [-1, -2, -3])


def test_unusable_cube_files_are_refused(tmp_path):
    values = np.linspace(-1, 1, 30).reshape(2, 3, 5)
    good = cube_text(values)
    for text, match in (
        (good[:-20], "incomplete"),
        ("", "not a readable"),
        (good.replace("1.000000E+00", "NaN"), "not numbers"),
        (good.replace("0.3 0.0", "0.3 0.1"), "not parallel"),
        (cube_text(values, extra="2"), "several values"),
        (cube_text(values, dset="2 21 22"), "several values"),
        (cube_text(values, atoms=["999 0.0 0.0 0.0 0.1"]), "unknown element"),
    ):
        with pytest.raises(WfnError, match=match):
            read_cube(write(tmp_path, "bad.cube", text))


def test_the_two_cubes_are_told_apart(tmp_path):
    values = np.linspace(-1, 1, 30).reshape(2, 3, 5)
    sign = write(tmp_path, "sign.cube", cube_text(values))
    rdg = write(tmp_path, "rdg.cube", cube_text(np.abs(values)))
    for order in ((sign, rdg), (rdg, sign)):
        first, second = read_cube_pair(order, "RDG")
        assert first.values.min() >= 0 > second.values.min()
    other = write(tmp_path, "other.cube", cube_text(np.abs(values), (0.2, 0.3, 0.5)))
    for paths, match in (
        ((sign,), "Two cube files"),
        ((sign, sign), "must hold RDG"),
        ((rdg, rdg), "must hold RDG"),
        ((other, sign), "different grids"),
    ):
        with pytest.raises(WfnError, match=match):
            read_cube_pair(paths, "RDG")


def test_result_file_names():
    assert is_result_file("a.NPZ") and not is_result_file("a.wfn")
    assert not is_result_file(None)
