"""The window, with real PySide6 and an off-screen plotter."""

import json
import os
import re
import shutil
import sys
from types import SimpleNamespace
from unittest.mock import MagicMock

import numpy as np
import pytest

pytest.importorskip("PySide6")
pytest.importorskip("rdkit")
pv = pytest.importorskip("pyvista")

from rdkit import Chem

import qtaim_analyzer as plugin
from qtaim_analyzer import report

FOLDER = os.path.join(os.path.dirname(__file__), "sample_outputs")


class FakePlotter:
    def __init__(self):
        self.actors = {}

    def add_mesh(self, mesh, name, texture=None, **_kwargs):
        assert mesh.n_points > 0
        self.actors[name] = mesh
        if texture is not None:
            self.picture = texture.to_array()
        return MagicMock()

    def add_point_labels(self, points, texts, name, **_kwargs):
        assert len(points) == len(texts) > 0
        self.actors[name + "-labels"] = texts
        return MagicMock()

    def remove_actor(self, name, render=True):
        self.actors.pop(name, None)

    def render(self):
        pass


class FakeContext:
    def __init__(self):
        self.plotter = FakePlotter()
        self._current_molecule = None
        self.draw_calls = 0
        self.windows, self.menus, self.resets = {}, {}, []
        self.project, self.messages, self.modified = None, [], 0

    @property
    def current_molecule(self):
        return self._current_molecule

    @current_molecule.setter
    def current_molecule(self, mol):
        self._current_molecule = mol
        if mol is not None:
            self.draw_molecule_3d(mol)

    def register_document_reset_handler(self, callback):
        self.resets.append(callback)

    def register_save_handler(self, callback):
        self.save = callback

    def register_load_handler(self, callback):
        self.load = callback

    def get_current_file(self):
        return self.project

    def set_current_file(self, path):
        self.project = path

    def show_status_message(self, message, timeout=3000):
        self.messages.append(message)

    def mark_project_modified(self):
        self.modified += 1

    def add_menu_action(self, path, callback):
        self.menus[path] = callback

    def get_window(self, key):
        return self.windows.get(key)

    def register_window(self, key, window):
        self.windows[key] = window

    def get_main_window(self):
        return None

    def draw_molecule_3d(self, mol):
        """As the host does: everything goes, then the molecule is drawn anew."""
        self.draw_calls += 1
        self.plotter.actors.clear()
        self.plotter.actors["atoms"] = pv.Actor()

    def enter_3d_viewer_mode(self):
        pass

    def reset_3d_camera(self):
        pass


@pytest.fixture
def context(qapp):
    ctx = FakeContext()
    plugin.initialize(ctx)
    yield ctx
    for reset in ctx.resets:
        reset()


def open_file(ctx, path):
    ctx.menus["Analysis/Wavefunction/QTAIM Analyzer..."]()
    ctx.windows[plugin.WINDOW_ID].load_file(str(path))


def open_and_wait(ctx, qapp, name):
    open_file(ctx, os.path.join(FOLDER, name))
    window = ctx.windows[plugin.WINDOW_ID]
    calculate_and_wait(window, qapp)
    return window


def calculate_and_wait(window, qapp):
    assert window._worker is None and window.topology is None
    window.calculate_button.click()
    assert window._worker.wait(60000)
    qapp.processEvents()


def test_metadata():
    assert re.fullmatch(r"\d+\.\d+\.\d+", plugin.PLUGIN_VERSION)
    assert not hasattr(plugin, "run")  # the host would add a second menu entry


def test_registration(context):
    # FakeContext has no file opener or drop handler: using one would fail here.
    assert list(context.menus) == ["Analysis/Wavefunction/QTAIM Analyzer..."]
    assert len(context.resets) == 1


def test_open_draw_select_and_close(context, qapp):
    window = open_and_wait(context, qapp, "cubane.wfn")
    assert context.current_molecule.GetNumAtoms() == 16
    assert window.windowTitle() == f"QTAIM Analyzer (v{plugin.PLUGIN_VERSION})"
    assert context.current_molecule.GetNumBonds() == 20
    assert window.table.rowCount() == 27
    actors = context.plotter.actors
    assert set(actors) - {"atoms", "aim_atoms", "aim_sticks"} == {
        "aim_BCP",
        "aim_RCP",
        "aim_CCP",
        "aim_paths",
    }
    window.checks["paths"].setChecked(False)
    assert "aim_paths" not in actors
    window.table.selectRow(3)
    assert "aim_selected" in actors
    window.close()
    assert set(actors) == {"atoms"}


def test_unreadable_file_is_reported(context, qapp, tmp_path, monkeypatch):
    from qtaim_analyzer import gui

    shown = []
    monkeypatch.setattr(gui.QMessageBox, "critical", lambda *a: shown.append(a[-1]))
    path = tmp_path / "bad.wfn"
    path.write_text("nothing here")
    open_file(context, str(path))
    assert "header" in shown[0]
    assert context.windows[plugin.WINDOW_ID]._worker is None


def test_closing_while_searching(context, qapp):
    open_file(context, os.path.join(FOLDER, "benzene.wfn"))
    context.windows[plugin.WINDOW_ID].calculate_button.click()
    context.windows[plugin.WINDOW_ID].close()
    qapp.processEvents()
    assert set(context.plotter.actors) == {"atoms"}


def test_settings_window(context, qapp):
    """Each change is drawn, kept and found again by the next window."""
    from qtaim_analyzer import settings

    window = open_and_wait(context, qapp, "water_dimer.wfn")
    actors = context.plotter.actors
    dashed = actors["aim_paths"].n_points
    window.open_settings()
    dialog = window.settings_dialog
    dialog.checks["dash_weak"].setChecked(False)
    assert actors["aim_paths"].n_points != dashed
    assert "aim_labels-labels" not in actors
    dialog.checks["label_BCP"].setChecked(True)
    assert actors["aim_labels-labels"] == [f"BCP{k}" for k in range(1, 6)]
    dialog.content.setCurrentIndex(dialog.content.findData("rho"))
    assert "0.022" in actors["aim_labels-labels"]
    dialog.spins["label_size"].setValue(30)
    window.checks["BCP"].setChecked(False)
    assert "aim_labels-labels" not in actors
    assert not os.path.exists(settings.SETTINGS_FILE)  # written once, on closing
    dialog.close()
    saved = settings.load_settings()
    assert (saved["label_size"], saved["label_content"]) == (30, "rho")
    assert saved["show_BCP"] is False and saved["dash_weak"] is False
    dialog.reset()
    assert window.settings["label_size"] == settings.DEFAULTS["label_size"]
    assert window.settings["show_BCP"] is False


def test_damaged_settings_fall_back_to_defaults():
    from qtaim_analyzer import settings

    bad = {
        "color_BCP": "red",
        "opacity": 7,
        "label_size": "big",
        "label_content": ["x"],
        "show_BCP": 1,
    }
    clean = settings.sanitize(bad)
    assert clean == {**settings.DEFAULTS, "opacity": 1.0}
    with open(settings.SETTINGS_FILE, "w", encoding="utf-8") as handle:
        handle.write("{broken")
    assert settings.load_settings() == settings.DEFAULTS


def test_model_survives_host_redraw(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    actors = context.plotter.actors

    def look():
        atoms = actors["atoms"]
        return bool(atoms.GetVisibility()), atoms.GetProperty().GetOpacity()

    choice = window.model_choice
    names = [choice.itemText(k) for k in range(choice.count())]
    assert names == ["AIM model", "Normal", "Translucent", "Hidden"]
    assert choice.currentText() == "AIM model"
    assert look()[0] is False and {"aim_atoms", "aim_sticks"} <= set(actors)
    choice.setCurrentText("Normal")
    assert look() == (True, 1.0) and "aim_atoms" not in actors
    choice.setCurrentText("Translucent")
    assert look() == (True, 0.25)
    context.draw_molecule_3d(None)  # the host redraws: new actor, overlay gone
    assert look() == (True, 1.0) and "aim_BCP" not in actors
    window.follow_host()  # what the timer calls
    assert look() == (True, 0.25) and "aim_BCP" in actors
    choice.setCurrentText("Hidden")
    assert look()[0] is False and "aim_BCP" in actors
    assert "aim_atoms" not in actors
    choice.setCurrentText("AIM model")
    assert "aim_atoms" in actors
    assert window.timer.isActive()
    choice.setCurrentText("Translucent")
    window.close()
    assert look() == (True, 1.0) and not window.timer.isActive()
    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    again = context.windows[plugin.WINDOW_ID]
    assert again.model_choice.currentText() == "Translucent" and look() == (True, 0.25)


def test_another_molecule_ends_the_overlay(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    context.current_molecule = Chem.Mol()
    context.draw_molecule_3d(None)
    window.follow_host()
    assert set(context.plotter.actors) == {"atoms"}
    assert "another molecule" in window.status.text() and context.save() == {}
    assert window.table.rowCount() == 2  # still in memory


def test_another_molecule_during_the_search(context, qapp):
    open_file(context, os.path.join(FOLDER, "benzene.wfn"))
    window = context.windows[plugin.WINDOW_ID]
    window.calculate_button.click()
    water = context.current_molecule
    context.current_molecule = Chem.Mol()
    context.draw_molecule_3d(None)
    window.follow_host()
    assert window._worker.wait(60000)
    qapp.processEvents()
    assert set(context.plotter.actors) == {"atoms"}
    assert "another molecule" in window.status.text()
    assert context.modified == 0 and context.save() == {}
    context.current_molecule = water  # the result came meanwhile
    window.follow_host()
    assert "consistent" in window.status.text() and context.modified == 1
    assert "aim_BCP" in context.plotter.actors and context.save()["results"]


def test_progress_and_cancel(context, qapp):
    window = open_and_wait(context, qapp, "water_dimer.wfn")
    status, modified = window.status.text(), context.modified
    assert window.calculate_button.text() == "Recalculate"
    window.atoms_check.setChecked(True)
    window.calculate_button.click()
    worker, progress = window._worker, window._progress
    stages = []
    worker.progress.connect(lambda *args: stages.append(args))
    progress.forceShow()
    assert progress.isVisible() and not window.calculate_button.isEnabled()
    progress.canceled.emit()  # what the Cancel button does
    assert worker.wait(5000)
    qapp.processEvents()
    assert window._worker is None and window._progress is None
    assert window.calculate_button.isEnabled() and window.open_button.isEnabled()
    # The earlier results are still there and nothing was taken over.
    assert window.table.rowCount() == 5 and window.status.text() == status
    assert context.modified == modified and "cancelled" in context.messages[-1]
    assert window.wfn.before_chunk is None

    window.calculate_button.click()  # and it can be started again
    window._worker.progress.connect(lambda *args: stages.append(args))
    assert window._worker.wait(60000)
    qapp.processEvents()
    assert window._progress is None and context.modified == modified + 1
    assert all(text and 0 <= percent <= 100 for text, percent in stages)
    assert any("surfaces" in text for text, _ in stages)
    assert window.calculate_button.text() == "Recalculate"
    open_file(
        context, os.path.join(FOLDER, "h2o_631gd.wfn")
    )  # everything is open again
    assert window.points_check.isEnabled() and window.atoms_check.isEnabled()
    assert window.points_check.isChecked() and not window.atoms_check.isChecked()
    window.calculate_button.click()
    window._worker.progress.connect(lambda *args: stages.append(args))
    assert window._worker.wait(60000)
    qapp.processEvents()
    assert all(text and 0 <= percent <= 100 for text, percent in stages)


def test_cancel_before_the_first_result(context, qapp):
    open_file(context, os.path.join(FOLDER, "cubane.wfn"))
    window = context.windows[plugin.WINDOW_ID]
    status = window.status.text()
    window.calculate_button.click()
    worker = window._worker
    window._progress.canceled.emit()
    assert worker.wait(5000)
    qapp.processEvents()
    assert window.topology is None and window.table.rowCount() == 0
    assert window.status.text() == status and list(context.save()) == ["wfn"]


def test_opening_does_not_calculate(context, qapp):
    context.menus["Analysis/Wavefunction/QTAIM Analyzer..."]()
    window = context.windows[plugin.WINDOW_ID]
    assert not window.calculate_button.isEnabled()
    assert context.save() == {}  # nothing open, and no molecule either
    window.load_file(os.path.join(FOLDER, "h2o_631gd.wfn"))
    assert window._worker is None and window.table.rowCount() == 0
    assert {"aim_atoms", "aim_sticks"} <= set(context.plotter.actors)
    assert "Calculate" in window.status.text()
    assert list(context.save()) == ["wfn"]


def reload(context, qapp, state, molecule):
    """Open a project with *state* and *molecule*, through JSON as the host does."""
    context.windows[plugin.WINDOW_ID].close()
    context.load(json.loads(json.dumps(state)))
    context.current_molecule = molecule  # restored after the handler has run
    qapp.processEvents()
    return context.windows[plugin.WINDOW_ID]


def test_project_keeps_the_results(context, qapp, tmp_path):
    copied = tmp_path / "dimer.wfn"
    shutil.copy(os.path.join(FOLDER, "water_dimer.wfn"), copied)
    window = open_and_wait(context, qapp, copied)
    assert context.modified == 1  # calculated

    def cells():
        table = window.table
        return [
            [table.item(r, c).text() for c in range(table.columnCount())]
            for r in range(table.rowCount())
        ]

    before, status, state = cells(), window.status.text(), context.save()
    molecule = context.current_molecule
    copied.unlink()  # the results do not need the file
    window = reload(context, qapp, state, molecule)
    assert window._worker is None and context.modified == 1
    assert cells() == before and window.status.text() == status
    assert {"aim_BCP", "aim_paths", "aim_atoms"} <= set(context.plotter.actors)
    again = context.save()
    assert again["wfn"] == state["wfn"]
    assert len(again["results"]["points"]) == len(state["results"]["points"])

    # The atoms do need it.
    assert window.points_check.isChecked() and not window.atoms_check.isChecked()
    window.atoms_check.setChecked(True)
    from qtaim_analyzer import gui

    shown = []
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(gui.QMessageBox, "critical", lambda *a: shown.append(a[-1]))
        window.calculate_button.click()
    assert shown and window.table.rowCount() == 5
    shutil.copy(os.path.join(FOLDER, "water_dimer.wfn"), copied)
    window.calculate_button.click()
    assert window._worker.wait(60000)
    qapp.processEvents()
    assert cells() == before and window.basins is not None


def test_project_with_unusable_state(context, qapp, tmp_path, monkeypatch):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    state, water = context.save(), context.current_molecule

    # Damaged results: the file is opened instead.
    for damage in ({"format": 99}, {"points": [{}]}, {"coords": [[1, 2]]}):
        broken = {**state, "results": {**state["results"], **damage}}
        window = reload(context, qapp, broken, water)
        assert window.topology is None and "Calculate" in window.status.text()
        assert "cannot be read" in window.status.text()
        assert context.save() == broken  # saving again loses nothing
    context.current_molecule = Chem.MolFromSmiles("C")
    assert context.save() == {}  # they belong to the water molecule
    context.current_molecule = water
    calculate_and_wait(window, qapp)
    assert context.save()["results"]["format"] == state["results"]["format"]
    broken["wfn"] = str(tmp_path / "gone.wfn")
    monkeypatch.setattr(plugin.gui.QMessageBox, "critical", lambda *_: None)
    reload(context, qapp, broken, water)
    assert context.save() == broken  # not even without the file

    # No results, moved with the project, and another molecule by now.
    shutil.copy(os.path.join(FOLDER, "cubane.wfn"), tmp_path / "moved.wfn")
    context.project = str(tmp_path / "a.pmeprj")
    moved = {"wfn": str(tmp_path / "gone" / "moved.wfn")}
    window = reload(context, qapp, moved, water)
    assert "does not hold" in window.status.text()
    assert context.current_molecule is water
    assert context.save() == moved  # the entry of the project is not lost

    reload(context, qapp, {"wfn": str(tmp_path / "missing.wfn")}, water)
    assert "missing.wfn was not found" in context.messages[-1]
    for damaged in (None, [], {}, {"wfn": 3}):
        context.load(damaged)


def map_and_wait(window, qapp):
    window.map_window.draw_button.click()
    assert window._worker.wait(60000)
    qapp.processEvents()
    window.map_window.canvas.draw()  # raises here what a queued redraw would hide


def test_map_before_and_after_the_search(context, qapp, tmp_path, monkeypatch):
    from qtaim_analyzer import gui, map_window

    context.menus["Analysis/Wavefunction/QTAIM Analyzer..."]()
    window = context.windows[plugin.WINDOW_ID]
    assert not window.map_button.isEnabled()
    window.load_file(os.path.join(FOLDER, "benzene.wfn"))
    window.map_button.click()
    view = window.map_window
    assert view.section is None and view.mesh() is None
    view.spins["map_size"].setValue(50)
    map_and_wait(window, qapp)
    assert max(view.section.rho.shape) == 50 and window.topology is None
    assert "∇²ρ, plane through C" in view.figure.axes[0].get_title()
    assert len(view.figure.axes[0].texts) == 12  # every atom lies in the plane
    assert len(view.figure.axes[0].lines) == 1  # the dots of the atoms

    calculate_and_wait(window, qapp)
    assert (
        len(view.figure.axes[0].lines) == 24 + 13 + 1
    )  # half paths, BCPs and RCP, atoms
    view.checks["map_paths"].setChecked(False)
    assert len(view.figure.axes[0].lines) == 13 + 1
    view.quantity.setCurrentIndex(view.quantity.findData("rho"))
    assert view.figure.axes[0].get_title().startswith("ρ")
    view.offset.setValue(1.0)
    map_and_wait(window, qapp)
    assert "+1.00" in view.figure.axes[0].get_title()
    assert not view.figure.axes[0].lines and not view.figure.axes[0].texts
    assert window.settings["map_quantity"] == "rho"

    actors = context.plotter.actors
    view.in_3d.setChecked(True)
    mesh = actors["aim_map"]
    corners = view.section.points[[0, 0, -1, -1], [0, -1, -1, 0]] * 0.529177210903
    assert np.allclose(mesh.points, corners)
    context.draw_molecule_3d(None)  # the host redraws
    window.follow_host()
    assert "aim_map" in actors

    for call, name in ((view.export_csv, "m.csv"), (view.save_image, "m.png")):
        target = str(tmp_path / name)
        monkeypatch.setattr(
            map_window.QFileDialog, "getSaveFileName", lambda *a, t=target: (t, "")
        )
        call()
        assert os.path.getsize(target) > 1000
        with open(target, "rb") as handle:  # in the table and in the image
            assert b"QTAIM Analyzer v" + plugin.PLUGIN_VERSION.encode() in handle.read()
    failed = []
    monkeypatch.setattr(gui.QMessageBox, "critical", lambda *a: failed.append(a[-1]))
    monkeypatch.setattr(
        map_window.QFileDialog, "getSaveFileName",
        lambda *a: (str(tmp_path / "no" / "m.csv"), ""),
    )  # fmt: skip
    view.export_csv()
    assert len(failed) == 1

    view.close()
    assert "aim_map" not in actors and "aim_BCP" in actors
    window.map_button.click()  # the same map is still there
    assert window.map_window is view and view.section is not None


def test_map_follows_the_selected_point(context, qapp):
    window = open_and_wait(context, qapp, "cubane.wfn")
    window.map_button.click()
    view = window.map_window
    view.use_selected_point()
    assert "Select a critical point" in view.status.text()
    window.table.selectRow(5)
    point = window.topology.points[5]
    view.point_button.click()
    atoms = [combo.currentIndex() for combo in view.atoms]
    assert set(point.atoms) <= set(atoms) and len(set(atoms)) == 3


def test_map_ends_with_its_molecule(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.map_button.click()
    window.map_window.spins["map_size"].setValue(40)
    window.map_window.in_3d.setChecked(True)
    map_and_wait(window, qapp)
    assert "aim_map" in context.plotter.actors
    window.load_file(os.path.join(FOLDER, "cubane.wfn"))
    assert window.map_window is None and "aim_map" not in context.plotter.actors
    window.map_button.click()
    assert window.map_window.atoms[0].count() == 16
    context.current_molecule = Chem.Mol()
    context.draw_molecule_3d(None)
    window.follow_host()
    assert window.map_window is not None  # hidden in the 3D view only
    assert set(context.plotter.actors) == {"atoms"}


def test_cancelled_map_leaves_the_earlier_one(context, qapp):
    window = open_and_wait(context, qapp, "cubane.wfn")
    window.map_button.click()
    view = window.map_window
    view.spins["map_size"].setValue(40)
    map_and_wait(window, qapp)
    before = view.section
    view.spins["map_size"].setValue(500)
    view.draw_button.click()
    worker = window._worker
    window.calculate_button.click()  # one at a time
    assert window._worker is worker
    window._progress.canceled.emit()
    assert worker.wait(5000)
    qapp.processEvents()
    assert view.section is before and window.wfn.before_chunk is None
    view.draw_button.click()
    window.close()  # while it calculates
    qapp.processEvents()
    assert set(context.plotter.actors) == {"atoms"}


def test_map_from_saved_results(context, qapp, tmp_path):
    copied = tmp_path / "dimer.wfn"
    shutil.copy(os.path.join(FOLDER, "water_dimer.wfn"), copied)
    open_and_wait(context, qapp, copied)
    window = reload(context, qapp, context.save(), context.current_molecule)
    window.map_button.click()
    window.map_window.spins["map_size"].setValue(40)
    map_and_wait(window, qapp)  # reads the file again
    assert window.map_window.section is not None and window.table.rowCount() == 5


def test_integration_of_the_atoms(context, qapp, tmp_path, monkeypatch):
    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    window = context.windows[plugin.WINDOW_ID]
    assert window.points_check.isChecked() and not window.atoms_check.isChecked()
    window.points_check.setChecked(False)
    assert not window.calculate_button.isEnabled()  # nothing to calculate
    window.atoms_check.setChecked(True)
    calculate_and_wait(window, qapp)  # the points come first, although not asked for
    assert window.topology is not None and window.basins is None
    points = window.topology
    window.cancel()  # the points stay
    assert window._worker.wait(60000)
    qapp.processEvents()
    assert window.topology is points and window.basins is None
    window.calculate_button.click()  # now only the atoms
    assert window._worker.wait(60000)
    qapp.processEvents()
    assert window._worker is None and window.topology is points
    assert window.basins is not None and window.atom_table.rowCount() == 3
    assert window.tabs.currentWidget() is window.atom_table
    assert window.pair_table.rowCount() == 2  # H-H is below the limit
    assert "electrons found" in window.status.text()
    target = tmp_path / "atoms.csv"
    monkeypatch.setattr(
        plugin.gui.QFileDialog, "getSaveFileName", lambda *_: (str(target), "")
    )
    window.export_csv()
    lines = target.read_text().splitlines()
    assert (
        lines[0] == f"# Generated by MoleditPy QTAIM Analyzer v{plugin.PLUGIN_VERSION}"
    )
    assert lines[1] == "# Source: h2o_631gd.wfn"
    assert "of 10.0000 electrons found" in lines[2]
    assert lines[3].startswith("Atom,Electrons,Charge")
    state = json.loads(json.dumps(context.save()))
    molecule = context.current_molecule
    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    assert window.basins is None and window.atom_table.rowCount() == 0
    window = reload(context, qapp, state, molecule)
    assert window.basins is not None and window.atom_table.rowCount() == 3
    for check in (window.points_check, window.atoms_check):  # known from the project
        assert check.isChecked() and check.isEnabled()
    assert window.calculate_button.text() == "Recalculate"


def test_core_electrons_of_a_wfx_file_are_named(context, qapp):
    open_file(context, os.path.join(FOLDER, "gaussian_hi_ecp.wfx"))
    window = context.windows[plugin.WINDOW_ID]
    assert "26 and 28 core electrons" in window.file_label.text()
    calculate_and_wait(window, qapp)
    assert "lacks" not in window.status.text()


@pytest.mark.parametrize(
    "name, change, reason",
    [
        ("h2o_def2svp.wfn", None, "9.50 electrons, not a whole number"),
        ("h2o_def2svp.wfx", None, "9.50 electrons, but the file states 10"),
        ("h2o_def2svp.wfx", "whole", "9.00 electrons, but the file states 10"),
    ],
)
def test_missing_electrons_are_named(
    context, qapp, tmp_path, monkeypatch, name, change, reason
):
    """As in files of CASSCF singlets from orca_2aim, which lack occupied orbitals."""
    read = plugin.gui.read_wfn

    def incomplete(path):
        wfn = read(path)
        wfn.occupations = wfn.occupations.copy()
        wfn.occupations[-1] = 1.0 if change else 1.5
        return wfn

    open_file(context, os.path.join(FOLDER, name))
    window = context.windows[plugin.WINDOW_ID]
    assert "Warning" not in window.file_label.text()
    monkeypatch.setattr(plugin.gui, "read_wfn", incomplete)
    window.load_file(os.path.join(FOLDER, name))
    assert reason in window.file_label.text()
    calculate_and_wait(window, qapp)
    assert reason in window.status.text()
    target = tmp_path / "points.csv"
    monkeypatch.setattr(
        plugin.gui.QFileDialog, "getSaveFileName", lambda *_: (str(target), "")
    )
    window.export_csv()
    assert reason in target.read_text(encoding="utf-8").split("\nName,")[0]
    state = json.loads(json.dumps(context.save()))
    window = reload(context, qapp, state, context.current_molecule)
    assert reason in window.status.text()


def test_escape_ends_like_close(context, qapp):
    """Esc calls reject(), which does not always lead to a closeEvent."""
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.map_button.click()
    view = window.map_window
    map_and_wait(window, qapp)
    view.in_3d.setChecked(True)
    assert "aim_map" in context.plotter.actors
    view.reject()
    assert not view.isVisible() and "aim_map" not in context.plotter.actors
    window.atoms_check.setChecked(True)
    window.calculate_button.click()
    worker = window._worker
    window.reject()
    assert worker.isFinished() and window._worker is None and window._progress is None
    assert not window.isVisible() and not window.timer.isActive()
    assert set(context.plotter.actors) == {"atoms"}
    window.close()  # again does no harm
    qapp.processEvents()


def test_another_molecule_during_a_map(context, qapp):
    window = open_and_wait(context, qapp, "water_dimer.wfn")
    window.map_button.click()
    window.map_window.spins["map_size"].setValue(500)
    window.map_window.draw_button.click()
    worker = window._worker
    context.current_molecule = Chem.Mol()
    context.plotter.actors["atoms"] = MagicMock()
    window.follow_host()
    assert window._worker is worker  # it can be cancelled in its progress window
    window._progress.canceled.emit()
    assert worker.wait(5000)
    qapp.processEvents()
    assert window._worker is None and window.open_button.isEnabled()
    assert context.save() == {}
    context.current_molecule = None  # an empty view is not the molecule either
    assert context.save() == {}


def test_overwritten_file_is_not_mixed_with_the_results(
    context, qapp, tmp_path, monkeypatch
):
    copied = tmp_path / "water.wfn"
    shutil.copy(os.path.join(FOLDER, "h2o_631gd.wfn"), copied)
    open_file(context, copied)
    calculate_and_wait(context.windows[plugin.WINDOW_ID], qapp)
    window = reload(context, qapp, context.save(), context.current_molecule)
    text = copied.read_text()
    copied.write_text(text.replace("OCC NO =   2.0", "OCC NO =   1.0", 1))
    assert copied.read_text() != text
    status, shown = window.status.text(), []
    monkeypatch.setattr(
        plugin.gui.QMessageBox, "warning", lambda *a: shown.append(a[-1])
    )
    window.atoms_check.setChecked(True)
    window.calculate_button.click()
    assert window._worker is None and window.basins is None
    assert "another molecule or calculation" in shown[0]
    assert window.status.text() == status  # the results are still there


def drag(kind, paths, actions=None):
    """A drag event of files, and its data, which has to outlive it."""
    from PySide6.QtCore import QMimeData, QPoint, QPointF, Qt, QUrl
    from PySide6.QtGui import QDragEnterEvent, QDropEvent

    data = QMimeData()
    data.setUrls([QUrl.fromLocalFile(str(path)) for path in paths])
    actions = actions or Qt.DropAction.CopyAction | Qt.DropAction.MoveAction
    buttons, keys = Qt.MouseButton.LeftButton, Qt.KeyboardModifier.ShiftModifier
    if kind == "enter":
        event = QDragEnterEvent(QPoint(5, 5), actions, data, buttons, keys)
    else:
        event = QDropEvent(QPointF(5, 5), actions, data, buttons, keys)
    event.setDropAction(Qt.DropAction.MoveAction)  # what Shift proposes
    event.ignore()
    return event, data


def test_drop_a_file_on_the_window(context, qapp, tmp_path):
    from PySide6.QtCore import Qt

    context.menus["Analysis/Wavefunction/QTAIM Analyzer..."]()
    window = context.windows[plugin.WINDOW_ID]
    other = tmp_path / "notes.txt"
    other.write_text("x")
    upper = tmp_path / "WATER.WFN"
    shutil.copy(os.path.join(FOLDER, "h2o_631gd.wfn"), upper)

    for refused in ([other], [tmp_path], [tmp_path / "absent.wfn"], []):
        event, _data = drag("enter", refused)
        window.dragEnterEvent(event)
        assert not event.isAccepted()
    event, _data = drag("enter", [upper], Qt.DropAction.MoveAction)
    window.dragEnterEvent(event)
    assert not event.isAccepted()

    # On the table, which covers most of the window, the event has to reach the dialog.
    for kind in ("enter", "drop"):
        event, _data = drag(kind, [other, upper])
        qapp.sendEvent(window.table.viewport(), event)
        assert event.isAccepted()
        assert event.dropAction() == Qt.DropAction.CopyAction
    assert window.wfn is None  # only after the drop has ended
    qapp.processEvents()
    assert os.path.basename(window.path) == "WATER.WFN"
    assert context.current_molecule.GetNumAtoms() == 3

    window.calculate_button.click()
    event, _data = drag("enter", [upper])
    window.dragEnterEvent(event)
    assert not event.isAccepted()  # while calculating
    assert window._worker.wait(60000)
    qapp.processEvents()
    assert window.topology is not None


def test_a_file_becomes_a_new_document(context, qapp):
    from PySide6.QtWidgets import QWidget

    log = []

    class Host(QWidget):
        keep = False

        def __init__(self):
            super().__init__()
            self.state_manager = self.edit_actions_manager = self

        def check_unsaved_changes(self):
            log.append("ask")
            return not self.keep

        def clear_all(self, skip_check):
            assert skip_check  # it was asked already
            log.append("clear")
            context.current_molecule = None
            context.plotter.actors.clear()
            for reset in context.resets:
                reset()

        def reset_history(self):
            log.append(("history", context.current_molecule.GetNumAtoms()))

        def set_has_unsaved_changes(self, value):
            log.append(("unsaved", value))

        def update_window_title(self):
            log.append("title")

    host = Host()
    context.get_main_window = lambda: host
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    assert log == ["ask", "clear", ("history", 3), ("unsaved", False), "title"]
    assert window.isVisible() and window.timer.isActive()
    assert "aim_BCP" in context.plotter.actors

    host.keep = True  # Cancel in the question of the host
    del log[:]
    before = context.current_molecule
    window.load_file(os.path.join(FOLDER, "cubane.wfn"))
    assert log == ["ask"] and context.current_molecule is before
    assert window.topology is not None and "aim_BCP" in context.plotter.actors

    host.keep = False
    window.load_file(os.path.join(FOLDER, "cubane.wfn"))
    assert context.current_molecule.GetNumAtoms() == 16
    assert window.isVisible() and window.topology is None

    # A project that is being opened must not be emptied.
    del log[:]
    context.load({"wfn": os.path.join(FOLDER, "cubane.wfn")})
    qapp.processEvents()
    assert log == [] and context.current_molecule.GetNumAtoms() == 16

    host.clear_all(skip_check=True)  # File > New still closes the window
    assert not window.isVisible()
    window.setParent(None)


def test_atom_labels(context, qapp):
    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    window = context.windows[plugin.WINDOW_ID]
    actors = context.plotter.actors
    assert "aim_names-labels" not in actors
    window.open_settings()
    check = window.settings_dialog.checks["label_atoms"]
    check.setChecked(True)  # before anything is calculated
    assert actors["aim_names-labels"] == ["O1", "H2", "H3"]
    window.open_map()
    combo = window.map_window.atoms[0]
    assert [combo.itemText(k) for k in range(combo.count())] == ["O1", "H2", "H3"]
    window.close_map()
    calculate_and_wait(window, qapp)
    window.change_settings({"label_BCP": True})
    assert actors["aim_names-labels"] == ["O1", "H2", "H3"]
    assert actors["aim_labels-labels"] == ["BCP1", "BCP2"]
    check.setChecked(False)
    assert "aim_names-labels" not in actors and "aim_labels-labels" in actors
    check.setChecked(True)
    window.close()
    assert set(actors) == {"atoms"}
    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))  # kept
    assert "aim_names-labels" in actors


def test_unselect(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    actors, button = context.plotter.actors, window.unselect_button
    assert not button.isEnabled()
    window.table.selectRow(1)
    assert "aim_selected" in actors and button.isEnabled()
    button.click()
    assert "aim_selected" not in actors and not button.isEnabled()
    assert window.selected_point() is None and window.table.currentRow() == -1
    window.draw()
    assert "aim_selected" not in actors and "aim_BCP" in actors

    window.table.selectRow(0)  # the same row can be selected again
    assert "aim_selected" in actors and button.isEnabled()
    window.load_file(os.path.join(FOLDER, "cubane.wfn"))
    assert not button.isEnabled() and "aim_selected" not in actors


def move_atom(context, by):
    """As the 3D tools of the host do: in place, then drawn again."""
    conformer = context.current_molecule.GetConformer()
    position = conformer.GetAtomPosition(1)
    position.x += by
    conformer.SetAtomPosition(1, position)
    context.draw_molecule_3d(context.current_molecule)


def test_moved_atoms_hide_the_overlay_until_undone(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.integrate()
    assert window._worker.wait(60000)
    qapp.processEvents()
    before, status = Chem.Mol(context.current_molecule), window.status.text()
    drawn = set(context.plotter.actors)

    move_atom(context, 0.5)
    window.follow_host()
    window.table.selectRow(1)
    window.draw()
    assert set(context.plotter.actors) == {"atoms"}
    assert context.plotter.actors["atoms"].GetVisibility()
    assert "not where the file" in window.status.text() and context.save() == {}
    move_atom(context, 0.5)
    window.follow_host()
    window.table.clearSelection()

    context.current_molecule = before  # undo makes a new molecule
    context.draw_molecule_3d(before)
    window.follow_host()
    assert set(context.plotter.actors) == drawn
    assert window.status.text() == status and window.basins is not None
    assert context.save()["results"]["basins"]


def test_opacity_does_not_add_up(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.change_settings({"molecule": "translucent", "molecule_opacity": 0.25})
    actors = context.plotter.actors
    kept = actors["atoms"]
    for _ in range(3):
        actors["bonds"] = pv.Actor()
        actors["selection_highlight"] = mark = pv.Actor()
        mark.GetProperty().SetOpacity(0.3)
        window.note_molecule_actors()
        window.follow_host()
        window.draw()
        assert kept.GetProperty().GetOpacity() == 0.25
        assert mark.GetProperty().GetOpacity() == 0.3
    window.close()
    assert kept.GetProperty().GetOpacity() == 1.0


def test_settings_window_closes_with_the_main_window(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.open_settings()
    dialog = window.settings_dialog
    window.close()
    assert not dialog.isVisible()
    assert set(context.plotter.actors) == {"atoms"}


def test_cancel_after_the_end_of_the_search(context, qapp):
    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    window = context.windows[plugin.WINDOW_ID]
    window.atoms_check.setChecked(True)
    window.calculate_button.click()
    assert window._worker.wait(60000)  # its result is not delivered yet
    window.cancel()
    qapp.processEvents()
    assert window.topology is None and window._worker is None
    calculate_and_wait(window, qapp)  # the next one is not cancelled
    assert window.topology is not None
    assert window._worker is None or window._worker.wait(60000)


def test_selection_survives_the_integration(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.table.selectRow(1)
    window.integrate()
    assert window._worker.wait(60000)
    qapp.processEvents()
    assert window.basins is not None and window.table.currentRow() == 1
    assert "aim_selected" in context.plotter.actors


def test_file_dropped_on_a_closing_window(context, qapp, monkeypatch):
    from qtaim_analyzer import gui

    context.menus["Analysis/Wavefunction/QTAIM Analyzer..."]()
    window = context.windows[plugin.WINDOW_ID]
    path = os.path.join(FOLDER, "cubane.wfn")
    monkeypatch.setattr(gui, "dropped_file", lambda _event: path)
    window.dropEvent(MagicMock(possibleActions=lambda: gui.Qt.DropAction.CopyAction))
    window.close()
    qapp.processEvents()
    assert window.wfn is None and context.current_molecule is None


def test_settings_are_written_once_on_closing(context, qapp, monkeypatch):
    from qtaim_analyzer import settings

    written, save = [], settings.save_settings
    monkeypatch.setattr(
        settings, "save_settings", lambda *new: written.append(new) or save(*new)
    )
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.checks["RCP"].setChecked(False)
    window.open_settings()
    window.settings_dialog.spins["point_radius"].setValue(0.2)
    window.open_map()
    window.map_window.checks["map_fill"].setChecked(False)
    assert not written
    window.close()
    assert len(written) == 1
    saved = settings.load_settings()
    assert (saved["show_RCP"], saved["map_fill"]) == (False, False)
    assert saved["point_radius"] == 0.2
    context.menus["Analysis/Wavefunction/QTAIM Analyzer..."]()
    context.windows[plugin.WINDOW_ID].close()  # nothing changed
    assert len(written) == 1


def test_map_colors(context, qapp):
    from qtaim_analyzer import settings
    from qtaim_analyzer.map_window import level_colors

    chosen = {
        **settings.DEFAULTS, "color_map_positive": "#00ff00",
        "color_map_negative": "#ff00ff", "color_map_low": "#000000",
        "color_map_high": "#ff0000",
    }  # fmt: skip
    colors = level_colors("laplacian", chosen)
    assert np.allclose(colors[-1], (0, 0.6, 0)) and np.allclose(
        colors[0], (0.6, 0, 0.6)
    )
    assert colors[len(colors) // 2].min() > 0.85  # nearly white around zero
    colors = level_colors("rho", chosen)
    assert np.allclose(colors[[0, -1]], [(0, 0, 0), (1, 0, 0)])

    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.open_map()
    view = window.map_window
    view.checks["map_lines"].setChecked(True)
    view.spins["map_size"].setValue(40)
    map_and_wait(window, qapp)
    view.in_3d.setChecked(True)
    before = context.plotter.picture
    view.open_settings()
    view.settings_dialog.set_value("color_map_positive", "#00ff00")
    assert (context.plotter.picture != before).any()
    view.settings_dialog.set_value("color_map_lines", "#123456")
    edges = [c.get_edgecolor() for c in view.figure.axes[0].collections]
    assert any(
        np.allclose(e[0][:3], [0x12 / 255, 0x34 / 255, 0x56 / 255])
        for e in edges
        if len(e)
    )
    for key, value in (("lines", 1.5), ("paths", 3.0), ("points", 9.0), ("text", 14)):
        view.settings_dialog.spins["size_map_" + key].setValue(value)
    ax = view.figure.axes[0]
    assert any(1.5 in c.get_linewidth() for c in ax.collections)
    assert {t.get_fontsize() for t in ax.texts} == {14}
    assert 3.0 in {line.get_linewidth() for line in ax.lines}
    assert 9.0 in {line.get_markersize() for line in ax.lines}
    view.settings_dialog.reset()
    assert window.settings["color_map_positive"] == "#d6604d"
    assert window.settings["map_size"] == 40


def test_presets(context, qapp, monkeypatch):
    from qtaim_analyzer import settings, settings_window

    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.checks["RCP"].setChecked(False)
    window.open_settings()
    dialog, choice = window.settings_dialog, window.settings_dialog.preset_choice

    def save(name):
        monkeypatch.setattr(
            settings_window.QInputDialog, "getText", lambda *a, **k: (name, True)
        )
        dialog.save_preset()

    def choose(name):
        choice.setCurrentIndex(choice.findText(name))
        choice.activated.emit(choice.currentIndex())

    assert choice.currentText() == "Default" and not dialog.delete_button.isEnabled()
    dialog.set_value("color_BCP", "#123456")
    assert choice.currentIndex() == -1
    save("  My   paper ")
    dialog.spins["label_size"].setValue(30)
    save("Poster")
    assert [choice.itemText(k) for k in range(3)] == ["Default", "My paper", "Poster"]
    assert choice.currentText() == "Poster" and dialog.delete_button.isEnabled()

    choose("My paper")
    assert dialog.spins["label_size"].value() == window.settings["label_size"] == 16
    assert window.settings["color_BCP"] == "#123456"
    choose("Default")
    assert window.settings["color_BCP"] == settings.DEFAULTS["color_BCP"]
    assert window.settings["show_RCP"] is False  # chosen in the main window

    warned, answers = [], []
    monkeypatch.setattr(
        settings_window.QMessageBox, "warning", lambda *a: warned.append(a[-1])
    )
    monkeypatch.setattr(
        settings_window.QMessageBox, "question", lambda *a: answers.pop()
    )
    save("default")
    save("   ")
    assert len(warned) == 2 and set(window.presets) == {"My paper", "Poster"}
    buttons = settings_window.QMessageBox.StandardButton
    answers.append(buttons.No)
    save("Poster")  # keeps the old one
    assert window.presets["Poster"]["label_size"] == 30
    choose("My paper")
    answers.append(buttons.Yes)
    dialog.delete_preset()
    assert set(window.presets) == {"Poster"}
    assert window.settings["color_BCP"] == "#123456"

    window.close()
    context.menus["Analysis/Wavefunction/QTAIM Analyzer..."]()  # kept
    window = context.windows[plugin.WINDOW_ID]
    assert set(window.presets) == {"Poster"}
    window.open_settings()
    window.settings_dialog.apply_preset("Poster")
    assert window.settings["label_size"] == 30


def test_damaged_presets():
    from qtaim_analyzer import settings

    presets = {"a": {"label_size": 999, "x": 1}, "b": 3, "Default": {}, " ": {}}
    with open(settings.SETTINGS_FILE, "w", encoding="utf-8") as handle:
        json.dump({"presets": presets}, handle)
    loaded = settings.load_presets()
    assert list(loaded) == ["a"] and loaded["a"]["label_size"] == 72
    assert set(loaded["a"]) == set(settings.PRESET_KEYS)
    for text in ('{"presets": [1]}', "[]", "{broken"):
        with open(settings.SETTINGS_FILE, "w", encoding="utf-8") as handle:
            handle.write(text)
        assert settings.load_presets() == {}
        assert settings.load_settings() == settings.DEFAULTS


def test_grid_points_of_the_shorter_side(context, qapp):
    from PySide6.QtTest import QTest

    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.map_button.click()
    view = window.map_window
    short = view.spins["map_size_short"]
    view.spins["map_size"].setValue(60)

    def used():
        map_and_wait(window, qapp)
        assert max(view.section.rho.shape) == 60
        return min(view.section.rho.shape)

    gray = short.lineEdit().placeholderText()
    assert short.text() == "" and used() == int(gray)
    view.spins["map_size"].setValue(120)
    assert int(short.lineEdit().placeholderText()) > int(gray)
    view.spins["map_size"].setValue(60)
    short.stepUp()  # goes on from the gray number
    assert short.value() == int(gray) + 10
    short.selectAll()
    QTest.keyClicks(short, "25")
    assert window.settings["map_size_short"] == 25 and used() == 25
    short.selectAll()
    QTest.keyClicks(short, "3")
    short.interpretText()
    assert window.settings["map_size_short"] == 10
    short.clear()
    assert window.settings["map_size_short"] == 0 and used() == int(gray)


def test_map_atoms_labels_and_lines(context, qapp):
    from qtaim_analyzer.map_window import free_side

    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.map_button.click()
    view = window.map_window
    view.spins["map_size"].setValue(40)
    map_and_wait(window, qapp)

    def drawn():
        ax = view.figure.axes[0]
        dots = [x for x in ax.lines if x.get_gid() == "atoms"]
        return len(ax.texts), sum(len(x.get_xdata()) for x in dots)

    assert drawn() == (3, 3)
    filled = len(view.figure.axes[0].collections)
    view.checks["map_lines"].setChecked(True)  # off at first
    assert len(view.figure.axes[0].collections) == filled + 1
    view.checks["map_labels"].setChecked(False)
    assert drawn() == (0, 3) and window.settings["map_labels"] is False
    view.checks["map_atoms"].setChecked(False)
    assert drawn() == (0, 0)
    view.checks["map_labels"].setChecked(True)
    assert drawn() == (3, 0)

    line = np.array([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]])
    assert np.allclose(free_side(line, 0), [-1, 0])
    assert np.allclose(free_side(line, 1), [0.8, 0.8])  # between two neighbors
    assert np.allclose(free_side(line[:1], 0), [0.8, 0.8])


def test_window_names_the_version_that_calculated(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")

    def shown():
        return window.status.text().splitlines()[-1]

    assert shown() == f"Calculated with QTAIM Analyzer v{plugin.PLUGIN_VERSION}."
    window.topology.version = "0.6.0"
    window.show_result(window.topology)
    assert shown() == "Calculated with QTAIM Analyzer v0.6.0."
    window.topology.version = ""  # not noted before 0.6.0
    window.show_result(window.topology)
    assert shown().endswith("v0.5.0 or earlier.")

    basins = SimpleNamespace(version="0.7.1")
    window.topology.version = "0.6.0"
    text = report.calculated_with(window.topology, basins)
    assert "v0.6.0 (critical points) and v0.7.1 (atoms" in text


def test_recalculate(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    button = window.calculate_button

    def run():
        button.click()
        assert window._worker.wait(60000)
        qapp.processEvents()

    window.topology.version = "0.6.0"  # as from an older project
    window.atoms_check.setChecked(True)
    assert button.text() == "Calculate"  # only the atoms
    run()
    assert window.topology.version == "0.6.0" and window.basins is not None
    charges = window.basins.charges
    window.basins.version = "0.6.0"
    window.show_result(window.topology, window.basins)
    assert button.text() == "Recalculate" and button.isEnabled()

    old, modified = (window.topology, window.basins), context.modified
    button.click()
    worker = window._worker
    window._progress.canceled.emit()
    assert worker.wait(60000)
    qapp.processEvents()
    assert (window.topology, window.basins) == old and context.modified == modified

    run()
    assert window.topology is not old[0] and window.basins is not old[1]
    now = plugin.PLUGIN_VERSION
    assert (window.topology.version, window.basins.version) == (now, now)
    assert np.allclose(window.basins.charges, charges)
    assert window.atom_table.rowCount() == 3 and context.modified == modified + 1
    assert window.status.text().endswith(f"Calculated with QTAIM Analyzer v{now}.")

    # Only what is checked is repeated; the rest stays.
    topology, basins = window.topology, window.basins
    window.atoms_check.setChecked(False)
    assert button.text() == "Recalculate"
    run()
    assert window.topology is not topology and window.basins is basins
    assert window.atom_table.rowCount() == 3
    topology = window.topology
    window.points_check.setChecked(False)
    assert not button.isEnabled()
    window.atoms_check.setChecked(True)
    run()
    assert window.topology is topology and window.basins is not basins


def test_project_keeps_its_own_molecule(context, qapp):
    """Bond orders and charges changed since the file was opened are not lost."""
    open_and_wait(context, qapp, "h2o_631gd.wfn")
    state, molecule = context.save(), Chem.RWMol(context.current_molecule)
    molecule.GetBondWithIdx(0).SetBondType(Chem.BondType.DOUBLE)
    molecule.GetAtomWithIdx(0).SetFormalCharge(1)
    for saved in (state, {"wfn": state["wfn"]}):  # with results, and the file only
        window = reload(context, qapp, saved, molecule)
        assert context.current_molecule is molecule and window.is_shown()
        assert {"atoms", "aim_atoms"} <= set(context.plotter.actors)
        assert context.save()["wfn"] == state["wfn"]


def test_paths_of_another_system(context, qapp, tmp_path):
    project = str(tmp_path / "a.pmeprj")
    shutil.copy(os.path.join(FOLDER, "h2o_631gd.wfn"), tmp_path / "w.wfn")
    for path in ("C:\\work\\w.wfn", "/home/u/calc/w.wfn"):
        assert plugin._find_file(path, project) == str(tmp_path / "w.wfn")
        assert plugin._find_file(path, None) is None
    open_and_wait(context, qapp, "h2o_631gd.wfn")
    state = {**context.save(), "wfn": "/home/u/calc/gone.wfn"}
    reload(context, qapp, state, context.current_molecule)
    assert context.save()["wfn"] == "/home/u/calc/gone.wfn"


def test_result_that_arrives_while_atoms_are_moved(context, qapp):
    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    window = context.windows[plugin.WINDOW_ID]
    before = Chem.Mol(context.current_molecule)
    window.calculate_button.click()
    move_atom(context, 0.5)
    window.follow_host()
    assert window._worker.wait(60000)
    qapp.processEvents()
    assert window.table.rowCount() == 2
    assert "not where the file" in window.status.text()
    context.current_molecule = before
    context.draw_molecule_3d(before)
    window.follow_host()
    assert "Calculated with" in window.status.text()


def test_failures(context, qapp, monkeypatch):
    """A failure keeps the old results; none is told once nobody waits for it."""
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    shown, status = [], window.status.text()
    monkeypatch.setattr(
        plugin.gui.QMessageBox, "critical", lambda *a: shown.append(a[-1])
    )

    def fail(*_args, **_kwargs):
        raise ValueError("boom")

    monkeypatch.setattr(plugin.gui, "analyze", fail)
    for end in (lambda: None, window.cancel, window.close):
        window.calculate_button.click()
        assert window._worker.wait(60000)
        end()
        qapp.processEvents()
        assert window._worker is None and window.topology is not None
        assert window.status.text() == status
    assert len(shown) == 1 and "boom" in shown[0]


def test_old_objects_are_deleted(context, qapp):
    from PySide6.QtCore import QCoreApplication, QEvent
    from shiboken6 import isValid

    def delete():  # without a running event loop this has to be asked for
        QCoreApplication.sendPostedEvents(None, QEvent.Type.DeferredDelete)

    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    window = context.windows[plugin.WINDOW_ID]
    window.calculate_button.click()
    worker = window._worker
    assert worker.wait(60000)
    qapp.processEvents()
    delete()
    assert not isValid(worker) and window.topology is not None
    window.close()
    context.menus["Analysis/Wavefunction/QTAIM Analyzer..."]()
    delete()
    assert not isValid(window)
    assert context.windows[plugin.WINDOW_ID].isVisible()


def test_settings_that_cannot_be_written(context, qapp, monkeypatch, tmp_path):
    from qtaim_analyzer import settings

    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.checks["RCP"].setChecked(False)

    def refuse(*_args):
        raise PermissionError("read-only")

    with monkeypatch.context() as patch:
        patch.setattr(settings.os, "replace", refuse)
        window.save_settings()
    assert "could not be saved" in context.messages[-1]
    assert not os.listdir(tmp_path)
    window.close()  # tried again
    assert settings.load_settings()["show_RCP"] is False


def test_odd_settings_files():
    from qtaim_analyzer import settings

    def load(text, encoding="utf-8"):
        with open(settings.SETTINGS_FILE, "w", encoding=encoding) as handle:
            handle.write(text)
        return settings.load_settings()["label_size"]

    assert load('{"label_size": 1' + "0" * 400 + "}") == 72
    assert load('{"label_size": 20}', "utf-8-sig") == 20
    for damaged in ('{"label_size": NaN}', "[" * 200000):
        assert load(damaged) == settings.DEFAULTS["label_size"]


def test_map_image_without_an_ending(context, qapp, tmp_path, monkeypatch):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.open_map()
    drawn = window.map_window
    drawn.spins["map_size"].setValue(40)
    map_and_wait(window, qapp)
    gui = plugin.gui
    monkeypatch.setattr(
        gui.QFileDialog, "getSaveFileName", lambda *_: (str(tmp_path / "m"), "")
    )
    drawn.save_image()
    target = tmp_path / "m.png"
    assert target.read_bytes()[1:4] == b"PNG" and not (tmp_path / "m").exists()
    assert context.messages[-1].endswith("m.png")
    target.write_text("mine")
    asked, answers = [], gui.QMessageBox.StandardButton
    for answer in (answers.No, answers.Yes):
        assert target.read_text() == "mine"
        monkeypatch.setattr(
            gui.QMessageBox, "question", lambda *a, now=answer: asked.append(a) or now
        )
        drawn.save_image()
    assert len(asked) == 2 and target.read_bytes()[1:4] == b"PNG"


def test_map_of_atoms_on_a_line_says_where_it_is(context, qapp):
    window = open_and_wait(context, qapp, "gaussian_hi_ecp.wfx")
    window.open_map()
    drawn = window.map_window
    drawn.spins["map_size"].setValue(40)
    for offset, text in ((0.0, "holds that line"), (0.5, "parallel to that line")):
        drawn.offset.setValue(offset)
        map_and_wait(window, qapp)
        assert text in drawn.status.text()


def test_undone_before_the_next_look_at_the_view(context, qapp):
    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    window = context.windows[plugin.WINDOW_ID]
    before = Chem.Mol(context.current_molecule)
    window.calculate_button.click()
    move_atom(context, 0.5)
    window.follow_host()
    assert window._worker.wait(60000)
    context.current_molecule = before
    context.draw_molecule_3d(before)
    qapp.processEvents()  # the result comes before the timer
    assert "Calculated with" in window.status.text() and window._moved is None


def test_enter_presses_no_button(context, qapp):
    from PySide6.QtWidgets import QPushButton

    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.open_settings()
    window.open_map()
    window.map_window.open_settings()
    dialogs = (window, window.settings_dialog, window.map_window.settings_dialog)
    for dialog in dialogs:
        buttons = dialog.findChildren(QPushButton)
        buttons = [b for b in buttons if b.window() is dialog]
        assert buttons
        assert not any(b.isDefault() or b.autoDefault() for b in buttons)


def test_all_labels_are_drawn(context, qapp):
    """VTK would leave out those that overlap."""
    import pyvista

    window = open_and_wait(context, qapp, "cubane.wfn")
    plotter = pyvista.Plotter(off_screen=True, window_size=(300, 300))
    context.plotter = plotter
    window._add_labels("aim_names", window.wfn.coords, ["C1"] * 16)
    assert plotter.actors["aim_names-labels"].GetMapper().GetPlaceAllLabels()
    context.plotter = FakePlotter()
    plotter.close()


def test_long_file_names(context, qapp, tmp_path):
    from qtaim_analyzer.gui import shortened

    assert shortened("water.wfn") == "water.wfn"
    name = "a" * 100 + ".wfn"
    assert len(shortened(name)) == 50 and shortened(name).endswith("a.wfn")
    copied = tmp_path / name
    shutil.copy(os.path.join(FOLDER, "h2o_631gd.wfn"), copied)
    open_file(context, copied)
    window = context.windows[plugin.WINDOW_ID]
    assert name not in window.file_label.text()
    assert name in window.file_label.toolTip()


def test_windows_with_an_open_message_are_not_deleted(context, qapp, monkeypatch):
    from qtaim_analyzer import gui

    window = MagicMock()
    monkeypatch.setattr(
        gui.QApplication, "activeModalWidget", staticmethod(lambda: object())
    )
    gui.discard(window)
    window.deleteLater.assert_not_called()
    monkeypatch.setattr(
        gui.QApplication, "activeModalWidget", staticmethod(lambda: None)
    )
    gui.discard(window)
    window.deleteLater.assert_called_once()


def test_csv_without_an_ending(context, qapp, tmp_path, monkeypatch):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    monkeypatch.setattr(
        plugin.gui.QFileDialog,
        "getSaveFileName",
        lambda *_: (str(tmp_path / "points"), ""),
    )
    window.export_csv()
    assert (tmp_path / "points.csv").read_text(encoding="utf-8").startswith("# Gen")
    assert not (tmp_path / "points").exists()


def open_map(context, qapp, size=40):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    window.open_map()
    window.map_window.spins["map_size"].setValue(size)
    map_and_wait(window, qapp)
    return window, window.map_window


def type_in(field, text):
    from PySide6.QtTest import QTest

    field.selectAll()
    field.insert(text)  # keyClicks knows ASCII only
    QTest.keyClick(field, "\r")


def test_range_of_the_values(context, qapp):
    window, view = open_map(context, qapp)
    view.in_3d.setChecked(True)
    low, high = view.fields["low"], view.fields["high"]
    assert (low.placeholderText(), high.placeholderText()) == ("-80", "80")
    before = context.plotter.picture
    section_before = view.section
    type_in(low, "−0,5")  # a true minus sign and a comma
    type_in(high, "0.5")
    assert window.settings["map_low_laplacian"] == -0.5
    assert (context.plotter.picture != before).any()
    assert view.section is section_before  # Enter started no calculation
    assert window._worker is None
    filled = view.figure.axes[0].collections[0]
    assert filled.levels[-1] <= 0.5 and filled.levels[0] >= -0.5
    for bad in ("abc", "nan", "inf", "1e999"):
        type_in(low, bad)
        assert low.text() == "-0.5"

    type_in(low, "3")  # above the highest value
    assert "empty" in view.status.text() and view.figure.axes
    view.quantity.setCurrentIndex(view.quantity.findData("rho"))
    assert low.text() == "" and low.placeholderText() == "0.001"  # its own range
    assert "empty" not in view.status.text()
    view.scale.setCurrentIndex(view.scale.findData("equal"))
    assert low.placeholderText() == "0" and view.spins["map_steps"].isEnabled()
    view.spins["map_steps"].setValue(4)
    levels = view.figure.axes[0].collections[0].levels
    assert np.allclose(levels[-5:], [0, 0.1, 0.2, 0.3, 0.4])
    view.quantity.setCurrentIndex(view.quantity.findData("laplacian"))
    assert low.text() == "3"
    for steps in range(2, 13, 2):
        view.reset_button.click()
        view.spins["map_steps"].setValue(steps)
        bar = view.figure.axes[1].get_yticklabels()
        assert "0" in [text.get_text() for text in bar]
    assert low.text() == "" and window.settings["map_low_laplacian"] is None


def test_part_of_the_plane(context, qapp):
    window, view = open_map(context, qapp)
    whole = view.figure.axes[0].get_xlim()
    assert np.isclose(
        whole[0], float(view.fields["x_low"].placeholderText()), atol=0.01
    )
    type_in(view.fields["x_low"], "-0.5")
    type_in(view.fields["x_high"], "1")
    assert np.allclose(view.figure.axes[0].get_xlim(), (-0.5, 1))  # at once
    assert "Draw Map" in view.status.text()
    map_and_wait(window, qapp)
    u = view.section.a1 * 0.529177210903
    assert np.isclose(u[0], -0.5) and 1 <= u[-1] < 1.2
    assert max(view.section.rho.shape) == 40

    old = view.section
    type_in(view.fields["x_high"], "-2")
    assert "empty" in view.status.text()
    view.calculate()
    assert window._worker is None and view.section is old
    view.atoms[0].setCurrentIndex(1)  # limits of another plane mean nothing
    assert view.fields["x_high"].number is None
    map_and_wait(window, qapp)


def test_color_schemes(context, qapp):
    from matplotlib import colormaps

    from qtaim_analyzer import section, settings
    from qtaim_analyzer.map_window import level_colors, map_levels

    for name in settings.MAP_COLORS:
        for quantity in settings.MAP_QUANTITIES:
            options = {**settings.DEFAULTS, "map_colors_" + quantity: name}
            colors = level_colors(quantity, options)
            assert colors.shape == (len(section.levels(quantity)) + 1, 3)
            options["map_reverse_" + quantity] = True
            assert np.allclose(level_colors(quantity, options), colors[::-1])
    # The middle of the colors stays at zero in a range that is not symmetric.
    options = {
        **settings.DEFAULTS, "map_colors_laplacian": "seismic", "map_scale": "equal",
        "map_low_laplacian": -0.5, "map_high_laplacian": 2.0, "map_steps": 25,
    }  # fmt: skip
    levels, colors = (
        map_levels("laplacian", options),
        level_colors("laplacian", options),
    )
    zero = int(np.flatnonzero(levels == 0)[0])
    assert colors[zero].argmax() == 2 and colors[zero + 1].argmax() == 0
    assert colors[zero].min() < colors[zero].max()
    assert not np.allclose(colors[-1], colors[0])
    assert np.allclose(level_colors("rho", {**settings.DEFAULTS, "map_colors_rho": "jet"})[-1],
                       colormaps["jet"](1.0)[:3])  # fmt: skip


def test_map_settings_window(context, qapp, monkeypatch):
    from qtaim_analyzer import settings, settings_window

    window, view = open_map(context, qapp)
    window.open_settings()
    drawing = window.settings_dialog
    assert not any("map" in key for key in (*drawing.colors, *drawing.spins))
    view.settings_button.click()
    dialog = view.settings_dialog
    scheme = dialog.choices["map_colors_laplacian"]
    assert dialog.colors["color_map_positive"].isEnabled()
    scheme.setCurrentIndex(scheme.findData("jet"))
    assert not dialog.colors["color_map_positive"].isEnabled()
    assert dialog.colors["color_map_low"].isEnabled()  # of the other quantity
    assert window.settings["map_colors_laplacian"] == "jet"
    dialog.checks["map_colorbar"].setChecked(False)
    dialog.checks["map_title"].setChecked(False)
    dialog.checks["map_axes"].setChecked(False)
    assert len(view.figure.axes) == 1 and view.figure.axes[0].get_title() == ""
    assert not view.figure.axes[0].axison
    view.checks["map_lines"].setChecked(True)
    names = len(view.figure.axes[0].texts)
    dialog.checks["map_values"].setChecked(True)
    assert len(view.figure.axes[0].texts) > names

    monkeypatch.setattr(
        settings_window.QInputDialog, "getText", lambda *a, **k: ("Paper", True)
    )
    dialog.save_preset()
    assert set(window.map_presets) == {"Paper"} and not window.presets
    dialog.reset()
    assert window.settings["map_colors_laplacian"] == "two"
    assert len(view.figure.axes) == 2 and window.settings["map_size"] == 40
    dialog.apply_preset("Paper")
    window.close()
    assert not dialog.isVisible()
    assert settings.load_map_presets()["Paper"]["map_colors_laplacian"] == "jet"
    assert settings.load_settings()["map_colorbar"] is False


def test_image_options(context, qapp, monkeypatch, tmp_path):
    from matplotlib.image import imread

    from qtaim_analyzer import map_window

    _, view = open_map(context, qapp)
    view.open_settings()
    path = str(tmp_path / "m.png")
    monkeypatch.setattr(
        map_window.QFileDialog, "getSaveFileName", lambda *a: (path, "")
    )
    view.settings_dialog.spins["map_dpi"].setValue(50)
    view.save_image()
    small = imread(path)
    view.settings_dialog.spins["map_dpi"].setValue(100)
    view.settings_dialog.checks["map_transparent"].setChecked(True)
    view.save_image()
    large = imread(path)
    assert abs(large.shape[1] - 2 * small.shape[1]) <= 2
    assert small[0, 0, 3] == 1 and large[0, 0, 3] == 0


def test_presets_of_earlier_versions():
    """Colors of the map were part of the drawing presets before 0.8.0."""
    from qtaim_analyzer import settings

    old = {"Map": {"color_map_low": "#111111"}, "Points": {"point_radius": 0.2}}
    with open(settings.SETTINGS_FILE, "w", encoding="utf-8") as handle:
        json.dump({"presets": old, "color_map_low": "#222222"}, handle)
    assert set(settings.load_presets()) == {"Map", "Points"}
    taken = settings.load_map_presets()
    assert list(taken) == ["Map"] and taken["Map"]["color_map_low"] == "#111111"
    assert settings.load_settings()["color_map_low"] == "#222222"
    assert settings.save_settings(settings.load_settings(), settings.load_presets(), {})
    assert settings.load_map_presets() == {}  # deleted ones do not come back
    assert not set(settings.PRESET_KEYS) & set(settings.MAP_PRESET_KEYS)


def check_rendered(mesh, pixels, done):
    """VTK shows the picture as it is; the Windows machines of the CI have no OpenGL."""
    import pyvista as pv

    height, width = pixels.shape[:2]
    plotter = pv.Plotter(off_screen=True, window_size=(width // 5, height // 5))
    plotter.add_mesh(mesh, texture=pv.Texture(pixels), lighting=False)
    middle, plane = np.array(mesh.points).mean(axis=0), done.plane
    plotter.camera_position = [middle + 9 * plane.normal, middle, plane.axis2]
    plotter.enable_parallel_projection()
    side = np.ptp(done.a2) * 0.529177210903
    plotter.camera.parallel_scale = side / 2
    seen = plotter.screenshot(return_img=True)[:, :, :3].astype(int)
    plotter.close()
    small = pixels[2::5, 2::5].astype(int)[: seen.shape[0], : seen.shape[1]]
    seen = seen[: small.shape[0], : small.shape[1]]
    match = np.abs(seen - small).mean()
    assert match < 8
    assert match < 0.5 * np.abs(seen[::-1] - small).mean()
    assert match < 0.5 * np.abs(seen[:, ::-1] - small).mean()


def test_picture_of_the_map_in_3d(context, qapp):
    """It shows each value in its color at its place, with smooth borders."""
    from qtaim_analyzer.map_window import level_colors, map_levels

    window, view = open_map(context, qapp)
    view.in_3d.setChecked(True)
    mesh, pixels = view.mesh()
    assert view.mesh()[1] is pixels  # not painted again for each redraw
    done, options = view.section, window.settings
    assert max(pixels.shape) == 2000
    index = np.searchsorted(map_levels("laplacian", options), done.laplacian)
    colors = 255 * level_colors("laplacian", options)[index]
    height, width = pixels.shape[:2]
    rows = np.rint((1 - np.linspace(0, 1, len(done.a2))) * (height - 1)).astype(int)
    columns = np.rint(np.linspace(0, 1, len(done.a1)) * (width - 1)).astype(int)
    near = np.abs(pixels[np.ix_(rows, columns)] - colors).max(axis=2) < 25
    assert near.mean() > 0.95  # but for points right at a border

    # The picture lies on the plane the right way round: (0, 0) is its lower left corner.
    corner = done.points[0, 0] * 0.529177210903
    axes = np.transpose([done.plane.axis1, done.plane.axis2])
    across, up = ((np.array(mesh.points) - corner) @ axes).T
    where = np.array(mesh.point_data.active_texture_coordinates)
    assert np.allclose(where[:, 0], across / across.max(), atol=1e-6)
    assert np.allclose(where[:, 1], up / up.max(), atol=1e-6)
    if not (sys.platform == "win32" and os.environ.get("CI")):
        check_rendered(mesh, pixels, done)

    view.checks["map_lines"].setChecked(True)
    assert (view.mesh()[1] != pixels).any()
    view.spins["map_opacity"].setValue(0.5)
    kept = view.mesh()[1]
    view.spins["map_opacity"].setValue(0.6)
    assert view.mesh()[1] is kept

    # Unchecking Filled updates the 3D map to transparent contour lines.
    view.checks["map_fill"].setChecked(False)
    unfilled = view.mesh()[1]
    assert unfilled.shape[2] == 4 and (unfilled[:, :, 3] == 0).any()


def test_map_one_sided_equal_colors_and_negative_rho(context, qapp):
    from matplotlib import colormaps

    from qtaim_analyzer import settings
    from qtaim_analyzer.map_window import _distance_from_zero, level_colors, map_levels

    zero_color = colormaps["seismic"](0.5)[:3]
    for low, high, end in ((0.5, 1.0, 0), (-1.0, -0.5, -1)):
        opts = {
            **settings.DEFAULTS,
            "map_scale": "equal",
            "map_low_laplacian": low,
            "map_high_laplacian": high,
            "map_colors_laplacian": "seismic",
        }
        levels = map_levels("laplacian", opts)
        assert _distance_from_zero(levels, "equal")[end] == 0.0
        assert np.allclose(level_colors("laplacian", opts)[end], zero_color)

    for scale in ("powers", "equal"):
        bad = {
            **settings.DEFAULTS,
            "map_scale": scale,
            "map_low_rho": -2.0,
            "map_high_rho": -1.0,
        }
        assert map_levels("rho", bad)[-1] > 0


def test_map_single_bound_thin_3d_and_close_while_drawing(context, qapp):
    # Typing a bound near the automatic limit does not raise ValueError.
    open_file(context, os.path.join(FOLDER, "benzene.wfn"))
    window = context.windows[plugin.WINDOW_ID]
    window.open_map()
    view = window.map_window
    view.spins["map_size"].setValue(40)
    type_in(view.fields["y_low"], "5.40")
    assert not view._window_is_valid() and "empty" in view.status.text()
    view.atoms[0].setCurrentIndex(1)
    assert "empty" not in view.status.text()

    # Switching quantities after Draw Map shows no false prompt; Automatic prompts redraw.
    type_in(view.fields["x_low"], "-1.0")
    type_in(view.fields["x_high"], "1.0")
    map_and_wait(window, qapp)
    assert view.status.text() == ""
    view.quantity.setCurrentIndex(view.quantity.findData("rho"))
    assert "Draw Map" not in view.status.text()
    view.reset_ranges()
    assert "Draw Map" in view.status.text()

    # Very elongated custom 3D map has >= 2 px height and preserves 3D overlay actors.
    calculate_and_wait(window, qapp)
    view.spins["map_size"].setValue(150)
    view.spins["map_size_short"].set_number(10)
    for key, val in (
        ("x_low", "0"),
        ("x_high", "250"),
        ("y_low", "0"),
        ("y_high", "0.1"),
    ):
        type_in(view.fields[key], val)
    view.in_3d.setChecked(True)
    map_and_wait(window, qapp)
    assert view.mesh()[1].shape[0] >= 2 and "aim_BCP" in context.plotter.actors

    # Closing MapWindow while Draw Map runs cancels the map worker and unblocks AimDialog.
    view.reset_ranges()
    view.spins["map_size"].setValue(500)
    view.spins["map_size_short"].set_number(0)
    view.draw_button.click()
    worker = window._worker
    view.close()
    assert window._cancelled and window._progress is None
    assert worker.wait(5000)
    qapp.processEvents()
    assert window._worker is None and window.open_button.isEnabled()


def test_zero_host_actors_move_highlights_and_restore_during_worker(context, qapp):
    # Wireframe on a 0-bond molecule (0 host vtkActors) still tracks host molecule swaps.
    context.draw_molecule_3d = lambda _mol: context.plotter.actors.clear()
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    for mark_name in ("move_group_highlight", "move_selected_atoms_highlight"):
        mark = pv.Actor()
        mark.GetProperty().SetOpacity(0.3)
        context.plotter.actors[mark_name] = mark
    window.note_molecule_actors()
    window.apply_molecule_mode("aim")
    assert window._molecule_actors == {}
    assert context.plotter.actors["move_group_highlight"].GetVisibility()

    context.current_molecule = Chem.MolFromSmiles("C")
    context.plotter.actors.clear()
    context.plotter.actors["atoms"] = pv.Actor()
    window.follow_host()
    assert not window.is_shown() and "another molecule" in window.status.text()

    # Restoring a project while a worker is active stops the old calculation cleanly.
    context.draw_molecule_3d = lambda _mol: (
        context.plotter.actors.clear(),
        context.plotter.actors.__setitem__("atoms", pv.Actor()),
    )
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    water_state = json.loads(json.dumps(context.save()))
    water_mol = context.current_molecule

    window.load_file(os.path.join(FOLDER, "cubane.wfn"))
    window.calculate_button.click()
    old_worker = window._worker
    context.load(water_state)
    context.current_molecule = water_mol
    qapp.processEvents()
    assert old_worker.isFinished() and window._worker is None
    assert window.wfn.symbols == ["O", "H", "H"] and window.table.rowCount() == 2


def test_open_file_draws_molecule_once(context, qapp):
    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    assert context.draw_calls == 1


def test_nna_show_and_label_settings(context, qapp):
    from qtaim_analyzer.topology import CriticalPoint, Topology

    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    nna = CriticalPoint(
        kind="NCP",
        position=np.array([0.0, 0.0, 0.5]),
        rho=0.1,
        laplacian=-0.2,
        eigenvalues=np.array([-0.1, -0.05, -0.05]),
        kinetic=0.05,
        name="NNA1",
    )
    window.topology = Topology([*window.topology.points, nna], window.topology.n_nuclei)
    window.change_settings({"show_NCP": True, "label_NCP": True})
    assert "aim_NCP" in context.plotter.actors
    assert "NNA1" in context.plotter.actors.get("aim_labels-labels", ())
    window.change_settings({"show_NCP": False})
    assert "aim_NCP" not in context.plotter.actors
    assert "NNA1" not in context.plotter.actors.get("aim_labels-labels", ())


def test_deuterium_tritium_free_side_close_map_and_runtime_error_guards(
    context, qapp, tmp_path, monkeypatch
):
    """D/T map to H; free_side uses shown atoms; close_map skips redundant 3D draw; deleted window safe."""
    import subprocess

    from qtaim_analyzer import gui
    from qtaim_analyzer.wavefunction import Wavefunction

    # 1. D and T map to atomic number 1 in build_molecule and 0 in MapWindow._charges.
    wfn = Wavefunction(
        ["O", "D", "T"],
        [[0.0, 0.0, 0.0], [1.4, 1.1, 0.0], [-1.4, 1.1, 0.0]],
        [8.0, 1.0, 1.0],
        [0],
        [1],
        [1.0],
        [[1.0]],
        [2.0],
    )
    mol = gui.build_molecule(wfn)
    assert [a.GetAtomicNum() for a in mol.GetAtoms()] == [8, 1, 1]
    assert mol.GetNumBonds() == 2

    context.menus["Analysis/Wavefunction/QTAIM Analyzer..."]()
    window = context.windows[plugin.WINDOW_ID]
    window.take(wfn, "dto.wfn", None)
    window.open_map()
    assert window.map_window._charges() == [6, 0, 0]

    # 2. free_side ignores off-plane unshown atoms even if projected onto the same 2D spot.
    from qtaim_analyzer import map_window

    seen_args = []
    orig_free = map_window.free_side

    def spy_free(positions, k):
        seen_args.append((positions.shape[0], k))
        return orig_free(positions, k)

    monkeypatch.setattr(map_window, "free_side", spy_free)
    wfn_plane = Wavefunction(
        ["C", "C", "C", "O"],
        [[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.1, 0.0, 5.0]],
        [6.0, 6.0, 6.0, 8.0],
        [0],
        [1],
        [1.0],
        [[1.0]],
        [2.0],
    )
    window.take(wfn_plane, "plane.wfn", None)
    window.open_map()
    view = window.map_window
    view.spins["map_size"].setValue(20)
    map_and_wait(window, qapp)
    assert seen_args and all(n == 3 for n, _ in seen_args)  # off-plane O excluded

    # 3. close_map blocks in_3d signal so closing AimDialog does not trigger redundant owner.draw().
    view.in_3d.setChecked(True)
    draws = []
    monkeypatch.setattr(window, "draw", lambda *a: draws.append(1))
    window.close()
    assert draws == []

    # 4. _open_window handles a stale Qt window whose isVisible() or deleteLater() raises RuntimeError.
    class DeadWindow:
        def isVisible(self):
            raise RuntimeError("deleted")

    context.register_window(plugin.WINDOW_ID, DeadWindow())
    reopened = plugin._open_window(context)
    assert reopened.isVisible()

    class HiddenDeadOnDelete:
        def isVisible(self):
            return False

        def deleteLater(self):
            raise RuntimeError("already deleted")

    context.register_window(plugin.WINDOW_ID, HiddenDeadOnDelete())
    reopened2 = plugin._open_window(context)
    assert reopened2.isVisible()
    reopened2.close()

    # 5. Large-core ECP .wfx displays EDF Laplacian caveat in GUI status and exported CSV.
    window = open_and_wait(context, qapp, "gaussian_hi_lanl2dz.wfx")
    assert "valence-only G" in window.status.text()
    target = tmp_path / "lanl2dz.csv"
    monkeypatch.setattr(
        gui.QFileDialog, "getSaveFileName", lambda *_: (str(target), "")
    )
    window.export_csv()
    assert "valence-only G" in target.read_text(encoding="utf-8")

    # 6. Importing map_window in a fresh interpreter binds Matplotlib to PySide6 even if PyQt6 is installed.
    out = subprocess.check_output(
        [
            sys.executable,
            "-c",
            "import qtaim_analyzer.map_window; import matplotlib.backends.qt_compat as qc; print(qc.QT_API)",
        ],
        text=True,
    )
    assert out.strip() == "PySide6"


def test_host_knows_that_bond_orders_are_unknown(context, monkeypatch):
    """Bonds come from the distances: the host must not offer to optimize them."""
    context.menus["Analysis/Wavefunction/QTAIM Analyzer..."]()
    window = context.windows[plugin.WINDOW_ID]
    host = MagicMock(is_xyz_derived=False)
    monkeypatch.setattr(context, "get_main_window", lambda: host)
    window.load_file(os.path.join(FOLDER, "benzene.wfn"))
    assert host.is_xyz_derived is True
    mol = context.current_molecule
    assert mol.GetIntProp("_xyz_skip_checks") == 1
    assert sum(atom.GetTotalNumHs() for atom in mol.GetAtoms()) == 0
    assert mol.GetRingInfo().NumRings() == 1


def test_element_labeled_ghost_atom_is_dummy_and_roundtrips_project():
    """Element-labeled zero-charge ghost atoms become unbonded dummy atoms while real bonds stay."""
    from qtaim_analyzer import gui, project
    from qtaim_analyzer.topology import Topology
    from qtaim_analyzer.wavefunction import Wavefunction

    wfn = Wavefunction(
        ["O", "H", "H", "C"],
        [[0.0, 0.0, 0.0], [1.4, 1.1, 0.0], [-1.4, 1.1, 0.0], [0.0, 0.0, 2.0]],
        [8.0, 1.0, 1.0, 0.0],
        [0],
        [1],
        [1.0],
        [[1.0]],
        [2.0],
    )
    mol = gui.build_molecule(wfn)
    assert [a.GetAtomicNum() for a in mol.GetAtoms()] == [8, 1, 1, 0]
    assert mol.GetNumBonds() == 2
    assert mol.GetAtomWithIdx(3).GetDegree() == 0

    saved_mol, _, _ = project.unpack(project.pack(wfn, Topology([], 3)))
    mol_saved = gui.build_molecule(saved_mol)
    assert [a.GetAtomicNum() for a in mol_saved.GetAtoms()] == [8, 1, 1, 0]
    assert mol_saved.GetNumBonds() == 2
    assert mol_saved.GetAtomWithIdx(3).GetDegree() == 0
    assert gui.same_geometry(mol, mol_saved)


def test_projects_from_before_ghost_atoms_were_dummies(
    context, qapp, tmp_path, monkeypatch
):
    """Such projects hold the element of a ghost atom, not a dummy, and no charges."""
    from qtaim_analyzer import gui

    monkeypatch.setattr(gui.QMessageBox, "warning", lambda *a: pytest.fail(a[-1]))
    with open(os.path.join(FOLDER, "h2o_631gd.wfn"), encoding="utf-8") as handle:
        lines = handle.read().splitlines()
    ghost = max(k for k, line in enumerate(lines) if "CHARGE" in line)
    lines[ghost] = lines[ghost].replace("CHARGE =  1.0", "CHARGE =  0.0")
    path = tmp_path / "ghost.wfn"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    window = open_and_wait(context, qapp, str(path))
    state = json.loads(json.dumps(context.save()))
    del state["results"]["charges"]
    old = Chem.RWMol(context.current_molecule)
    assert old.GetAtomWithIdx(2).GetAtomicNum() == 0
    old.GetAtomWithIdx(2).SetAtomicNum(1)

    for results in (state["results"], None):
        window.close()
        context.current_molecule = old.GetMol()
        context.load({"wfn": state["wfn"], "results": results})
        qapp.processEvents()
        window = context.windows[plugin.WINDOW_ID]
        assert window.wfn is not None and window.is_shown()
        window.calculate()  # reads the file again
        assert window._worker is not None and window._worker.wait(60000)
        qapp.processEvents()
        assert window.topology is not None

    other = Chem.RWMol(old)
    other.GetAtomWithIdx(1).SetAtomicNum(9)  # a real atom still has to agree
    context.current_molecule = other.GetMol()
    window.follow_host()
    assert not window.is_shown()


def test_menu_loads_the_file_of_another_molecule(context, qapp, tmp_path):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    context.current_molecule = Chem.AddHs(Chem.MolFromSmiles("C"))
    window.follow_host()
    assert "h2o_631gd.wfn come back with its molecule" in window.status.text()
    # The menu entry opens the current file of MoleditPy, as in a new window.
    context.project = str(shutil.copy(os.path.join(FOLDER, "hcl.wfn"), tmp_path))
    context.menus["Analysis/Wavefunction/QTAIM Analyzer..."]()
    assert context.windows[plugin.WINDOW_ID] is window
    assert window.wfn is not None and "hcl.wfn" in window.file_label.text()


# -- together with the host and with other analyzers -------------------------

MENU = "Analysis/Wavefunction/QTAIM Analyzer..."


def host_module(name):
    """Import a module of MoleditPy from the checkout beside this repository."""
    from test_api import _APP_PATH

    if _APP_PATH is None:
        pytest.skip("MoleditPy checkout not found")
    source = str(_APP_PATH / "moleditpy" / "src")
    with pytest.MonkeyPatch.context() as patch:
        patch.syspath_prepend(source)
        return pytest.importorskip(name)


@pytest.fixture
def host(context, monkeypatch):
    """A host whose undo history is the one of MoleditPy."""
    logic = host_module("moleditpy.ui.edit_actions_logic")
    host = MagicMock(is_restoring_state=False, is_xyz_derived=False)
    state = host.state_manager
    state.data.atoms, state.data.bonds, state.data.next_atom_id = {}, {}, 0
    state.has_unsaved_changes = False
    state.check_unsaved_changes.return_value = True
    state.get_current_state = lambda: {"mol": context.current_molecule}
    state.set_state_from_data = lambda data: setattr(
        context, "_current_molecule", data["mol"]
    )
    host.edit_3d_manager.constraints_3d = []
    host.compute_manager.last_successful_optimization_method = None
    type(host.view_3d_manager).current_mol = property(
        lambda _self: context.current_molecule
    )
    host.set_has_unsaved_changes = lambda value: setattr(
        state, "has_unsaved_changes", value
    )
    actions = logic.EditActionsManager(host)
    monkeypatch.setattr(actions, "update_undo_redo_actions", lambda: None)

    def clear_all(skip_check=False):
        context._current_molecule = context.project = None
        for reset in context.resets:
            reset()
        actions.reset_history()
        host.set_has_unsaved_changes(False)

    monkeypatch.setattr(actions, "clear_all", clear_all)
    host.edit_actions_manager = actions
    monkeypatch.setattr(context, "get_main_window", lambda: host)
    init = plugin_gui().AimDialog.__init__  # a MagicMock is no parent of a window
    monkeypatch.setattr(
        plugin_gui().AimDialog,
        "__init__",
        lambda self, ctx, _parent=None: init(self, ctx),
    )
    actions.reset_history()
    host.set_has_unsaved_changes(False)
    return host


def plugin_gui():
    from qtaim_analyzer import gui

    return gui


def opened_by_the_host(context, path):
    """As the WFN/WFX Opener leaves the host: with file and molecule, no undo step."""
    from qtaim_analyzer.wavefunction import read_wfn

    context.current_molecule = plugin_gui().build_molecule(read_wfn(str(path)))
    context.project = str(path)


def move_and_push(context, host, by=0.5):
    moved = Chem.Mol(context.current_molecule)
    context.current_molecule = moved
    move_atom(context, by)
    host.edit_actions_manager.push_undo_state()
    host.set_has_unsaved_changes(True)


def test_undo_returns_to_the_molecule_of_the_menu_entry(context, host):
    opened_by_the_host(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    molecule = context.current_molecule
    context.menus[MENU]()
    window = context.windows[plugin.WINDOW_ID]
    assert window.wfn is not None and context.current_molecule is molecule
    assert not host.state_manager.has_unsaved_changes
    move_and_push(context, host)
    assert not window.is_shown()
    host.edit_actions_manager.undo()
    assert context.current_molecule is not None and window.is_shown()


def test_menu_keeps_undo_steps_and_edited_molecules(context, host):
    opened_by_the_host(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    actions, ask = host.edit_actions_manager, host.state_manager.check_unsaved_changes
    actions.reset_history()
    edited = Chem.RWMol(context.current_molecule)
    edited.GetBondWithIdx(0).SetBondType(Chem.BondType.DOUBLE)
    context.current_molecule = edited.GetMol()
    actions.push_undo_state()
    host.set_has_unsaved_changes(True)
    molecule = context.current_molecule
    context.menus[MENU]()
    window = context.windows[plugin.WINDOW_ID]
    # The geometry is that of the file: nothing is replaced or asked.
    assert window.wfn is not None and context.current_molecule is molecule
    assert len(actions.undo_stack) == 2 and not ask.called
    window.close()

    move_and_push(context, host)
    molecule = context.current_molecule
    ask.return_value = False
    context.menus[MENU]()
    assert ask.called and context.current_molecule is molecule
    assert context.windows[plugin.WINDOW_ID].wfn is None
    ask.return_value = True
    path = context.project
    context.menus[MENU]()
    window = context.windows[plugin.WINDOW_ID]
    assert window.is_shown() and context.project == path


def test_another_file_with_the_same_nuclei(context, qapp, tmp_path):
    first = shutil.copy(os.path.join(FOLDER, "h2o_def2svp.wfn"), tmp_path / "a.wfn")
    second = shutil.copy(os.path.join(FOLDER, "h2o_def2svp.wfx"), tmp_path / "b.wfx")
    opened_by_the_host(context, first)
    context.menus[MENU]()
    window = context.windows[plugin.WINDOW_ID]
    calculate_and_wait(window, qapp)
    status = window.status.text()
    context.menus[MENU]()  # the same file: nothing is lost
    assert window.topology is not None

    context.project = str(tmp_path / "saved.pmeprj")  # no other wavefunction file
    window.follow_host()
    assert "aim_BCP" in context.plotter.actors and window.status.text() == status

    context.project = str(second)
    window.follow_host()
    assert not any(name.startswith("aim") for name in context.plotter.actors)
    assert "b.wfx" in window.status.text() and "a.wfn" in window.status.text()
    assert window.topology is not None and context.save() == {}
    context.project = str(first)
    window.follow_host()
    assert "aim_BCP" in context.plotter.actors and window.status.text() == status

    context.project = str(second)
    context.menus[MENU]()
    assert context.windows[plugin.WINDOW_ID] is window
    assert window.path == str(second) and window.topology is None
    assert "aim_atoms" in context.plotter.actors


def test_file_written_again(context, qapp, tmp_path):
    path = shutil.copy(os.path.join(FOLDER, "h2o_def2svp.wfn"), tmp_path / "h2o.wfn")
    window = open_and_wait(context, qapp, path)
    window.integrate()
    assert window._worker.wait(60000)
    qapp.processEvents()
    window.open_map()
    window.map_window.spins["map_size"].setValue(40)
    map_and_wait(window, qapp)
    old = window.topology.points[0].rho

    # The same nuclei, but other occupations.
    with open(path, encoding="utf-8") as handle:
        text = handle.read()
    at = text.index("MO  4")
    text = text[:at] + text[at:].replace("2.0000000", "1.0000000", 1)
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)
    window.atoms_check.setChecked(False)
    window.calculate_button.click()
    assert window.basins is None and window.atom_table.rowCount() == 0
    assert window.map_window.section is None
    assert "was written again" in window.status.text()
    assert "9 electrons" in window.file_label.text()
    assert window._worker.wait(60000)
    qapp.processEvents()
    assert abs(window.topology.points[0].rho - old) > 1e-4
    os.remove(path)  # still in memory
    assert window.wavefunction() is window.wfn


def test_surfaces_of_other_analyzers_are_left_alone(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    actors = context.plotter.actors
    draws = []
    draw = window.draw
    window.draw = lambda *_: draws.append(1) or draw()
    other = {"nci_surface": pv.Actor(), "esp_surface": pv.Actor()}
    for _ in range(3):  # the other analyzer draws again as well
        other["nci_surface"] = pv.Actor()
        actors.update(other)
        window.follow_host()
    assert draws == []
    window.draw()
    assert all(actor.GetVisibility() for actor in other.values())
    assert not actors["atoms"].GetVisibility()  # the default is the AIM model
    actors.pop("aim_BCP")
    window.follow_host()
    assert len(draws) == 2 and "aim_BCP" in actors
    context.draw_molecule_3d(context.current_molecule)
    window.follow_host()
    assert len(draws) == 3 and "aim_BCP" in actors


def test_closing_does_not_wait_for_a_busy_calculation(context, qapp, monkeypatch):
    import threading

    gui = plugin_gui()
    go_on = threading.Event()
    monkeypatch.setattr(gui, "_STOP_MS", 50)
    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    window = context.windows[plugin.WINDOW_ID]
    taken = []
    window.start(window.wfn, lambda _: go_on.wait(20), taken.append, window)
    worker = window._worker
    window.close()
    assert window._worker is None and worker in gui._abandoned
    go_on.set()
    assert worker.wait(5000)
    qapp.processEvents()
    assert taken == [] and worker not in gui._abandoned


def test_project_whose_file_is_missing_keeps_its_entry(context, qapp, tmp_path):
    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    water = context.current_molecule
    state = {"wfn": "C:\\work\\gone.wfn"}
    reload(context, qapp, state, water)
    assert "gone.wfn was not found" in context.messages[-1]
    assert "work" not in context.messages[-1]
    assert context.save() == state
    context.current_molecule = Chem.MolFromSmiles("C")
    assert context.save() == {}  # it belongs to the water molecule
    context.current_molecule = water
    open_file(context, os.path.join(FOLDER, "h2o_def2svp.wfn"))
    assert context.save()["wfn"].endswith("h2o_def2svp.wfn")
    for reset in context.resets:  # a new document
        reset()
    context.current_molecule = water
    assert context.save() == {}


def test_copied_project_reads_the_file_beside_it(tmp_path):
    old, new = tmp_path / "old", tmp_path / "new"
    for folder in (old, new):
        folder.mkdir()
        (folder / "a.wfn").write_text("x")
    project = str(new / "p.pmeprj")
    assert plugin._find_file(str(old / "a.wfn"), project) == str(new / "a.wfn")
    (new / "a.wfn").unlink()
    assert plugin._find_file(str(old / "a.wfn"), project) == str(old / "a.wfn")


def test_map_tells_which_plane_it_shows(context, qapp, tmp_path, monkeypatch):
    window = open_and_wait(context, qapp, "water_dimer.wfn")
    window.open_map()
    view = window.map_window
    view.spins["map_size"].setValue(40)
    map_and_wait(window, qapp)
    title = view.title
    assert "still shows" not in view.status.text()
    view.offset.setValue(0.5)
    assert f"still shows the {title}" in view.status.text()
    target = tmp_path / "map.csv"
    monkeypatch.setattr(
        plugin.gui.QFileDialog, "getSaveFileName", lambda *_: (str(target), "")
    )
    view.export_csv()
    assert f"# Map: {title}\n" in target.read_text(encoding="utf-8")
    view.offset.setValue(0)
    assert "still shows" not in view.status.text()
    view.atoms[0].setCurrentIndex((view.atoms[0].currentIndex() + 1) % 6)
    assert "still shows" in view.status.text()


@pytest.mark.parametrize(
    "typed, kind, written",
    [
        ("map", "SVG (*.svg)", "map.svg"),
        ("map_0.5", "PNG (*.png)", "map_0.5.png"),
        ("map_0.5", "", "map_0.5.png"),
        ("map.pdf", "PNG (*.png)", "map.pdf"),
        ("MAP.PNG", "", "MAP.PNG"),
    ],
)
def test_endings_of_images(context, qapp, tmp_path, monkeypatch, typed, kind, written):
    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    window = context.windows[plugin.WINDOW_ID]
    window.open_map()
    window.map_window.spins["map_size"].setValue(40)
    map_and_wait(window, qapp)
    monkeypatch.setattr(
        plugin.gui.QFileDialog,
        "getSaveFileName",
        lambda *_: (str(tmp_path / typed), kind),
    )
    monkeypatch.setattr(
        plugin.gui.QMessageBox, "critical", lambda *a: pytest.fail(a[-1])
    )
    window.map_window.save_image()
    assert os.listdir(tmp_path) == [written]


def test_table_name_with_a_point(context, qapp, tmp_path, monkeypatch):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    monkeypatch.setattr(
        plugin.gui.QFileDialog,
        "getSaveFileName",
        lambda *_: (str(tmp_path / "water_1.5"), ""),
    )
    window.export_csv()
    assert os.listdir(tmp_path) == ["water_1.5.csv"]


# -- result files and cube files ---------------------------------------------


def _through_dialogs(monkeypatch, save=None, load=None):
    """Answer the file dialogs of the Results button."""
    from qtaim_analyzer import results_button

    dialog = results_button.QFileDialog
    several = isinstance(load, list)
    monkeypatch.setattr(dialog, "getSaveFileName", lambda *_a: (save or "", ""))
    monkeypatch.setattr(
        dialog, "getOpenFileName", lambda *_a: ("" if several else load, "")
    )
    monkeypatch.setattr(dialog, "getOpenFileNames", lambda *_a: (load, ""))


def _saved(window, monkeypatch, path):
    """Save the results of *window* with its button."""
    button = window.results_button
    button.update_actions()
    assert button.save_action.isEnabled() and button.load_action.isEnabled()
    # The ending is added; the system has asked before a name that exists comes back.
    name = str(path) if path.exists() else str(path)[: -len(".npz")]
    _through_dialogs(monkeypatch, save=name)
    button.save_action.trigger()
    assert path.is_file()
    return str(path)


def test_results_come_back_without_the_wavefunction_file(
    context, qapp, tmp_path, monkeypatch
):
    copied = tmp_path / "copy.wfn"
    shutil.copy(os.path.join(FOLDER, "h2o_631gd.wfn"), copied)
    open_file(context, copied)
    window = context.windows[plugin.WINDOW_ID]
    window.results_button.update_actions()
    assert not window.results_button.save_action.isEnabled()
    calculate_and_wait(window, qapp)
    window.atoms_check.setChecked(True)
    window.calculate_button.click()
    assert window._worker.wait(60000)
    qapp.processEvents()

    def cells():
        return [
            [table.item(r, c).text() for c in range(table.columnCount())]
            for table in (window.table, window.atom_table, window.pair_table)
            for r in range(table.rowCount())
        ]

    rows, text = cells(), window.status.text()
    path = _saved(window, monkeypatch, tmp_path / "saved.npz")
    context.project = str(copied)
    molecule = context.current_molecule
    assert window.load_saved(path)  # beside the open wavefunction file
    assert context.current_molecule is molecule and window.is_shown()
    context.menus[MENU]()
    assert window.path == path and window.basins is not None
    window.close()
    copied.unlink()

    context.project = context.current_molecule = None
    context.menus[MENU]()
    window = context.windows[plugin.WINDOW_ID]
    modified = context.modified
    _through_dialogs(monkeypatch, load=path)
    window.results_button.load_action.trigger()
    assert cells() == rows and window.status.text() == text
    assert context.modified == modified and window.is_shown()
    window.open_map()  # the wavefunction is in the file as well
    window.close_map()
    state = context.save()
    window = reload(context, qapp, state, context.current_molecule)
    assert cells() == rows
    again = _saved(window, monkeypatch, tmp_path / "again.npz")  # from a project
    assert window.load_saved(again) and cells() == rows
    window.close()


def test_foreign_result_files_are_refused(context, tmp_path, monkeypatch):
    from qtaim_analyzer.results import Results, save_results

    open_file(context, os.path.join(FOLDER, "h2o_631gd.wfn"))
    window = context.windows[plugin.WINDOW_ID]
    gui, wfn, shown = plugin_gui(), window.wfn, []
    monkeypatch.setattr(gui.QMessageBox, "critical", lambda *a: shown.append(a[2]))
    for name, plugin_name, match in (
        ("a.npz", "Another Analyzer", "results of the Another"),
        ("b.npz", gui._RESULTS, "damaged results"),
    ):
        path = str(tmp_path / name)
        save_results(path, plugin_name, Results({"wfn": wfn}))
        assert not window.load_saved(path)
        assert match in shown.pop()
    assert window.wfn is wfn
    window.close()
