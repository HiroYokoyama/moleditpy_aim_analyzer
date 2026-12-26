"""The window, with real PySide6 and an off-screen plotter."""

import os
import re
import shutil
from unittest.mock import MagicMock

import pytest

pytest.importorskip("PySide6")
pytest.importorskip("rdkit")
pv = pytest.importorskip("pyvista")

import aim_analyzer as plugin

FOLDER = os.path.join(os.path.dirname(__file__), "sample_outputs")


class FakePlotter:
    def __init__(self):
        self.actors = {}

    def add_mesh(self, mesh, name, **_kwargs):
        assert mesh.n_points > 0
        self.actors[name] = mesh
        return MagicMock()

    def add_point_labels(self, points, texts, name, **_kwargs):
        assert len(points) == len(texts) > 0
        self.actors[name + "-labels"] = texts

    def remove_actor(self, name, render=True):
        self.actors.pop(name, None)

    def render(self):
        pass


class FakeContext:
    def __init__(self):
        self.plotter = FakePlotter()
        self.current_molecule = None
        self.windows, self.menus, self.resets = {}, {}, []
        self.project, self.messages, self.modified = None, [], 0

    def register_document_reset_handler(self, callback):
        self.resets.append(callback)

    def register_save_handler(self, callback):
        self.save = callback

    def register_load_handler(self, callback):
        self.load = callback

    def get_current_file(self):
        return self.project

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
    ctx.menus["Extensions/AIM Analyzer..."]()
    ctx.windows[plugin.WINDOW_ID].load_file(str(path))


def open_and_wait(ctx, qapp, name):
    open_file(ctx, os.path.join(FOLDER, name))
    window = ctx.windows[plugin.WINDOW_ID]
    worker = window._worker
    assert worker is not None and worker.wait(60000)
    qapp.processEvents()
    return window


def test_metadata():
    assert re.fullmatch(r"\d+\.\d+\.\d+", plugin.PLUGIN_VERSION)
    assert not hasattr(plugin, "run")  # the host would add a second menu entry


def test_registration(context):
    # FakeContext has no file opener or drop handler: using one would fail here.
    assert list(context.menus) == ["Extensions/AIM Analyzer..."]
    assert len(context.resets) == 1


def test_open_draw_select_and_close(context, qapp):
    window = open_and_wait(context, qapp, "cubane.wfn")
    assert context.current_molecule.GetNumAtoms() == 16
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
    from aim_analyzer import gui

    shown = []
    monkeypatch.setattr(gui.QMessageBox, "critical", lambda *a: shown.append(a[-1]))
    path = tmp_path / "bad.wfn"
    path.write_text("nothing here")
    open_file(context, str(path))
    assert "header" in shown[0]
    assert context.windows[plugin.WINDOW_ID]._worker is None


def test_closing_while_searching(context, qapp):
    open_file(context, os.path.join(FOLDER, "benzene.wfn"))
    context.windows[plugin.WINDOW_ID].close()
    qapp.processEvents()
    assert set(context.plotter.actors) == {"atoms"}


def test_settings_window(context, qapp):
    """Each change is drawn, kept and found again by the next window."""
    from aim_analyzer import settings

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
    saved = settings.load_settings()
    assert (saved["label_size"], saved["label_content"]) == (30, "rho")
    assert saved["show_BCP"] is False and saved["dash_weak"] is False
    dialog.reset()
    assert window.settings["label_size"] == settings.DEFAULTS["label_size"]
    assert window.settings["show_BCP"] is False


def test_damaged_settings_fall_back_to_defaults():
    from aim_analyzer import settings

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


def test_change_model_survives_host_redraw(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    actors = context.plotter.actors

    def look():
        atoms = actors["atoms"]
        return bool(atoms.GetVisibility()), atoms.GetProperty().GetOpacity()

    assert window.model_label.text() == "AIM model"
    assert look()[0] is False and {"aim_atoms", "aim_sticks"} <= set(actors)
    window.model_button.click()
    assert look() == (True, 1.0) and "aim_atoms" not in actors
    window.model_button.click()
    assert window.model_label.text() == "Translucent" and look() == (True, 0.25)
    context.draw_molecule_3d(None)  # the host redraws: new actor, overlay gone
    assert look() == (True, 1.0) and "aim_BCP" not in actors
    window.follow_host()  # what the timer calls
    assert look() == (True, 0.25) and "aim_BCP" in actors
    window.model_button.click()
    assert look()[0] is False and "aim_BCP" in actors
    window.model_button.click()
    assert "aim_atoms" in actors
    assert window.timer.isActive()
    window.close()
    assert look() == (True, 1.0) and not window.timer.isActive()


def test_another_molecule_ends_the_overlay(context, qapp):
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    context.current_molecule = object()
    context.draw_molecule_3d(None)
    window.follow_host()
    assert set(context.plotter.actors) == {"atoms"}
    assert window.table.rowCount() == 0 and not window.export_button.isEnabled()


def test_project_reopens_the_file(context, qapp, tmp_path):
    assert context.save() == {}
    window = open_and_wait(context, qapp, "h2o_631gd.wfn")
    assert context.modified == 1
    state, water = context.save(), context.current_molecule
    assert os.path.isabs(state["wfn"])
    context.current_molecule = object()  # another molecule: nothing to note
    assert context.save() == {}
    window.close()
    assert context.save() == {}

    context.load(state)
    context.current_molecule = water  # restored by the host after the handler
    qapp.processEvents()
    window = context.windows[plugin.WINDOW_ID]
    assert window._worker.wait(60000)
    qapp.processEvents()
    assert window.table.rowCount() == 2 and context.modified == 1
    assert context.save() == state
    window.close()

    # Moved together with the project, and holding another molecule by now.
    shutil.copy(os.path.join(FOLDER, "cubane.wfn"), tmp_path / "moved.wfn")
    context.project, context.current_molecule = str(tmp_path / "a.pmeprj"), water
    context.load({"wfn": str(tmp_path / "gone" / "moved.wfn")})
    qapp.processEvents()
    window = context.windows[plugin.WINDOW_ID]
    assert "no longer holds" in window.status.text()
    assert context.current_molecule is water and context.save() == {}
    window.close()

    context.load({"wfn": str(tmp_path / "missing.wfn")})
    qapp.processEvents()
    assert "missing.wfn was not found" in context.messages[-1]
    for damaged in (None, [], {}, {"wfn": 3}):
        context.load(damaged)
