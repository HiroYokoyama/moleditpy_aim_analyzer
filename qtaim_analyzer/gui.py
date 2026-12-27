"""The QTAIM Analyzer window and its overlay in the 3D view."""

from __future__ import annotations

import logging
import os

import numpy as np
from PySide6.QtCore import Qt, QThread, QTimer, Signal
from PySide6.QtGui import QColor, qGray
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QColorDialog,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QMessageBox,
    QProgressDialog,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
)

from . import PLUGIN_NAME, PLUGIN_VERSION, project, report, settings
from .basins import integrate
from .map_window import MapWindow, with_ending
from .topology import analyze
from .wavefunction import BOHR_TO_ANGSTROM, WfnError, read_wfn

_LOG = logging.getLogger(__name__)
_LAYERS = {"BCP": "Bond", "RCP": "Ring", "CCP": "Cage", "paths": "Bond paths"}
_ACTORS = [
    *(
        "aim_" + name
        for name in (*_LAYERS, "NCP", "selected", "atoms", "sticks", "map")
    ),
    "aim_labels-labels",  # the names pyvista gives to the parts of "aim_labels"
    "aim_labels-points",
    "aim_names-labels",
    "aim_names-points",
]
#: What the host draws on top of the molecule.
_HOST_MARKS = ("selection_highlight",)
_POLL_MS = 250
_PROGRESS_AFTER_MS = 400  # shorter searches show no progress window
_DASH = 0.12  # angstrom


def dropped_file(event):
    """The first wavefunction file of a drag, or None."""
    for url in event.mimeData().urls():
        path = url.toLocalFile()
        if path.lower().endswith((".wfn", ".wfx")) and os.path.isfile(path):
            return path
    return None


class SearchCancelled(Exception):
    """Raised inside the search to end it."""


class AnalysisWorker(QThread):
    """Runs *work* on *wfn* off the UI thread; requestInterruption cancels it."""

    progress = Signal(str, int)  # stage, percent of that stage
    succeeded = Signal(object)
    failed = Signal(str)

    def __init__(self, wfn, work, parent=None):
        super().__init__(parent)
        self._wfn = wfn
        self._work = work  # called with a function that takes stage and fraction

    def run(self):
        try:
            self._wfn.before_chunk = self._check
            result = self._work(self._report)
            self._check()
        except SearchCancelled:
            return
        except Exception as exc:  # noqa: BLE001 - a thread must not die silently
            _LOG.exception("QTAIM Analyzer: the calculation failed")
            self.failed.emit(str(exc))
            return
        finally:
            self._wfn.before_chunk = None
        self.succeeded.emit(result)

    def _check(self):
        if self.isInterruptionRequested():
            raise SearchCancelled

    def _report(self, stage, fraction):
        self.progress.emit(stage, int(100 * fraction))


def discard(window):
    """Delete a closed window, unless a message box may still be running in it."""
    if QApplication.activeModalWidget() is None:
        window.deleteLater()


def no_default_button(window):
    """Enter in a field must not press the first button of the window."""
    for button in window.findChildren(QPushButton):
        button.setAutoDefault(False)
        button.setDefault(False)


def shortened(name, length=50):
    """A long file name without its middle; it would widen the window."""
    if len(name) <= length:
        return name
    return f"{name[: length // 2]}…{name[-(length // 2 - 1) :]}"


def build_molecule(wfn):
    """An RDKit molecule with the geometry of *wfn*, connected by distance."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds
    from rdkit.Geometry import Point3D

    mol = Chem.RWMol()
    conformer = Chem.Conformer(len(wfn.symbols))
    table = Chem.GetPeriodicTable()
    for index, (symbol, xyz) in enumerate(
        zip(wfn.symbols, wfn.coords * BOHR_TO_ANGSTROM)
    ):
        try:
            number = table.GetAtomicNumber(symbol)
        except RuntimeError:
            number = 0  # a ghost atom or an unknown label is shown as a dummy
        atom = Chem.Atom(number)
        atom.SetNoImplicit(True)
        mol.AddAtom(atom)
        conformer.SetAtomPosition(index, Point3D(*map(float, xyz)))
    mol.AddConformer(conformer)
    if all(atom.GetAtomicNum() for atom in mol.GetAtoms()):
        rdDetermineBonds.DetermineConnectivity(mol)
    result = mol.GetMol()
    result.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(result)
    return result


def same_atoms(first, second):
    """Whether two molecules consist of the same elements in the same order."""
    return [a.GetAtomicNum() for a in first.GetAtoms()] == [
        a.GetAtomicNum() for a in second.GetAtoms()
    ]


def same_geometry(first, second, tolerance=0.01):
    """Whether two molecules have the same atoms in the same places (angstrom)."""
    if not same_atoms(first, second) or not second.GetNumConformers():
        return False
    shift = first.GetConformer().GetPositions() - second.GetConformer().GetPositions()
    return bool(abs(shift).max() < tolerance)


class DrawingSettingsDialog(QDialog):
    """Appearance of the overlay; every change is drawn at once."""

    changed = Signal(dict)

    def __init__(self, values, presets, parent=None):
        super().__init__(parent)
        self.setWindowTitle("QTAIM Drawing Settings")
        self.values = dict(values)
        self.presets = presets  # {name: values}, changed in place
        self._preset = ""  # the last one chosen or saved
        self.colors, self.spins, self.checks = {}, {}, {}
        layout = QVBoxLayout(self)
        row = QHBoxLayout()
        layout.addLayout(row)
        row.addWidget(QLabel("Preset:"))
        self.preset_choice = QComboBox()
        self.preset_choice.setPlaceholderText("Changed")
        self.preset_choice.setToolTip("Saved values of this window")
        self.preset_choice.activated.connect(
            lambda _: self.apply_preset(self.preset_choice.currentText())
        )
        row.addWidget(self.preset_choice, 1)
        self.save_button = QPushButton("Save As...")
        self.save_button.clicked.connect(self.save_preset)
        self.delete_button = QPushButton("Delete")
        self.delete_button.clicked.connect(self.delete_preset)
        for button in (self.save_button, self.delete_button):
            button.setAutoDefault(False)
            row.addWidget(button)
        columns = QHBoxLayout()
        layout.addLayout(columns)
        left, right = QVBoxLayout(), QVBoxLayout()
        columns.addLayout(left)
        columns.addLayout(right)

        form = self._group(left, "Points and paths")
        for key, text in _LAYERS.items():
            self._color(form, "color_" + key, f"{text} color:")
        self._color(form, "color_selected", "Selected point color:")
        self._spin(form, "point_radius", "Point radius (Å):", 0.01, 3)
        self._spin(form, "path_radius", "Path radius (Å):", 0.005, 3)
        self._spin(form, "opacity", "Opacity:", 0.05, 2)
        self._check(form, "dash_weak", "Dashed paths for weak bonds")
        self._spin(form, "weak_rho", "Weak if ρ is below (a.u.):", 0.01, 3)

        form = self._group(left, "Molecule")
        self._color(form, "color_atoms", "AIM model, atom color:")
        self._spin(form, "atom_radius", "AIM model, atom radius (Å):", 0.01, 3)
        self._color(form, "color_sticks", "AIM model, stick color:")
        self._spin(form, "stick_radius", "AIM model, stick radius (Å):", 0.01, 3)
        self._spin(form, "stick_opacity", "AIM model, stick opacity:", 0.05, 2)
        self._spin(form, "molecule_opacity", "Translucent, opacity:", 0.05, 2)

        form = self._group(right, "Labels")
        self._check(form, "label_atoms", "Atom labels")
        self.checks["label_atoms"].setToolTip(
            "Name the atoms in the 3D view as in the tables and the 2D map"
        )
        self._check(form, "label_BCP", "Bond critical points")
        self._check(form, "label_RCP", "Ring critical points")
        self._check(form, "label_CCP", "Cage critical points")
        self.content = QComboBox()
        for key, text in settings.LABEL_CONTENTS.items():
            self.content.addItem(text, key)
        self.content.currentIndexChanged.connect(
            lambda _: self.set_value("label_content", self.content.currentData())
        )
        form.addRow("Text:", self.content)
        self._spin(form, "label_decimals", "Decimals:", 1, 0)
        self._spin(form, "label_size", "Font size:", 1, 0)
        self._check(form, "label_bold", "Bold")
        self._color(form, "color_label", "Text color:")

        form = self._group(right, "2D map")
        self._color(form, "color_map_positive", "∇²ρ, positive:")
        self._color(form, "color_map_negative", "∇²ρ, negative:")
        self._color(form, "color_map_low", "ρ, low:")
        self._color(form, "color_map_high", "ρ, high:")
        self._color(form, "color_map_lines", "Contour lines:")
        self._spin(form, "size_map_lines", "Contour line width (pt):", 0.1, 1)
        self._spin(form, "size_map_paths", "Bond path width (pt):", 0.5, 1)
        self._spin(form, "size_map_points", "Point size (pt):", 1, 1)
        self._spin(form, "size_map_text", "Atom name size (pt):", 1, 0)
        left.addStretch(1)
        right.addStretch(1)

        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        reset = buttons.addButton("Defaults", QDialogButtonBox.ButtonRole.ResetRole)
        reset.clicked.connect(self.reset)
        buttons.rejected.connect(self.close)
        layout.addWidget(buttons)
        no_default_button(self)
        self.refresh()

    # -- building ---------------------------------------------------------

    @staticmethod
    def _group(layout, title):
        box = QGroupBox(title)
        layout.addWidget(box)
        return QFormLayout(box)

    def _color(self, form, key, text):
        button = QPushButton()
        button.clicked.connect(lambda: self.pick_color(key))
        self.colors[key] = button
        form.addRow(text, button)

    def _spin(self, form, key, text, step, decimals):
        spin = QDoubleSpinBox() if decimals else QSpinBox()
        if decimals:
            spin.setDecimals(decimals)
        spin.setRange(*settings.LIMITS[key])
        spin.setSingleStep(step)
        spin.valueChanged.connect(lambda value: self.set_value(key, value))
        self.spins[key] = spin
        form.addRow(text, spin)

    def _check(self, form, key, text):
        check = QCheckBox(text)
        check.toggled.connect(lambda on: self.set_value(key, on))
        self.checks[key] = check
        form.addRow(check)

    # -- values -----------------------------------------------------------

    def refresh(self):
        """Show the current values without reporting them as changes."""
        for key, button in self.colors.items():
            color = self.values[key]
            text = "black" if qGray(QColor(color).rgb()) > 140 else "white"
            button.setText(color)
            button.setStyleSheet(f"background-color: {color}; color: {text}")
        widgets = [*self.spins.values(), *self.checks.values(), self.content]
        for widget in widgets:
            widget.blockSignals(True)
        for key, spin in self.spins.items():
            spin.setValue(self.values[key])
        for key, check in self.checks.items():
            check.setChecked(self.values[key])
        self.content.setCurrentIndex(
            self.content.findData(self.values["label_content"])
        )
        for widget in widgets:
            widget.blockSignals(False)
        self.show_preset()

    def set_value(self, key, value):
        self.values[key] = value
        self.show_preset()
        self.changed.emit({key: value})

    def pick_color(self, key):
        color = QColorDialog.getColor(QColor(self.values[key]), self)
        if color.isValid():
            self.set_value(key, color.name())
            self.refresh()

    def reset(self):
        """Back to the defaults, except for what the main window chooses."""
        self.apply_preset(settings.DEFAULT_PRESET)

    # -- presets ----------------------------------------------------------

    def _all_presets(self):
        names = sorted(self.presets, key=str.lower)
        return {
            settings.DEFAULT_PRESET: settings.preset_values({}),
            **{name: self.presets[name] for name in names},
        }

    def show_preset(self):
        """List the presets and select the one with the current values, if any."""
        presets, now = self._all_presets(), settings.preset_values(self.values)
        same = [name for name, values in presets.items() if values == now]
        name = self._preset if self._preset in same else (same or [""])[0]
        self.preset_choice.clear()
        self.preset_choice.addItems(list(presets))
        self.preset_choice.setCurrentIndex(list(presets).index(name) if name else -1)
        self.delete_button.setEnabled(name in self.presets)

    def apply_preset(self, name):
        new = self._all_presets()[name]
        self._preset = name
        self.values.update(new)
        self.refresh()
        self.changed.emit(dict(new))

    def save_preset(self):
        """Keep the current values under a name the user gives."""
        last = self._preset if self._preset in self.presets else ""
        text, accepted = QInputDialog.getText(self, "Save Preset", "Name:", text=last)
        if not accepted:
            return
        name = settings.preset_name(text)
        if not name:
            QMessageBox.warning(
                self, "Save Preset",
                f'Give a name other than "{settings.DEFAULT_PRESET}".',
            )  # fmt: skip
            return
        if name in self.presets and not self._sure(f'Replace the preset "{name}"?'):
            return
        self.presets[name] = settings.preset_values(self.values)
        self._preset = name
        self.show_preset()

    def delete_preset(self):
        """Forget the selected preset; the current values stay."""
        name = self.preset_choice.currentText()
        if name in self.presets and self._sure(f'Delete the preset "{name}"?'):
            del self.presets[name]
            self.show_preset()

    def _sure(self, question):
        yes = QMessageBox.StandardButton.Yes
        return QMessageBox.question(self, "Presets", question) == yes


def path_mesh(paths, radius, dashed):
    """Tubes along *paths*; those flagged in *dashed* are cut into dashes."""
    import pyvista as pv

    points, cells, offset = [], [], 0
    for path, dash in zip(paths, dashed):
        pieces = [path]
        if dash:
            along = np.r_[0, np.cumsum(np.linalg.norm(np.diff(path, axis=0), axis=1))]
            edges = np.arange(0, along[-1], 2 * _DASH)
            pieces = [
                np.stack(
                    [np.interp(np.linspace(a, a + _DASH, 5), along, x) for x in path.T],
                    axis=1,
                )
                for a in edges
                if a + _DASH <= along[-1]
            ]
        for piece in pieces:
            cells.append(np.r_[len(piece), np.arange(offset, offset + len(piece))])
            points.append(piece)
            offset += len(piece)
    if not points:
        return None
    mesh = pv.PolyData(np.vstack(points), lines=np.concatenate(cells))
    return mesh.tube(radius=radius, capping=True)


class AimDialog(QDialog):
    """Loads a .wfn file, lists its critical points and draws them."""

    def __init__(self, context, parent=None):
        super().__init__(parent)
        self.context = context
        self.wfn = None
        self.topology = None
        self.basins = None
        self.opening = False  # the reset of the document comes from this window
        self._atoms_next = False  # integrate as soon as the search has ended
        self.path = ""
        self._worker = None
        self._progress = None
        self.settings = settings.load_settings()
        self.presets = settings.load_presets()
        self._saved_settings = (self.settings, dict(self.presets))
        self.settings_dialog = None
        self.map_window = None
        self._deliver = None  # takes the result of the running calculation
        self._molecule = None  # that of the file; the host gets a copy it may change
        self._unread = None  # what a project held that could not be read, its molecule
        self._moved = None  # the status text from before the atoms were moved
        self._cancelled = False
        self._molecule_actors = {}  # name: (actor, its own opacity)
        self.setWindowTitle(f"{PLUGIN_NAME} (v{PLUGIN_VERSION})")
        self.setAcceptDrops(True)
        self.resize(860, 480)

        layout = QVBoxLayout(self)
        top = QHBoxLayout()
        self.open_button = QPushButton("Open WFN/WFX File...")
        self.open_button.setToolTip("Or drop the file on this window")
        self.open_button.clicked.connect(self.choose_file)
        self.file_label = QLabel("No file loaded. All values are in atomic units.")
        self.calculate_button = QPushButton("Calculate")
        self.calculate_button.setEnabled(False)
        self.calculate_button.clicked.connect(self.calculate)
        top.addWidget(self.open_button)
        top.addWidget(self.calculate_button)
        top.addWidget(self.file_label, 1)
        layout.addLayout(top)

        wanted = QHBoxLayout()
        wanted.addWidget(QLabel("Calculate:"))
        self.points_check = QCheckBox("Critical points and bond paths")
        self.points_check.setChecked(True)
        self.atoms_check = QCheckBox("Atomic charges and shared electrons")
        self.atoms_check.setToolTip(
            "Integrates the basins of the atoms, which takes much longer.\n"
            "Needs the critical points; they are searched too if there are none yet."
        )
        for check in (self.points_check, self.atoms_check):
            check.toggled.connect(self._update_buttons)
            wanted.addWidget(check)
        wanted.addStretch(1)
        layout.addLayout(wanted)

        shown = QHBoxLayout()
        shown.addWidget(QLabel("Show:"))
        self.checks = {}
        for key, text in _LAYERS.items():
            check = QCheckBox(text)
            check.setChecked(self.settings["show_" + key])
            check.toggled.connect(
                lambda on, k="show_" + key: self.change_settings({k: on})
            )
            shown.addWidget(check)
            self.checks[key] = check
        shown.addSpacing(12)
        shown.addWidget(QLabel("Model:"))
        self.model_choice = QComboBox()
        self.model_choice.setToolTip("How the 3D view shows the molecule")
        for key, text in settings.MOLECULE_MODES.items():
            self.model_choice.addItem(text, key)
        now = self.model_choice.findData(self.settings["molecule"])
        self.model_choice.setCurrentIndex(now)
        self.model_choice.currentIndexChanged.connect(self.change_model)
        shown.addWidget(self.model_choice)
        shown.addStretch(1)
        self.settings_button = QPushButton("Drawing Settings...")
        self.settings_button.clicked.connect(self.open_settings)
        shown.addWidget(self.settings_button)
        self.redraw_button = QPushButton("Redraw")
        self.redraw_button.setToolTip("Draw again after the 3D view was cleared")
        self.redraw_button.clicked.connect(self.draw)
        shown.addWidget(self.redraw_button)
        layout.addLayout(shown)

        self.tabs = QTabWidget()
        self.table = self._add_table("Critical Points", report.COLUMNS)
        self.table.itemSelectionChanged.connect(self.draw_selected)
        self.atom_table = self._add_table("Atoms", report.ATOM_COLUMNS)
        self.pair_table = self._add_table("Shared Electrons", report.PAIR_COLUMNS)
        layout.addWidget(self.tabs, 1)

        self.status = QLabel("")
        self.status.setWordWrap(True)
        layout.addWidget(self.status)

        bottom = QHBoxLayout()
        self.map_button = QPushButton("2D Map...")
        self.map_button.setToolTip("Map of ρ or ∇²ρ on a plane through the molecule")
        self.map_button.setEnabled(False)
        self.map_button.clicked.connect(self.open_map)
        bottom.addWidget(self.map_button)
        self.unselect_button = QPushButton("Unselect")
        self.unselect_button.setToolTip(
            "Remove the mark of the selected critical point"
        )
        self.unselect_button.setEnabled(False)
        self.unselect_button.clicked.connect(self.unselect)
        self.table.itemSelectionChanged.connect(
            lambda: self.unselect_button.setEnabled(bool(self.table.selectedItems()))
        )
        bottom.addWidget(self.unselect_button)
        self.export_button = QPushButton("Export CSV...")
        self.export_button.setEnabled(False)
        self.export_button.clicked.connect(self.export_csv)
        close_button = QPushButton("Close")
        close_button.clicked.connect(self.close)
        bottom.addStretch(1)
        bottom.addWidget(self.export_button)
        bottom.addWidget(close_button)
        layout.addLayout(bottom)
        no_default_button(self)

        # The host clears the 3D view on every redraw and does not tell plugins.
        self.timer = QTimer(self)
        self.timer.setInterval(_POLL_MS)
        self.timer.timeout.connect(self.follow_host)

    def _add_table(self, title, columns):
        table = QTableWidget(0, len(columns))
        table.setHorizontalHeaderLabels(columns)
        table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        table.horizontalHeader().setSectionResizeMode(
            QHeaderView.ResizeMode.ResizeToContents
        )
        self.tabs.addTab(table, title)
        return table

    @staticmethod
    def _fill(table, rows):
        table.setRowCount(len(rows))
        for r, cells in enumerate(rows):
            for c, text in enumerate(cells):
                table.setItem(r, c, QTableWidgetItem(text))

    def _forget_results(self):
        self.topology = self.basins = None
        self._atoms_next = False
        for table in (self.table, self.atom_table, self.pair_table):
            table.setRowCount(0)
        self.export_button.setEnabled(False)

    def _update_buttons(self):
        """Calculate adds what is checked and missing; Recalculate repeats the rest."""
        free = self._worker is None
        checks = (self.points_check, self.atoms_check)
        for check in checks:
            check.setEnabled(free)
        self.open_button.setEnabled(free)
        wanted = any(check.isChecked() for check in checks)
        again = wanted and not self._is_missing()
        self.calculate_button.setText("Recalculate" if again else "Calculate")
        self.calculate_button.setToolTip(
            "Calculate what is checked below again, with this version of the plugin"
            if again
            else "Calculate what is checked below"
        )
        self.calculate_button.setEnabled(free and wanted and self.wfn is not None)

    def _is_missing(self):
        """Whether something that is checked has not been calculated yet."""
        return (self.points_check.isChecked() and self.topology is None) or (
            self.atoms_check.isChecked() and self.basins is None
        )

    # -- loading ----------------------------------------------------------

    def choose_file(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open Wavefunction File", os.path.dirname(self.path),
            "Wavefunction files (*.wfn *.wfx);;All files (*)",
        )  # fmt: skip
        if path:
            self.load_file(path)

    def dragEnterEvent(self, event):
        """Take a wavefunction file, always as a copy.

        Accepting a proposed move would make the file manager delete the original.
        """
        copy = Qt.DropAction.CopyAction
        if (
            self._worker is None
            and event.possibleActions() & copy
            and dropped_file(event)
        ):
            event.setDropAction(copy)
            event.accept()
        else:
            event.ignore()

    def dragMoveEvent(self, event):
        self.dragEnterEvent(event)

    def dropEvent(self, event):
        self.dragEnterEvent(event)
        if event.isAccepted():
            path = dropped_file(event)
            # Later, because a message would freeze the file manager until it is closed.
            QTimer.singleShot(
                0, self, lambda: self.isVisible() and self.load_file(path)
            )

    def state_for_project(self):
        """The file and the results, if their molecule is the one shown."""
        if not self.isVisible():
            return {}
        if self._unread is not None and self.topology is None:
            state, molecule = self._unread
            current = self.context.current_molecule
            if current is not None and same_geometry(molecule, current):
                return state
        if not self.path or not self.is_shown():
            return {}
        # A path of another operating system stays as it is.
        found = os.path.exists(self.path)
        state = {"wfn": os.path.abspath(self.path) if found else self.path}
        if self.topology is not None:
            state["results"] = project.pack(self.wfn, self.topology, self.basins)
        return state

    def restore(self, path, results):
        """Show what a project holds: its results, or the file if there are none."""
        from rdkit import Chem

        expected = self.context.current_molecule
        unread = None
        if results is not None:
            try:
                molecule, topology, basins = project.unpack(results)
            except ValueError as exc:
                _LOG.warning("QTAIM Analyzer: the saved results are unusable: %s", exc)
                if expected is not None:
                    unread = {"wfn": path, "results": results}, Chem.Mol(expected)
            else:
                if self.take(molecule, path, expected):
                    self.atoms_check.setChecked(basins is not None)
                    self.show_result(topology, basins)
                return
        self.load_file(path, expected, new_document=False)
        if unread is not None:
            self._unread = unread  # saving the project again must not lose them
            self.status.setText(
                "The results saved in this project cannot be read: they are damaged or "
                "from a newer version of the plugin. While this window is open, "
                "saving the project keeps them until new ones are calculated.\n"
                + self.status.text()
            )

    def read(self, path):
        """The Wavefunction in *path*, or None after telling the user why not."""
        try:
            return read_wfn(path)
        except (OSError, WfnError, ValueError) as exc:
            _LOG.warning("QTAIM Analyzer: reading %s failed: %s", path, exc)
            QMessageBox.critical(
                self, "QTAIM Analyzer", f"Could not read the file:\n{exc}"
            )
            return None

    def load_file(self, path, expected=None, new_document=True):
        """Read *path* and show its molecule. Calculate starts the search.

        With *expected*, a file that does not hold that molecule is not shown. The
        molecule becomes a new document, except while the host opens a project.
        """
        if self._worker is not None:
            self.status.setText("A calculation is still running.")
            return
        wfn = self.read(path)
        if wfn is None or (new_document and not self.reset_document()):
            return
        if not self.take(wfn, path, expected):
            return
        self.status.setText("Press Calculate to search the critical points.")
        host = self.context.get_main_window()
        if new_document and host is not None:
            host.edit_actions_manager.reset_history()
            host.set_has_unsaved_changes(False)
            host.state_manager.update_window_title()

    def reset_document(self):
        """Empty the host as its own 3D files do; False if the user keeps the document.

        Otherwise the drawing, file name and undo history of the last molecule stay, and
        saving would write them together with the new one.
        """
        host = self.context.get_main_window()
        if host is None:
            return True
        if not host.state_manager.check_unsaved_changes():
            return False
        self.close_map()
        self.clear_overlay()
        self.opening = True
        try:
            host.edit_actions_manager.clear_all(skip_check=True)
        finally:
            self.opening = False
        return True

    def take(self, wfn, path, expected):
        """Make *wfn* the current one and show its molecule, if it is *expected*."""
        name = os.path.basename(path)
        if expected is not None and not same_geometry(build_molecule(wfn), expected):
            self.status.setText(
                f"{name} does not hold the molecule of this project and was not opened."
            )
            return False
        self.close_map()
        self.clear_overlay()
        self.wfn, self.path = wfn, path
        self._unread = None
        self._forget_results()
        self.points_check.setChecked(True)
        self.atoms_check.setChecked(False)
        self._update_buttons()
        self.map_button.setEnabled(True)
        cores = wfn.all_electrons - wfn.electrons
        extra = f" and {cores:.0f} core electrons" if cores > 0.5 else " electrons"
        self.file_label.setText(
            f"{shortened(name)}: {len(wfn.symbols)} atoms, "
            f"{wfn.electrons:g}{extra}. All values are in atomic units."
        )
        self.file_label.setToolTip(path)
        try:
            self.show_molecule(expected)
        except (RuntimeError, ValueError, AttributeError) as exc:
            _LOG.exception("QTAIM Analyzer: showing the molecule of %s failed", path)
            QMessageBox.warning(
                self, "QTAIM Analyzer", f"The molecule could not be shown:\n{exc}"
            )
        return True

    def is_shown(self):
        """Whether the host shows the molecule of the file, with its atoms in place.

        The host moves atoms within its molecule and makes a new one on undo, so only
        the geometry tells.
        """
        current = self.context.current_molecule
        return (
            self.wfn is not None
            and current is not None
            and same_geometry(self._molecule, current)
        )

    def show_molecule(self, present=None):
        """Show the molecule of the file, or *present*, the same one of a project.

        That one keeps its bond orders, charges and other properties.
        """
        from rdkit import Chem

        self._molecule = build_molecule(self.wfn)
        self._moved = None
        shown = present
        if shown is None:
            shown = Chem.Mol(self._molecule)
            self.context.current_molecule = shown
        self.context.draw_molecule_3d(shown)
        self.note_molecule_actors()
        self.timer.start()
        self.context.enter_3d_viewer_mode()
        self.context.reset_3d_camera()
        self.draw()

    def note_molecule_actors(self):
        """Remember what the host drew for the molecule, with its own opacity."""
        plotter = self.context.plotter
        before = self._molecule_actors
        self._molecule_actors = {}
        for name, actor in (dict(plotter.actors) if plotter else {}).items():
            if name in _ACTORS or name in _HOST_MARKS or not actor.IsA("vtkActor"):
                continue
            known, opacity = before.get(name, (None, None))
            if known is not actor:  # the opacity of a known one may be changed already
                opacity = actor.GetProperty().GetOpacity()
            self._molecule_actors[name] = (actor, opacity)

    def apply_molecule_mode(self, mode):
        """Show what the host drew normally, translucent or not at all."""
        for actor, opacity in self._molecule_actors.values():
            actor.SetVisibility(mode not in ("hidden", "aim"))
            if mode == "translucent":
                opacity *= self.settings["molecule_opacity"]
            actor.GetProperty().SetOpacity(opacity)

    def wavefunction(self):
        """The Wavefunction itself, read again if only saved results are here.

        None, after telling the user why, if it cannot be had.
        """
        if not isinstance(self.wfn, project.SavedMolecule):
            return self.wfn
        wfn = self.read(self.path)
        if wfn is None:
            return None
        same = (
            same_geometry(build_molecule(wfn), self._molecule)
            and abs(wfn.electrons - self.wfn.electrons) < 1e-3
            and (self.topology is None or self.topology.belongs_to(wfn))
        )
        if not same:
            QMessageBox.warning(
                self,
                "QTAIM Analyzer",
                f"{os.path.basename(self.path)} holds another molecule or calculation by now. "
                "Open it with Open WFN/WFX File... to analyze it.",
            )
            return None
        self.wfn = wfn
        return wfn

    def calculate(self):
        """Calculate what is checked and not there yet, or else all of it again."""
        if not self._is_missing():
            self.recalculate()
            return
        if self.topology is not None:
            self.integrate()
            return
        wfn = self.wavefunction() if self._worker is None else None
        if wfn is not None:
            self.start(wfn, lambda report: analyze(wfn, report), self.take_result, self)

    def recalculate(self):
        """Repeat what is checked; the old results stay until all new ones are there."""
        points, atoms = self.points_check.isChecked(), self.atoms_check.isChecked()
        wfn = self.wavefunction() if self._worker is None else None
        if wfn is None or not (points or atoms):
            return
        topology, basins = self.topology, self.basins

        def work(report):
            new = analyze(wfn, report) if points else topology
            maxima = [p.position for p in new.of_kind("NCP")]
            if atoms:
                return new, integrate(wfn, maxima, progress=report)
            # Basins belong to the maxima they were integrated for.
            before = [p.position for p in topology.of_kind("NCP")]
            same = len(maxima) == len(before) and np.allclose(
                maxima, before, rtol=0, atol=0.01
            )
            return new, basins if same else None

        def take(results):
            self.show_result(*results)
            self.context.mark_project_modified()

        self.start(wfn, work, take, self)

    def integrate(self):
        """Integrate the basins of the atoms."""
        wfn = self.wavefunction() if self._worker is None else None
        if wfn is None or self.topology is None:
            return
        maxima = [p.position for p in self.topology.of_kind("NCP")]
        self.start(
            wfn,
            lambda report: integrate(wfn, maxima, progress=report),
            self.take_basins,
            self,
        )

    def start(self, wfn, work, deliver, window):
        """Run *work* off the UI thread, then give its result to *deliver*.

        Only one calculation runs at a time. *window* waits behind the progress.
        """
        if self._worker is not None:
            return
        self._deliver = deliver
        self._cancelled = False
        self._worker = AnalysisWorker(wfn, work, self)
        self._update_buttons()
        self._progress = QProgressDialog("", "Cancel", 0, 100, window)
        self._progress.setWindowTitle("QTAIM Analyzer")
        self._progress.setWindowModality(Qt.WindowModality.WindowModal)
        self._progress.setAutoClose(False)
        self._progress.setAutoReset(False)
        self._progress.setMinimumWidth(360)
        self._progress.setMinimumDuration(_PROGRESS_AFTER_MS)
        self._progress.canceled.connect(self.cancel)
        self._worker.progress.connect(self.show_progress)
        self._worker.succeeded.connect(self.finish)
        self._worker.failed.connect(self.show_failure)
        self._worker.finished.connect(self._work_ended)
        self._worker.start()

    def finish(self, result):
        """Hand over a result, unless its molecule has gone meanwhile."""
        # A finished thread forgets the request to end, so the choice is noted here.
        if self._worker is None or self._cancelled or self.wfn is None:
            return
        self._deliver(result)

    def show_progress(self, stage, percent):
        if self._progress is not None:
            self._progress.setLabelText(stage)
            self._progress.setValue(percent)

    def cancel(self):
        """End the calculation; what was shown before it stays."""
        self._atoms_next = False
        if self._worker is not None:
            self._cancelled = True
            self._worker.requestInterruption()
            self.context.show_status_message(
                "QTAIM Analyzer: the calculation was cancelled."
            )

    def _close_progress(self):
        if self._progress is not None:
            self._progress.canceled.disconnect(self.cancel)
            self._progress.close()
            self._progress.deleteLater()
            self._progress = None

    def _work_ended(self):
        worker, self._worker = self._worker, None
        if worker is not None:
            worker.deleteLater()  # it would keep the wavefunction and old results
        self._close_progress()
        self._update_buttons()
        if self._atoms_next:
            self._atoms_next = False
            self.integrate()

    def show_failure(self, message):
        """Tell why it failed, unless it was cancelled meanwhile; old results stay."""
        if self._worker is None or self._cancelled:
            return
        self._close_progress()
        QMessageBox.critical(
            self, "QTAIM Analyzer", f"The calculation failed:\n{message}"
        )

    # -- results ----------------------------------------------------------

    def take_result(self, topology):
        """Show the result of a search; the atoms follow if they are wanted."""
        self.show_result(topology)
        self._atoms_next = self.atoms_check.isChecked()
        self.context.mark_project_modified()

    def take_basins(self, basins):
        """Show the result of an integration."""
        rows = self.table.selectionModel().selectedRows()
        self.show_result(self.topology, basins)
        if rows:  # the points are the same, so keep the marked one
            self.table.selectRow(rows[0].row())
        self.tabs.setCurrentWidget(self.atom_table)
        self.context.mark_project_modified()

    def show_result(self, topology, basins=None):
        self._forget_results()
        self.topology, self.basins = topology, basins
        self._update_buttons()
        self._fill(self.table, [report.row(self.wfn, p) for p in topology.points])
        text = report.summary(self.wfn, topology)
        if basins is not None:
            self._fill(self.atom_table, report.atom_rows(self.wfn, basins))
            self._fill(self.pair_table, report.pair_rows(self.wfn, topology, basins))
            text += "\n" + report.basin_summary(basins, self.wfn.all_electrons)
        cores = self.wfn.missing_cores()
        if cores:
            names = ", ".join(report.atom_label(self.wfn, k) for k in cores)
            text += (
                f"\nThe file lacks the core electrons of {names} (effective core "
                "potential): values near these atoms are unreliable. A .wfx file "
                "written by Gaussian includes them."
            )
        text += "\n" + report.calculated_with(topology, basins)
        if self._moved is None:
            self.status.setText(text)
        else:  # shown once the atoms are back in place
            self._moved = text
        self.export_button.setEnabled(True)
        self.draw()
        if self.map_window is not None:
            self.map_window.draw()

    def export_csv(self):
        """Write the table that is shown."""
        table = self.tabs.currentWidget()
        if table is self.table:
            name, text = "qtaim", report.to_csv(self.wfn, self.topology)
            version = self.topology.version
        elif self.basins is None:
            QMessageBox.information(
                self,
                "QTAIM Analyzer",
                "Check the atomic charges and press Calculate to fill this table first.",
            )
            return
        elif table is self.atom_table:
            rows = report.atom_rows(self.wfn, self.basins)
            name, text = "atoms", report.table_csv(report.ATOM_COLUMNS, rows)
        else:
            rows = report.pair_rows(self.wfn, self.topology, self.basins)
            name, text = "shared", report.table_csv(report.PAIR_COLUMNS, rows)
        if table is not self.table:
            version = self.basins.version
        text = report.csv_header(self.path, version) + text
        title = "Export " + self.tabs.tabText(self.tabs.currentIndex())
        start = f"{os.path.splitext(self.path)[0]}_{name}.csv"
        path, _ = QFileDialog.getSaveFileName(self, title, start, "CSV files (*.csv)")
        path = with_ending(self, path, ".csv") if path else ""
        if not path:
            return
        try:
            with open(path, "w", encoding="utf-8", newline="\n") as handle:
                handle.write(text)
        except OSError as exc:
            _LOG.warning("QTAIM Analyzer: writing %s failed: %s", path, exc)
            QMessageBox.critical(
                self, "QTAIM Analyzer", f"Could not write the file:\n{exc}"
            )
            return
        self.context.show_status_message(f"Wrote {path}")

    # -- 2D map -----------------------------------------------------------

    def open_map(self):
        if self.wfn is None:
            return
        if self.map_window is None:
            self.map_window = MapWindow(self)
        self.map_window.show()
        self.map_window.raise_()

    def close_map(self):
        """End the map, which belongs to the molecule that is about to go."""
        if self.map_window is not None:
            self._close_progress()  # it may be a child of the map window
            self.map_window.close()
            discard(self.map_window)
            self.map_window = None

    def draw_map(self):
        mesh = self.map_window.mesh() if self.map_window is not None else None
        if mesh is not None:
            self.context.plotter.add_mesh(
                mesh, name="aim_map", scalars="rgb", rgb=True, lighting=False,
                opacity=self.settings["map_opacity"], pickable=False,
                reset_camera=False, render=False,
            )  # fmt: skip

    # -- drawing settings -------------------------------------------------

    def open_settings(self):
        if self.settings_dialog is None:
            self.settings_dialog = DrawingSettingsDialog(
                self.settings, self.presets, self
            )
            self.settings_dialog.changed.connect(self.change_settings)
            self.settings_dialog.finished.connect(self.save_settings)
        self.settings_dialog.show()
        self.settings_dialog.raise_()

    def change_settings(self, new):
        """Take over and draw the changed values."""
        self.store_settings(new)
        self.draw()
        if self.map_window is not None:
            self.map_window.draw()

    def store_settings(self, new):
        self.settings = settings.sanitize({**self.settings, **new})

    def save_settings(self, *_args):
        """Write changed settings; called when a window closes, not on each change."""
        now = (self.settings, dict(self.presets))
        if now != self._saved_settings:
            if settings.save_settings(*now):
                self._saved_settings = now
            else:
                self.context.show_status_message(
                    "QTAIM Analyzer: the settings could not be saved."
                )

    # -- 3D view ----------------------------------------------------------

    def clear_overlay(self):
        plotter = self.context.plotter
        if plotter is None:
            return
        for name in _ACTORS:
            plotter.remove_actor(name, render=False)
        plotter.render()

    def _add(self, name, mesh, color, opacity=None):
        self.context.plotter.add_mesh(
            mesh, name=name, color=color, opacity=self.settings["opacity"] if opacity is None else opacity,
            smooth_shading=True, pickable=False, reset_camera=False, render=False,
        )  # fmt: skip

    def draw(self, *_args):
        """Draw the checked layers, replacing what was drawn before."""
        if self.wfn is None or self.context.plotter is None:
            return
        import pyvista as pv

        self.clear_overlay()
        if not self.is_shown():
            return
        if self._moved is not None:  # the atoms are back in place
            self.status.setText(self._moved)
            self._moved = None
        options = self.settings
        self.refresh_molecule()
        if options["molecule"] == "aim":
            self.draw_model()
        self.draw_map()
        if options["label_atoms"]:
            names = [
                report.atom_label(self.wfn, k) for k in range(len(self.wfn.symbols))
            ]
            self._add_labels("aim_names", self.wfn.coords * BOHR_TO_ANGSTROM, names)
        if self.topology is None:  # not calculated yet
            self.context.plotter.render()
            return
        sphere = pv.Sphere(
            radius=options["point_radius"], theta_resolution=20, phi_resolution=20
        )
        for kind in ("BCP", "RCP", "CCP", "NCP"):
            points = self.topology.of_kind(kind)
            if points and options.get("show_" + kind, True):
                centers = np.array([p.position for p in points]) * BOHR_TO_ANGSTROM
                mesh = pv.PolyData(centers).glyph(
                    geom=sphere, scale=False, orient=False
                )
                self._add("aim_" + kind, mesh, options.get("color_" + kind, "#7f7f7f"))
        bonds = [p for p in self.topology.of_kind("BCP") if p.paths]
        if bonds and options["show_paths"]:
            mesh = path_mesh(
                [path * BOHR_TO_ANGSTROM for p in bonds for path in p.paths],
                options["path_radius"],
                [
                    options["dash_weak"] and p.rho < options["weak_rho"]
                    for p in bonds
                    for _ in p.paths
                ],
            )
            if mesh is not None:
                self._add("aim_paths", mesh, options["color_paths"])
        self.draw_labels()
        self.draw_selected()

    def draw_model(self):
        """The AIM model: small atoms on thin sticks that leave the paths visible."""
        import pyvista as pv

        options = self.settings
        coords = self.wfn.coords * BOHR_TO_ANGSTROM
        sphere = pv.Sphere(
            radius=options["atom_radius"], theta_resolution=24, phi_resolution=24
        )
        atoms = pv.PolyData(coords).glyph(geom=sphere, scale=False, orient=False)
        self._add("aim_atoms", atoms, options["color_atoms"], 1.0)
        bonds = [
            coords[[bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()]]
            for bond in self._molecule.GetBonds()
        ]
        sticks = path_mesh(bonds, options["stick_radius"], [False] * len(bonds))
        if sticks is not None:
            self._add(
                "aim_sticks", sticks, options["color_sticks"], options["stick_opacity"]
            )

    def host_has_redrawn(self):
        """Whether the actors of the molecule were replaced since they were noted."""
        present = self.context.plotter.actors
        return any(
            present.get(name) is not actor
            for name, (actor, _) in self._molecule_actors.items()
        )

    def refresh_molecule(self):
        if self.host_has_redrawn():
            self.note_molecule_actors()
        self.apply_molecule_mode(self.settings["molecule"])

    def follow_host(self):
        """Put the overlay and the display mode back after the host has redrawn."""
        try:
            if self.context.plotter is None or not self.host_has_redrawn():
                return
            if self.is_shown():
                self.draw()
                return
            current = self.context.current_molecule
            if current is not None and same_atoms(self._molecule, current):
                # Moved atoms: the results come back if this is undone.
                if self._moved is None:
                    self._moved = self.status.text()
                self.status.setText(
                    "The atoms are not where the file has them, so nothing is drawn. "
                    "Undo the change, or open the file again."
                )
                self.apply_molecule_mode("normal")
                self.note_molecule_actors()
                self.clear_overlay()
                return
            # Another molecule is shown now: this one's points do not belong to it.
            self.timer.stop()
            self._molecule_actors = {}
            if self._worker is not None:  # its result is of no use any more
                self._cancelled = True
                self._worker.requestInterruption()
            self.close_map()
            self.wfn, self._molecule, self._moved = None, None, None
            self._forget_results()
            self._update_buttons()
            self.map_button.setEnabled(False)
            self.clear_overlay()
            self.status.setText(
                "The 3D view shows another molecule now. Open the file again to "
                "see its critical points."
            )
        except (RuntimeError, AttributeError) as exc:
            self.timer.stop()
            _LOG.warning("QTAIM Analyzer: following the 3D view failed: %s", exc)

    def change_model(self):
        """Show the molecule in the chosen way."""
        self.change_settings({"molecule": self.model_choice.currentData()})

    def draw_labels(self):
        """Label the points of the kinds chosen in the settings, if they are shown."""
        options = self.settings
        labels = [
            (p.position * BOHR_TO_ANGSTROM, text)
            for p in self.topology.points
            if options.get("label_" + p.kind) and options.get("show_" + p.kind)
            for text in [
                report.label(p, options["label_content"], options["label_decimals"])
            ]
            if text
        ]
        if labels:
            positions, texts = zip(*labels)
            self._add_labels("aim_labels", np.array(positions), list(texts))

    def _add_labels(self, name, positions, texts):
        options = self.settings
        actor = self.context.plotter.add_point_labels(
            positions, texts, name=name, font_size=options["label_size"],
            bold=options["label_bold"], text_color=options["color_label"],
            shape=None, show_points=False, always_visible=True, pickable=False,
            reset_camera=False, render=False,
        )  # fmt: skip
        # VTK leaves out labels that overlap, and a neighbour's would name the atom.
        actor.GetMapper().SetPlaceAllLabels(True)

    def selected_point(self):
        """The critical point of the selected row, or None."""
        rows = self.table.selectionModel().selectedRows()
        return self.topology.points[rows[0].row()] if self.topology and rows else None

    def unselect(self):
        self.table.setCurrentItem(None)
        self.table.clearSelection()

    def draw_selected(self):
        """Mark the critical point of the selected row."""
        plotter = self.context.plotter
        if self.topology is None or plotter is None or not self.is_shown():
            return
        import pyvista as pv

        plotter.remove_actor("aim_selected", render=False)
        point = self.selected_point()
        if point is not None:
            center = point.position * BOHR_TO_ANGSTROM
            marker = pv.Sphere(
                radius=1.5 * self.settings["point_radius"], center=center
            )
            self._add("aim_selected", marker, self.settings["color_selected"])
        plotter.render()

    def closeEvent(self, event):
        self._leave()
        super().closeEvent(event)

    def reject(self):
        """Esc: hides the dialog, in some versions of Qt without a closeEvent."""
        self._leave()
        super().reject()

    def _leave(self):
        """End the calculation and take the overlay away; may be called twice."""
        self.timer.stop()
        if self.settings_dialog is not None:  # a change there would draw again
            self.settings_dialog.close()
        self.save_settings()
        self._atoms_next = False
        worker, self._worker = self._worker, None
        if worker is not None:
            for signal in (
                worker.progress,
                worker.succeeded,
                worker.failed,
                worker.finished,
            ):
                signal.disconnect()
            worker.requestInterruption()
            worker.wait()
        self._close_progress()
        try:
            self.close_map()
            self.apply_molecule_mode("normal")
            self.clear_overlay()
        except (RuntimeError, AttributeError) as exc:  # the host is shutting down
            _LOG.warning("QTAIM Analyzer: removing the 3D overlay failed: %s", exc)
