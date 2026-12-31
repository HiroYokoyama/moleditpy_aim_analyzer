"""The QTAIM Analyzer window and its overlay in the 3D view."""

from __future__ import annotations

import hashlib
import logging
import ntpath
import os

import numpy as np
from PySide6.QtCore import Qt, QThread, QTimer, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QMessageBox,
    QProgressDialog,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
)

from . import PLUGIN_NAME, PLUGIN_VERSION, project, report, settings
from .basins import integrate
from .map_window import CSV_ENDINGS, MapWindow, with_ending
from .results import (
    Results,
    is_result_file,
    load_results,
    save_results,
)
from .results_button import ResultsButton
from .settings_window import DrawingSettingsDialog, no_default_button
from .topology import analyze
from .wavefunction import BOHR_TO_ANGSTROM, WfnError, read_wfn

_LOG = logging.getLogger(__name__)
_RESULTS = "QTAIM Analyzer"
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
_HOST_MARKS = (
    "selection_highlight",
    "move_group_highlight",
    "move_selected_atoms_highlight",
)
#: Results of other analyzers in the same 3D view.
_OTHER_ANALYZERS = ("nci_", "elf_", "igmh_", "esp_", "fukui_")
_POLL_MS = 250
_STOP_MS = 2000  # a closing window waits this long for its calculation
_PROGRESS_AFTER_MS = 400  # shorter searches show no progress window
_DASH = 0.12  # angstrom
_NO_FILE = "No file loaded. All values are in atomic units."


_abandoned = set()  # calculations that end later than their window


def is_wfn_path(path):
    return isinstance(path, str) and path.lower().endswith((".wfn", ".wfx"))


def same_path(first, second):
    """Whether two paths name the same file."""
    return bool(first and second) and os.path.normcase(
        os.path.abspath(first)
    ) == os.path.normcase(os.path.abspath(second))


def file_digest(path):
    """A digest of the content of a file, or None if it cannot be read."""
    try:
        with open(path, "rb") as handle:
            return hashlib.sha256(handle.read()).digest()
    except OSError:
        return None


def dropped_file(event):
    """The first wavefunction file of a drag, or None."""
    for url in event.mimeData().urls():
        path = url.toLocalFile()
        if is_wfn_path(path) and os.path.isfile(path):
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
    charges = getattr(wfn, "charges", None)
    real_indices = []
    for index, (symbol, xyz) in enumerate(
        zip(wfn.symbols, wfn.coords * BOHR_TO_ANGSTROM)
    ):
        if charges is not None and charges[index] <= 0.0:
            number = 0  # a ghost atom is shown as a dummy
        else:
            try:
                number = 1 if symbol in ("D", "T") else table.GetAtomicNumber(symbol)
            except RuntimeError:
                number = 0  # a ghost atom or an unknown label is shown as a dummy
        atom = Chem.Atom(number)
        atom.SetNoImplicit(True)
        mol.AddAtom(atom)
        conformer.SetAtomPosition(index, Point3D(*map(float, xyz)))
        if number > 0:
            real_indices.append(index)
    mol.AddConformer(conformer)
    if len(real_indices) == len(wfn.symbols):
        if real_indices:
            rdDetermineBonds.DetermineConnectivity(mol)
    elif len(real_indices) >= 2:
        sub = Chem.RWMol()
        sub_conf = Chem.Conformer(len(real_indices))
        for sub_idx, orig_idx in enumerate(real_indices):
            sub_atom = Chem.Atom(mol.GetAtomWithIdx(orig_idx).GetAtomicNum())
            sub_atom.SetNoImplicit(True)
            sub.AddAtom(sub_atom)
            sub_conf.SetAtomPosition(sub_idx, conformer.GetAtomPosition(orig_idx))
        sub.AddConformer(sub_conf)
        rdDetermineBonds.DetermineConnectivity(sub)
        for bond in sub.GetBonds():
            mol.AddBond(
                real_indices[bond.GetBeginAtomIdx()],
                real_indices[bond.GetEndAtomIdx()],
                bond.GetBondType(),
            )
    result = mol.GetMol()
    result.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(result)
    return result


def share_molecule(context, mol):
    """Make *mol*, whose bonds come from the distances alone, the host's molecule.

    MoleditPy then offers no 3D optimization and takes the properties from the atoms,
    as for an XYZ file read without bond orders.
    """
    mol.SetIntProp("_xyz_skip_checks", 1)
    host = context.get_main_window()
    if host is not None:
        host.is_xyz_derived = True
    context.current_molecule = mol


def same_atoms(first, second):
    """Whether two molecules consist of the same elements in the same order.

    A dummy agrees with every element: up to version 0.8.8 a ghost atom was given to the
    host, and so to its projects, as the element in its label.
    """
    if first.GetNumAtoms() != second.GetNumAtoms():
        return False
    pairs = zip(first.GetAtoms(), second.GetAtoms())
    return all(
        0 in numbers or numbers[0] == numbers[1]
        for numbers in ((a.GetAtomicNum(), b.GetAtomicNum()) for a, b in pairs)
    )


def same_geometry(first, second, tolerance=0.01):
    """Whether two molecules have the same atoms in the same places (angstrom)."""
    if not same_atoms(first, second) or not second.GetNumConformers():
        return False
    shift = first.GetConformer().GetPositions() - second.GetConformer().GetPositions()
    return bool(abs(shift).max() < tolerance)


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
        self.results_for = None  # the file that the host had open with these results
        self._worker = None
        self._progress = None
        self.settings = settings.load_settings()
        self.presets = settings.load_presets()
        self.map_presets = settings.load_map_presets()
        self._saved_settings = self._all_settings()
        self.settings_dialog = None
        self.map_window = None
        self._deliver = None  # takes the result of the running calculation
        self._molecule = None  # that of the file; the host gets a copy it may change
        self._unread = None  # what a project held that could not be read, its molecule
        self._moved = None  # the status text of results that are not drawn now
        self._reason = ""  # why they are not
        self._mark_later = False  # new results came while another molecule is shown
        self._own_actors = {}  # as drawn last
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
        self.file_label = QLabel(_NO_FILE)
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
        self.results_button = ResultsButton(
            self, "QTAIM Analyzer", "qtaim", self.load_saved, self._say
        )
        bottom.addWidget(self.results_button)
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
        """Show what a project holds: its results, or the file if there are none.

        False if neither could be used.
        """
        from rdkit import Chem

        if self._worker is not None:
            self._stop_worker()
            self._update_buttons()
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
                taken = self.take(molecule, path, expected)
                if taken:
                    self.atoms_check.setChecked(basins is not None)
                    self.show_result(topology, basins)
                return taken
        taken = self.load_file(path, expected, new_document=False)
        if unread is not None:
            self._unread = unread  # saving the project again must not lose them
            self.status.setText(
                "The results saved in this project cannot be read: they are damaged or "
                "from a newer version of the plugin. While this window is open, "
                "saving the project keeps them until new ones are calculated.\n"
                + self.status.text()
            )
        return taken

    def read(self, path):
        """The Wavefunction in *path*, or None after telling the user why not."""
        try:
            digest = file_digest(path)
            if is_result_file(path):
                wfn, _ = self._read_results(path)
            else:
                wfn = read_wfn(path)
            wfn.file_digest = digest
            return wfn
        except (OSError, WfnError, ValueError) as exc:
            _LOG.warning("QTAIM Analyzer: reading %s failed: %s", path, exc)
            QMessageBox.critical(
                self, "QTAIM Analyzer", f"Could not read the file:\n{exc}"
            )
            return None

    def is_busy(self):
        return self._worker is not None

    def results_writer(self):
        """A function that saves the present results to a path, or None."""
        wfn, topology, basins = self.wfn, self.topology, self.basins
        if wfn is None or topology is None:
            return None

        def write(path):
            source = wfn
            if isinstance(wfn, project.SavedMolecule):  # from a project
                if is_result_file(self.path):
                    source, _ = self._read_results(self.path)
                else:
                    source = read_wfn(self.path)
                if not topology.belongs_to(source):
                    raise WfnError("The wavefunction file holds something else by now.")
            data = {"results": project.pack(source, topology, basins)}
            results = Results({"wfn": source}, data=data, version=PLUGIN_VERSION)
            save_results(path, _RESULTS, results)
            if self.wfn is source and same_path(path, self.path):
                source.file_digest = file_digest(path)

        return write

    @staticmethod
    def _read_results(path):
        """(Wavefunction, (Topology, Basins or None)) of a result file."""
        saved = load_results(path, _RESULTS)
        _, topology, basins = project.unpack(saved.data.get("results"))
        if not topology.belongs_to(saved.wfn):
            raise WfnError("The result file is damaged.")
        return saved.wfn, (topology, basins)

    def load_saved(self, path):
        """Show a result file; the host keeps its document if it has the molecule."""
        if self._worker is not None:
            self.status.setText("A calculation is still running.")
            return False
        try:
            digest = file_digest(path)
            wfn, results = self._read_results(path)
            wfn.file_digest = digest
        except (OSError, ValueError, MemoryError) as exc:
            _LOG.warning("QTAIM Analyzer: reading %s failed: %s", path, exc)
            QMessageBox.critical(
                self, "QTAIM Analyzer", f"Could not read the file:\n{exc}"
            )
            return False
        present = self.context.current_molecule
        if present is not None and not same_geometry(build_molecule(wfn), present):
            present = None
        if not self._load(wfn, path, present, present is None):
            return False
        topology, basins = results
        self.atoms_check.setChecked(basins is not None)
        self.show_result(topology, basins)
        return True

    def load_file(self, path, expected=None, new_document=True):
        """Read *path* and show its molecule. Calculate starts the search.

        With *expected*, a file that does not hold that molecule is not shown. The
        molecule becomes a new document, except while the host opens a project.
        Returns whether the file is shown.
        """
        if self._worker is not None:
            self.status.setText("A calculation is still running.")
            return False
        wfn = self.read(path)
        if wfn is None:
            return False
        return self._load(wfn, path, expected, new_document)

    def _load(self, wfn, path, expected, new_document):
        if new_document and not self.reset_document():
            return False
        if not self.take(wfn, path, expected):
            return False
        self.status.setText("Press Calculate to search the critical points.")
        if new_document:
            self._start_history()
        return True

    def _start_history(self):
        """Make the loaded molecule the state that Undo returns to."""
        host = self.context.get_main_window()
        if host is not None:
            host.edit_actions_manager.reset_history()  # marks the document as changed
            host.set_has_unsaved_changes(False)
            host.state_manager.update_window_title()

    def load_current(self, path):
        """Load the file that the host shows already.

        Its molecule stays, with the bond orders of the user, unless its atoms were
        moved. Then the user is asked, as for any other file.
        """
        if self._worker is not None:
            self.status.setText("A calculation is still running.")
            return
        wfn = self.read(path)
        if wfn is None:
            return
        present = self.context.current_molecule
        if present is None or not same_geometry(build_molecule(wfn), present):
            if self._load(wfn, path, None, True):
                self.context.set_current_file(path)
            return
        self._load(wfn, path, present, False)
        host = self.context.get_main_window()
        if host is None:
            return
        actions = host.edit_actions_manager
        unchanged = not host.state_manager.has_unsaved_changes
        if unchanged and len(actions.undo_stack) <= 1 and not actions.redo_stack:
            self._start_history()  # else the first Undo empties the document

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
        name = ntpath.basename(path)
        if expected is not None and not same_geometry(build_molecule(wfn), expected):
            self.status.setText(
                f"{name} does not hold the molecule of this project and was not opened."
            )
            return False
        self.close_map()
        self.clear_overlay()
        self.wfn, self.path = wfn, path
        # The host may still show the wavefunction file; the results belong to it.
        opened = self.context.get_current_file()
        self.results_for = opened if is_result_file(path) else None
        self._unread = None
        self._forget_results()
        self.points_check.setChecked(True)
        self.atoms_check.setChecked(False)
        self._update_buttons()
        self.map_button.setEnabled(True)
        self._describe_file()
        try:
            self.show_molecule(expected)
        except (RuntimeError, ValueError, AttributeError) as exc:
            _LOG.exception("QTAIM Analyzer: showing the molecule of %s failed", path)
            QMessageBox.warning(
                self, "QTAIM Analyzer", f"The molecule could not be shown:\n{exc}"
            )
        return True

    def _describe_file(self):
        wfn, name = self.wfn, ntpath.basename(self.path)
        cores = wfn.all_electrons - wfn.electrons
        extra = f" and {cores:.0f} core electrons" if cores > 0.5 else " electrons"
        warning = report.missing_electrons_note(wfn)
        warning = f"\n{warning}" if warning else ""
        self.file_label.setText(
            f"{shortened(name)}: {len(wfn.symbols)} atoms, "
            f"{wfn.electrons:g}{extra}. All values are in atomic units.{warning}"
        )
        self.file_label.setToolTip(self.path)

    def is_shown(self):
        """Whether the host shows the molecule of the file, with its atoms in place."""
        return self.wfn is not None and not self._why_hidden()

    def _why_hidden(self):
        """What to tell the user if the results do not belong to the 3D view, or "".

        The host moves atoms within its molecule and makes a new one on undo, so only
        the geometry tells. Another file may hold the same geometry.
        """
        opened = self.context.get_current_file()
        if is_wfn_path(opened) and not any(
            p and same_path(opened, p) for p in (self.path, self.results_for)
        ):
            return (
                f"MoleditPy shows {ntpath.basename(opened)} now, but these results belong "
                f"to {ntpath.basename(self.path)}, so nothing is drawn. Choose QTAIM "
                "Analyzer in the menu again to load the new file."
            )
        current = self.context.current_molecule
        if current is not None and same_geometry(self._molecule, current):
            return ""
        if current is not None and same_atoms(self._molecule, current):
            return (
                "The atoms are not where the file has them, so nothing is drawn. "
                "Undo the change, or open the file again."
            )
        return (
            "The 3D view shows another molecule now, so nothing is drawn. The results of "
            f"{ntpath.basename(self.path)} come back with its molecule."
        )

    def _say(self, text):
        """Show *text* as the status, at once or when the results are drawn again."""
        if self._moved is None:
            self.status.setText(text)
        else:
            self._moved = text

    def _mark_modified(self):
        """New results change the project, once their molecule is the one shown."""
        self._mark_later = not self.is_shown()
        if not self._mark_later:
            self.context.mark_project_modified()

    def show_molecule(self, present=None):
        """Show the molecule of the file, or *present*, the same one of a project.

        That one keeps its bond orders, charges and other properties.
        """
        from rdkit import Chem

        self._molecule = build_molecule(self.wfn)
        self._moved, self._reason, self._mark_later = None, "", False
        shown = present
        if shown is None:
            shown = Chem.Mol(self._molecule)
            share_molecule(self.context, shown)
        else:
            self.context.draw_molecule_3d(shown)
        self.note_molecule_actors()
        self.timer.start()
        self.context.enter_3d_viewer_mode()
        self.context.reset_3d_camera()
        self.draw()

    def _host_actors(self):
        plotter = self.context.plotter
        return {
            name: actor
            for name, actor in (dict(plotter.actors) if plotter else {}).items()
            if name not in _ACTORS
            and name not in _HOST_MARKS
            and not name.startswith(_OTHER_ANALYZERS)
            and actor.IsA("vtkActor")
        }

    def note_molecule_actors(self):
        """Remember what the host drew for the molecule, with its own opacity."""
        before = self._molecule_actors
        self._molecule_actors = {}
        for name, actor in self._host_actors().items():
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

        Also read again if the file was written anew meanwhile; the results of its old
        content are dropped then. None, after telling the user why, if it cannot be had.
        """
        saved = isinstance(self.wfn, project.SavedMolecule)
        if not saved:
            digest = file_digest(self.path)
            if digest is None or digest == self.wfn.file_digest:
                return self.wfn  # a deleted file is still in memory
        wfn = self.read(self.path)
        if wfn is None:
            return None
        same = same_geometry(build_molecule(wfn), self._molecule)
        if saved:
            same = (
                same
                and abs(wfn.electrons - self.wfn.electrons) < 1e-3
                and (self.topology is None or self.topology.belongs_to(wfn))
            )
        if not same:
            QMessageBox.warning(
                self,
                "QTAIM Analyzer",
                f"{ntpath.basename(self.path)} holds another molecule or calculation by now. "
                "Open it with Open WFN/WFX File... to analyze it.",
            )
            return None
        self.wfn = wfn
        self._describe_file()
        if not saved:
            self._forget_results()
            self._update_buttons()
            if self.map_window is not None:
                self.map_window.forget()
            self._say(
                f"{ntpath.basename(self.path)} was written again, so the results of its old "
                "content were removed."
            )
            self.draw()
        return wfn

    def calculate(self):
        """Calculate what is checked and not there yet, or else all of it again."""
        if self._worker is not None or self.wavefunction() is None:
            return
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
            self._mark_modified()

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
        self._mark_modified()

    def take_basins(self, basins):
        """Show the result of an integration."""
        rows = self.table.selectionModel().selectedRows()
        self.show_result(self.topology, basins)
        if rows:  # the points are the same, so keep the marked one
            self.table.selectRow(rows[0].row())
        self.tabs.setCurrentWidget(self.atom_table)
        self._mark_modified()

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
        cores = report.missing_cores_note(self.wfn)
        if cores:
            text += "\n" + cores
        text += "\n" + report.calculated_with(topology, basins)
        self._say(text)
        self.export_button.setEnabled(True)
        self.draw()
        if self.map_window is not None:
            self.map_window.draw()

    def export_csv(self):
        """Write the table that is shown."""
        if self.wfn is None or self.topology is None:
            return
        table = self.tabs.currentWidget()
        if table is self.table:
            name, text = "qtaim", report.to_csv(self.wfn, self.topology)
            version = self.topology.version
            notes = report.point_notes(self.wfn, self.topology)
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
            notes = report.basin_notes(self.wfn, self.basins)
        text = (
            report.csv_header(self.path, version, *notes, *report.file_notes(self.wfn))
            + text
        )
        title = "Export " + self.tabs.tabText(self.tabs.currentIndex())
        start = f"{os.path.splitext(self.path)[0]}_{name}.csv"
        path, _ = QFileDialog.getSaveFileName(self, title, start, "CSV files (*.csv)")
        path = with_ending(self, path, ".csv", CSV_ENDINGS) if path else ""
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
            self.map_window.in_3d.blockSignals(True)
            try:
                self.map_window.close()
            finally:
                self.map_window.in_3d.blockSignals(False)
            discard(self.map_window)
            self.map_window = None

    def draw_map(self):
        import pyvista as pv

        shown = self.map_window.mesh() if self.map_window is not None else None
        if shown is not None:
            mesh, pixels = shown
            texture = pv.Texture(pixels)
            texture.SetInterpolate(True)
            texture.SetMipmap(True)  # smooth when seen from far or at an angle
            self.context.plotter.add_mesh(
                mesh, name="aim_map", texture=texture, lighting=False,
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

    def _all_settings(self):
        return self.settings, dict(self.presets), dict(self.map_presets)

    def save_settings(self, *_args):
        """Write changed settings; called when a window closes, not on each change."""
        now = self._all_settings()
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
        self._own_actors = {}
        plotter.render()

    def _note_own_actors(self):
        """Remember what this window drew, to see when the host has removed it."""
        actors = dict(self.context.plotter.actors)
        self._own_actors = {k: actors[k] for k in _ACTORS if k in actors}

    def _add(self, name, mesh, color, opacity=None):
        self.context.plotter.add_mesh(
            mesh, name=name, color=color, opacity=self.settings["opacity"] if opacity is None else opacity,
            smooth_shading=True, pickable=False, reset_camera=False, render=False,
        )  # fmt: skip

    def draw(self, *_args):
        """Draw the checked layers, replacing what was drawn before."""
        if self.wfn is None or self.context.plotter is None:
            return
        self.clear_overlay()
        if not self.is_shown():
            return
        if self._moved is not None:  # the molecule is back
            self.status.setText(self._moved)
            self._moved = None
        self._reason = ""
        if self._mark_later:
            self._mark_modified()
        self._draw_all()
        self._note_own_actors()

    def _draw_all(self):
        import pyvista as pv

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
        """Whether actors of the molecule or of this window were removed or replaced.

        What others add does not count: two analyzers would draw without end.
        """
        drawn = {name: actor for name, (actor, _) in self._molecule_actors.items()}
        drawn.update(self._own_actors)
        if not drawn:
            return bool(self._host_actors())
        actors = dict(self.context.plotter.actors)
        return any(actors.get(name) is not actor for name, actor in drawn.items())

    def refresh_molecule(self):
        noted = {name: actor for name, (actor, _) in self._molecule_actors.items()}
        if self._host_actors() != noted:
            self.note_molecule_actors()
        self.apply_molecule_mode(self.settings["molecule"])

    def follow_host(self):
        """Put the overlay and the display mode back after the host has redrawn."""
        try:
            if self.wfn is None or self.context.plotter is None:
                return
            reason = self._why_hidden()
            if reason == self._reason and not self.host_has_redrawn():
                return
            if not reason:
                self.draw()
                return
            # The results stay in memory and come back with their molecule.
            if self._moved is None:
                self._moved = self.status.text()
            self._reason = reason
            self.status.setText(reason)
            self.apply_molecule_mode("normal")
            self.note_molecule_actors()
            self.clear_overlay()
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
            if options.get("label_" + p.kind) and options.get("show_" + p.kind, True)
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
        self._note_own_actors()
        plotter.render()

    def closeEvent(self, event):
        self._leave()
        super().closeEvent(event)

    def reject(self):
        """Esc: hides the dialog, in some versions of Qt without a closeEvent."""
        self._leave()
        super().reject()

    def _stop_worker(self):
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
            if worker.wait(_STOP_MS):
                worker.deleteLater()
            else:  # it ends at its next check; its result goes nowhere
                worker.setParent(None)
                _abandoned.add(worker)
                worker.finished.connect(lambda: _abandoned.discard(worker))
        self._close_progress()

    def _leave(self):
        """End the calculation and take the overlay away; may be called twice."""
        self.timer.stop()
        if self.settings_dialog is not None:  # a change there would draw again
            self.settings_dialog.close()
        self.save_settings()
        self._stop_worker()
        try:
            self.close_map()
            self.apply_molecule_mode("normal")
            self.clear_overlay()
        except (RuntimeError, AttributeError) as exc:  # the host is shutting down
            _LOG.warning("QTAIM Analyzer: removing the 3D overlay failed: %s", exc)
