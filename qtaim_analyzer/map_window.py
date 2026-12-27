"""The 2D map window: the density or its Laplacian on a plane through three atoms."""

from __future__ import annotations

import logging
import os

import numpy as np
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
from matplotlib.colors import to_rgb
from matplotlib.figure import Figure
from PySide6.QtGui import QValidator
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
)

from . import report, section, settings
from .wavefunction import BOHR_TO_ANGSTROM

_LOG = logging.getLogger(__name__)
_LAYERS = {
    "map_fill": "Filled",
    "map_lines": "Contour lines",
    "map_atoms": "Atoms",
    "map_labels": "Atom labels",
    "map_cps": "Critical points",
    "map_paths": "Bond paths",
}


def with_ending(window, path, ending):
    """*path* with *ending* if it has none, as not every file dialog adds it.

    Empty if that file exists and the user keeps it.
    """
    if os.path.splitext(path)[1]:
        return path
    path += ending
    if not os.path.exists(path):
        return path
    answer = QMessageBox.question(
        window,
        "QTAIM Analyzer",
        f"{os.path.basename(path)} exists already. Replace it?",
    )
    return path if answer == QMessageBox.StandardButton.Yes else ""


class _AutoSpin(QSpinBox):
    """A number that may be left empty; the value used then is shown in gray."""

    def __init__(self, low, high):
        super().__init__()
        self.setRange(low - 1, high)  # the lowest value stands for empty
        self.automatic = low

    def number(self):
        return 0 if self.value() == self.minimum() else self.value()

    def set_number(self, number):
        self.setValue(number or self.minimum())

    def set_automatic(self, number):
        self.automatic = number
        self.lineEdit().setPlaceholderText(str(number))

    def textFromValue(self, value):
        return "" if value == self.minimum() else str(value)

    def valueFromText(self, text):
        return int(text) if text.strip() else self.minimum()

    def validate(self, text, position):
        if not text.strip():
            return QValidator.State.Acceptable, text, position
        if not (text.isascii() and text.isdigit()) or int(text) > self.maximum():
            return QValidator.State.Invalid, text, position
        done = int(text) > self.minimum()
        state = QValidator.State.Acceptable if done else QValidator.State.Intermediate
        return state, text, position

    def fixup(self, _text):
        return str(self.minimum() + 1)

    def stepEnabled(self):
        both = QSpinBox.StepEnabledFlag.StepUpEnabled
        both |= QSpinBox.StepEnabledFlag.StepDownEnabled
        return both if not self.number() else super().stepEnabled()

    def stepBy(self, steps):
        start = self.number() or self.automatic
        lowest = self.minimum() + 1
        self.setValue(max(lowest, start + steps * self.singleStep()))


def free_side(positions, k):
    """The direction from atom *k* away from its neighbors, for its label."""
    away = positions[k] - positions
    distance = np.linalg.norm(away, axis=1)
    near = distance > 1e-3
    pull = (away[near] / distance[near, None] ** 5).sum(axis=0)
    size = np.linalg.norm(pull)
    even = size < 0.05 * (distance[near] ** -4.0).sum() or not near.any()
    return np.array([0.8, 0.8]) if even else pull / size


def level_colors(quantity, options):
    """One RGB color for each interval between the levels and for both ends.

    ∇²ρ goes from white near zero over the chosen color to a dark shade of it.
    """
    at, where = np.linspace(0, 1, len(section.levels(quantity)) + 1), [0, 1]
    if quantity == "rho":
        stops = [to_rgb(options["color_map_low"]), to_rgb(options["color_map_high"])]
    else:
        positive = np.array(to_rgb(options["color_map_positive"]))
        negative = np.array(to_rgb(options["color_map_negative"]))
        stops = [0.6 * negative, negative, [0.97] * 3, positive, 0.6 * positive]
        where = [0, 0.18, 0.5, 0.82, 1]
    return np.stack([np.interp(at, where, c) for c in np.transpose(stops)], axis=1)


def surface(done, quantity, options):
    """The map as a mesh in angstrom with the colors of the figure."""
    import pyvista as pv

    mesh = pv.StructuredGrid()
    mesh.points = done.points.reshape(-1, 3) * BOHR_TO_ANGSTROM
    mesh.dimensions = (len(done.a1), len(done.a2), 1)
    index = np.searchsorted(
        section.levels(quantity), done.values(quantity).ravel(), side="right"
    )
    mesh["rgb"] = (255 * level_colors(quantity, options)[index]).astype(np.uint8)
    return mesh


class MapWindow(QDialog):
    """Chooses the plane, has *owner* (the main window) calculate it and shows it."""

    def __init__(self, owner):
        super().__init__(owner)
        self.owner = owner
        self.section = None
        self.title = ""
        self.setWindowTitle("QTAIM 2D Map")
        self.resize(820, 760)
        layout = QVBoxLayout(self)

        self.figure = Figure(layout="compressed")
        self.canvas = FigureCanvasQTAgg(self.figure)
        layout.addWidget(NavigationToolbar2QT(self.canvas, self))
        layout.addWidget(self.canvas, 1)

        box = QGroupBox("Plane")
        layout.addWidget(box)
        rows = QVBoxLayout(box)
        row = self._row(rows)
        row.addWidget(QLabel("Through atoms:"))
        self.atoms = [QComboBox() for _ in range(3)]
        for combo in self.atoms:
            combo.addItems(
                [report.atom_label(owner.wfn, k) for k in range(len(owner.wfn.symbols))]
            )
            combo.setToolTip("Atom labels in the main window names the atoms in 3D")
            row.addWidget(combo)
        self.point_button = QPushButton("From Selected Point")
        self.point_button.setToolTip(
            "Choose the atoms around the critical point selected in the table"
        )
        self.point_button.clicked.connect(self.use_selected_point)
        row.addWidget(self.point_button)
        row.addStretch(1)
        row = self._row(rows)
        self.offset = QDoubleSpinBox()
        self.offset.setRange(-20, 20)
        self.offset.setSingleStep(0.1)
        self.offset.setToolTip("Moves the plane along its normal")
        self._labelled(row, "Offset (Å):", self.offset)
        self.spins = {}
        self._spin(row, "map_margin", "Margin (Å):", 0.5, 1)
        self._spin(row, "map_size", "Grid points:", 10, 0)
        self.spins["map_size"].setToolTip("Along the longer side")
        short = _AutoSpin(*settings.LIMITS["map_size_short"])
        short.setSingleStep(10)
        short.set_number(owner.settings["map_size_short"])
        short.setToolTip(
            "Along the shorter side. Leave it empty for the same distance between the "
            "points as along the longer side; the number is then shown in gray."
        )
        short.valueChanged.connect(
            lambda _: self.change("map_size_short", short.number())
        )
        self.spins["map_size_short"] = short
        self._labelled(row, "×", short)
        row.addStretch(1)
        self.draw_button = QPushButton("Draw Map")
        self.draw_button.clicked.connect(self.calculate)
        self.draw_button.setDefault(True)
        self.point_button.setAutoDefault(False)
        row.addWidget(self.draw_button)

        box = QGroupBox("Display")
        layout.addWidget(box)
        rows = QVBoxLayout(box)
        row = self._row(rows)
        self.quantity = QComboBox()
        for key, text in settings.MAP_QUANTITIES.items():
            self.quantity.addItem(text, key)
        self.quantity.setCurrentIndex(
            self.quantity.findData(owner.settings["map_quantity"])
        )
        self.quantity.currentIndexChanged.connect(
            lambda _: self.change("map_quantity", self.quantity.currentData())
        )
        row.addWidget(self.quantity)
        self.checks = {}
        for key, text in _LAYERS.items():
            check = QCheckBox(text)
            check.setChecked(owner.settings[key])
            check.toggled.connect(lambda on, k=key: self.change(k, on))
            self.checks[key] = check
            row.addWidget(check)
        row.addStretch(1)
        row = self._row(rows)
        self._spin(row, "map_tolerance", "Mark what lies within (Å):", 0.05, 2)
        self.spins["map_tolerance"].setToolTip(
            "Atoms, critical points and bond paths farther from the plane are left out"
        )
        self.in_3d = QCheckBox("Show in 3D view")
        self.in_3d.toggled.connect(lambda _: owner.draw())
        row.addWidget(self.in_3d)
        self._spin(row, "map_opacity", "Opacity:", 0.05, 2)
        row.addStretch(1)

        self.status = QLabel("Choose the plane and press Draw Map.")
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        row = self._row(layout)
        row.addStretch(1)
        self.csv_button = QPushButton("Export CSV...")
        self.csv_button.clicked.connect(self.export_csv)
        self.image_button = QPushButton("Save Image...")
        self.image_button.clicked.connect(self.save_image)
        close_button = QPushButton("Close")
        close_button.clicked.connect(self.close)
        for button in (self.csv_button, self.image_button, close_button):
            button.setAutoDefault(False)
            row.addWidget(button)
        self.csv_button.setEnabled(False)
        self.image_button.setEnabled(False)

        for combo in self.atoms:
            combo.currentIndexChanged.connect(self._show_automatic)
        self.offset.valueChanged.connect(self._show_automatic)
        self.set_atoms(section.default_atoms(owner.wfn.coords, self._charges()))
        self._show_automatic()
        if owner.selected_point() is not None:
            self.use_selected_point()

    # -- building ---------------------------------------------------------

    @staticmethod
    def _row(layout):
        row = QHBoxLayout()
        layout.addLayout(row)
        return row

    @staticmethod
    def _labelled(row, text, widget):
        row.addWidget(QLabel(text))
        row.addWidget(widget)

    def _spin(self, row, key, text, step, decimals):
        spin = QDoubleSpinBox() if decimals else QSpinBox()
        if decimals:
            spin.setDecimals(decimals)
        spin.setRange(*settings.LIMITS[key])
        spin.setSingleStep(step)
        spin.setValue(self.owner.settings[key])
        spin.valueChanged.connect(lambda value: self.change(key, value))
        self.spins[key] = spin
        self._labelled(row, text, spin)

    def _charges(self):
        """Zero for hydrogen, for the choice of the first plane."""
        return [0 if s == "H" else 6 for s in self.owner.wfn.symbols]

    # -- the plane --------------------------------------------------------

    def set_atoms(self, atoms):
        for combo, atom in zip(self.atoms, atoms):
            combo.setCurrentIndex(int(atom))

    def use_selected_point(self):
        point = self.owner.selected_point()
        if point is None:
            self.status.setText("Select a critical point in the table first.")
            return
        self.set_atoms(section.atoms_for_point(self.owner.wfn.coords, point))
        self.offset.setValue(0)

    def _plane(self, coords):
        """The chosen atoms, their plane and the margin in bohr."""
        atoms = [combo.currentIndex() for combo in self.atoms]
        offset = self.offset.value() / BOHR_TO_ANGSTROM
        plane = section.plane_through(*coords[atoms], offset=offset)
        return atoms, plane, self.owner.settings["map_margin"] / BOHR_TO_ANGSTROM

    def _show_automatic(self, *_):
        """Show how many points the shorter side gets if its field is empty."""
        coords = self.owner.wfn.coords
        atoms, plane, margin = self._plane(coords)
        sides = section.axes(
            coords, plane, atoms, margin, self.owner.settings["map_size"]
        )
        self.spins["map_size_short"].set_automatic(min(map(len, sides)))

    def calculate(self):
        wfn = self.owner.wavefunction()
        if wfn is None:
            return
        atoms, plane, margin = self._plane(wfn.coords)
        offset = self.offset.value()
        names = ", ".join(
            dict.fromkeys(report.atom_label(self.owner.wfn, k) for k in atoms)
        )
        title = f"plane through {names}"
        if abs(offset) > 1e-9:
            title += f", moved by {offset:+.2f} Å"
        size = self.owner.settings["map_size"]
        short = self.owner.settings["map_size_short"]

        def work(progress):
            return section.compute(wfn, plane, atoms, margin, size, progress, short)

        self.owner.start(wfn, work, lambda done: self.take(done, title), self)

    def take(self, done, title):
        """Show a finished calculation."""
        self.section, self.title = done, title
        self.csv_button.setEnabled(True)
        self.image_button.setEnabled(True)
        holds = "is parallel to" if "moved by" in title else "holds"
        self.status.setText(
            f"The atoms lie on a line: the map {holds} that line, the direction across "
            "it was chosen freely."
            if done.plane.arbitrary
            else ""
        )
        self.draw()
        if self.in_3d.isChecked():
            self.owner.draw()

    # -- the figure -------------------------------------------------------

    def change(self, key, value):
        """Keep a changed setting; the size of the map waits for the next one."""
        self.owner.store_settings({key: value})
        if key in ("map_margin", "map_size", "map_size_short"):
            self._show_automatic()
            return
        self.draw()
        if self.in_3d.isChecked() and key in ("map_quantity", "map_opacity"):
            self.owner.draw()

    def draw(self):
        if self.section is None:
            return
        done, options = self.section, self.owner.settings
        quantity = options["map_quantity"]
        self.figure.clear()
        ax = self.figure.add_subplot(111)
        ax.set_aspect("equal")
        u, v = done.a1 * BOHR_TO_ANGSTROM, done.a2 * BOHR_TO_ANGSTROM
        values, levels = done.values(quantity), section.levels(quantity)
        text = settings.MAP_QUANTITIES[quantity]
        if options["map_fill"]:
            filled = ax.contourf(
                u, v, values, levels=levels, colors=level_colors(quantity, options), extend="both"
            )  # fmt: skip
            shown = levels[::3] if quantity == "rho" else levels[::5]
            bar = self.figure.colorbar(filled, ax=ax, ticks=shown, shrink=0.8)
            bar.ax.set_yticklabels([f"{x:g}" for x in shown])
            bar.set_label(f"{text} / a.u.")
        if options["map_lines"]:
            inside = levels[(levels > values.min()) & (levels < values.max())]
            if len(inside):
                ax.contour(
                    u, v, values, levels=inside, colors=options["color_map_lines"], linewidths=options["size_map_lines"],
                    linestyles=["dashed" if x < 0 else "solid" for x in inside],
                )  # fmt: skip
        self._mark(ax)
        ax.set_xlim(u[0], u[-1])
        ax.set_ylim(v[0], v[-1])
        ax.set_xlabel("Å")
        ax.set_ylabel("Å")
        ax.set_title(f"{text}, {self.title}", fontsize=10)
        self.canvas.draw_idle()

    def _mark(self, ax):
        """Bond paths, atoms and critical points that lie close to the plane."""
        options, plane = self.owner.settings, self.section.plane
        reach = options["map_tolerance"]
        points = self.owner.topology.points if self.owner.topology else []

        def flat(positions):
            return plane.project(positions) * BOHR_TO_ANGSTROM

        if options["map_paths"]:
            for path in (path for p in points for path in p.paths):
                line = flat(path)
                line[np.abs(line[:, 2]) > reach] = np.nan
                ax.plot(
                    line[:, 0],
                    line[:, 1],
                    color=options["color_paths"],
                    lw=options["size_map_paths"],
                )
        wfn = self.owner.wfn
        atoms = flat(wfn.coords)
        shown = np.flatnonzero(np.abs(atoms[:, 2]) <= reach)
        if options["map_atoms"] and len(shown):
            ax.plot(
                atoms[shown, 0], atoms[shown, 1], "o",
                ms=options["size_map_points"], color="black", gid="atoms",
            )  # fmt: skip
        if options["map_labels"]:
            dot, size = 0.5 * options["size_map_points"], options["size_map_text"]
            for k in shown:
                text = report.atom_label(wfn, k)
                gap = np.array([dot + 0.35 * size * len(text) + 3, dot + 0.8 * size])
                ax.annotate(
                    text, atoms[k, :2],
                    gap * free_side(atoms[:, :2], k), textcoords="offset points",
                    ha="center", va="center", fontsize=options["size_map_text"],
                    bbox={"boxstyle": "round,pad=0.15", "fc": "white", "alpha": 0.8, "lw": 0},
                )  # fmt: skip
        if options["map_cps"]:
            for point in points:
                x, y, height = flat(point.position)[0]
                if abs(height) <= reach:
                    ax.plot(
                        x, y, "o", ms=options["size_map_points"], mec="black", mew=0.6,
                        color=options.get("color_" + point.kind, "#7f7f7f"),
                    )  # fmt: skip

    def mesh(self):
        """What the 3D view is to show, or None."""
        if self.section is None or not self.in_3d.isChecked():
            return None
        options = self.owner.settings
        return surface(self.section, options["map_quantity"], options)

    # -- files ------------------------------------------------------------

    def _save(self, caption, ending, kinds, write):
        base = os.path.splitext(self.owner.path)[0]
        name = "map" if ending == ".csv" else self.owner.settings["map_quantity"]
        start = f"{base}_{name}{ending}"
        path, _ = QFileDialog.getSaveFileName(self, caption, start, kinds)
        if not path:
            return
        path = with_ending(self, path, ending)
        if not path:
            return
        try:
            write(path)
        except (OSError, ValueError) as exc:
            _LOG.warning("QTAIM Analyzer: writing %s failed: %s", path, exc)
            QMessageBox.critical(
                self, "QTAIM Analyzer", f"Could not write the file:\n{exc}"
            )
            return
        self.owner.context.show_status_message(f"Wrote {path}")

    def export_csv(self):
        def write(path):
            with open(path, "w", encoding="utf-8", newline="\n") as handle:
                handle.write(report.csv_header(self.owner.path))
                handle.write(section.to_csv(self.section))

        self._save("Export Map", ".csv", "CSV files (*.csv)", write)

    def save_image(self):
        def write(path):
            key = {".png": "Software", ".svg": "Creator", ".pdf": "Creator"}.get(
                os.path.splitext(path)[1].lower()
            )
            note = {"metadata": {key: report.stamp()}} if key else {}
            self.figure.savefig(path, dpi=300, **note)

        self._save(
            "Save Map Image",
            ".png",
            "PNG (*.png);;SVG (*.svg);;PDF (*.pdf)",
            write,
        )

    def closeEvent(self, event):
        self._leave()
        super().closeEvent(event)

    def reject(self):
        """Esc: hides the dialog, in some versions of Qt without a closeEvent."""
        self._leave()
        super().reject()

    def _leave(self):
        # A queued redraw must not reach the canvas once Qt has deleted it.
        self.canvas._draw_pending = False
        self.in_3d.setChecked(False)
