"""The 2D map window: the density or its Laplacian on a plane through three atoms."""

from __future__ import annotations

import logging
import ntpath
import os
import re

import numpy as np
from PySide6.QtCore import Qt, Signal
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
    QLineEdit,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
)

# PySide6 must be imported before Matplotlib's Qt backend so Matplotlib binds PySide6
# even when PyQt6 is also installed in the environment.
from matplotlib import colormaps  # isort: skip
from matplotlib.backends.backend_agg import FigureCanvasAgg  # isort: skip
from matplotlib.backends.backend_qtagg import (  # isort: skip
    FigureCanvasQTAgg,
    NavigationToolbar2QT,
)
from matplotlib.colors import to_rgb  # isort: skip
from matplotlib.figure import Figure  # isort: skip

from . import report, section, settings
from .settings_window import MapSettingsDialog
from .wavefunction import BOHR_TO_ANGSTROM

_LOG = logging.getLogger(__name__)
#: The longer side of the picture for the 3D view; lines are as wide as in the figure.
_PICTURE_INCHES = 5.0
_PICTURE_DPI = 400
_LAYERS = {
    "map_fill": "Filled",
    "map_lines": "Contour lines",
    "map_atoms": "Atoms",
    "map_labels": "Atom labels",
    "map_cps": "Critical points",
    "map_paths": "Bond paths",
}
_SIDES = ("x_low", "x_high", "y_low", "y_high")


CSV_ENDINGS = (".csv", ".txt", ".tsv", ".dat")


def with_ending(window, path, ending, known):
    """*path* with *ending* if it has none of the *known* ones.

    Not every file dialog adds it, and the 1.5 of "water_1.5" is none.

    Empty if that file exists and the user keeps it.
    """
    if os.path.splitext(path)[1].lower() in known:
        return path
    path += ending
    if not os.path.exists(path):
        return path
    answer = QMessageBox.question(
        window,
        "QTAIM Analyzer",
        f"{ntpath.basename(path)} exists already. Replace it?",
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


class _AutoNumber(QLineEdit):
    """A number that may be left empty; the value used then is shown in gray."""

    changed = Signal()

    def __init__(self, tip):
        super().__init__()
        self.number = None
        self.setToolTip(tip)
        self.setFixedWidth(72)
        self.editingFinished.connect(self._take)

    def set_number(self, number):
        """Show *number*, None for empty, without reporting a change."""
        self.number = number
        self.setText("" if number is None else f"{number:g}")

    def _take(self):
        text = self.text().strip().replace(",", ".").replace("−", "-")
        number = None
        if text:
            try:
                number = float(text)
            except ValueError:
                number = float("nan")
            if not abs(number) <= 1e6:  # no number, or an endless one
                self.set_number(self.number)
                return
        if number != self.number:
            self.set_number(number)
            self.changed.emit()

    def keyPressEvent(self, event):
        """Enter takes the number over and does not press Draw Map."""
        if event.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
            self._take()
            event.accept()
        else:
            super().keyPressEvent(event)


def free_side(positions, k):
    """The direction from atom *k* away from its neighbors, for its label."""
    away = positions[k] - positions
    distance = np.linalg.norm(away, axis=1)
    near = distance > 1e-3
    pull = (away[near] / distance[near, None] ** 5).sum(axis=0)
    size = np.linalg.norm(pull)
    even = size < 0.05 * (distance[near] ** -4.0).sum() or not near.any()
    return np.array([0.8, 0.8]) if even else pull / size


def map_levels(quantity, options):
    """The levels for the settings *options*; the automatic range if theirs is empty."""
    scale, steps = options["map_scale"], options["map_steps"]
    low, high = options["map_low_" + quantity], options["map_high_" + quantity]
    try:
        return section.levels(quantity, scale, low, high, steps)
    except ValueError:
        return section.levels(quantity, scale, steps=steps)


def level_colors(quantity, options):
    """One RGB color for each interval between the levels and for both ends.

    The middle of the colors is always at ∇²ρ = 0. With two colors, ∇²ρ goes from the
    color for zero over the chosen one to a dark shade of it.
    """
    levels = map_levels(quantity, options)
    at, where = np.linspace(0, 1, len(levels) + 1), [0, 1]
    if quantity == "laplacian":
        at = 0.5 + 0.5 * _distance_from_zero(levels, options["map_scale"])
    if options["map_reverse_" + quantity]:
        at = 1 - at
    name = options["map_colors_" + quantity]
    if name != "two":
        return colormaps[name](at)[:, :3]
    if quantity == "rho":
        stops = [to_rgb(options["color_map_low"]), to_rgb(options["color_map_high"])]
    else:
        positive = np.array(to_rgb(options["color_map_positive"]))
        negative = np.array(to_rgb(options["color_map_negative"]))
        zero = to_rgb(options["color_map_zero"])
        stops = [0.6 * negative, negative, zero, positive, 0.6 * positive]
        where = [0, 0.18, 0.5, 0.82, 1]
    return np.stack([np.interp(at, where, c) for c in np.transpose(stops)], axis=1)


def _distance_from_zero(levels, scale):
    """For each interval and both ends -1 to 1, so that white stays at zero.

    Equal steps go by their value, powers of ten by their number from zero.
    """
    if scale == "equal":
        step = levels[1] - levels[0]
        middle = np.append(levels - step / 2, levels[-1] + step / 2)
        if levels[0] > 0:
            middle[0] = 0.0
        if levels[-1] < 0:
            middle[-1] = 0.0
        return middle / np.abs(middle).max()
    number = np.zeros(len(levels) + 1)  # zero for an end that holds both signs
    for i in range(len(number)):
        if i > 0 and levels[i - 1] >= 0:
            number[i] = 2 * (levels[: i - 1] >= 0).sum() + 1
        elif i < len(levels) and levels[i] <= 0:
            number[i] = -2 * (levels[i + 1 :] <= 0).sum() - 1
    return number / np.abs(number).max()


def paint(ax, done, options, fill=True):
    """Draw the colors and contour lines of the map; returns both, None if left out."""
    quantity = options["map_quantity"]
    u, v = done.a1 * BOHR_TO_ANGSTROM, done.a2 * BOHR_TO_ANGSTROM
    values, levels = done.values(quantity), map_levels(quantity, options)
    filled = lines = None
    if fill:
        filled = ax.contourf(
            u, v, values, levels=levels, colors=level_colors(quantity, options), extend="both"
        )  # fmt: skip
    if options["map_lines"]:
        inside = levels[(levels > values.min()) & (levels < values.max())]
        if len(inside):
            lines = ax.contour(
                u, v, values, levels=inside, colors=options["color_map_lines"],
                linewidths=options["size_map_lines"],
                linestyles=["dashed" if x < 0 else "solid" for x in inside],
            )  # fmt: skip
    return filled, lines


def picture(done, options):
    """The map without anything around it, as an array of pixels for the 3D view.

    Colors given to the grid points alone would leave jagged borders between them.
    """
    sides = np.array([np.ptp(done.a1), np.ptp(done.a2)])
    size = np.maximum(_PICTURE_INCHES * sides / sides.max(), 2 / _PICTURE_DPI)
    figure = Figure(figsize=size, dpi=_PICTURE_DPI)
    canvas = FigureCanvasAgg(figure)
    ax = figure.add_axes((0, 0, 1, 1))
    ax.set_axis_off()
    fill = options["map_fill"]
    if not fill:
        figure.patch.set_alpha(0.0)
        ax.patch.set_alpha(0.0)
    paint(ax, done, options, fill)
    ax.set_xlim(done.a1[[0, -1]] * BOHR_TO_ANGSTROM)
    ax.set_ylim(done.a2[[0, -1]] * BOHR_TO_ANGSTROM)
    canvas.draw()
    rgba = np.array(canvas.buffer_rgba())
    return rgba[:, :, :3] if fill else rgba


def surface(done):
    """The rectangle of the map in angstrom, with coordinates for its picture."""
    import pyvista as pv

    corners = done.points[[0, 0, -1, -1], [0, -1, -1, 0]] * BOHR_TO_ANGSTROM
    mesh = pv.PolyData(corners, faces=[4, 0, 1, 2, 3])
    return mesh.texture_map_to_plane(
        origin=corners[0], point_u=corners[1], point_v=corners[3]
    )


class MapWindow(QDialog):
    """Chooses the plane, has *owner* (the main window) calculate it and shows it."""

    def __init__(self, owner):
        super().__init__(owner)
        self.owner = owner
        self.section = None
        self._picture = None  # section and settings of the last one, and its pixels
        self._automatic = [0.0, 0.0, 0.0, 0.0]
        self._drawn_window = None
        self.title = ""
        self._drawn_plane = None  # atoms and offset of the map that is shown
        self.setWindowTitle("QTAIM 2D Map")
        self.resize(860, 860)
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

        layout.addWidget(self._range_box())

        self.status = QLabel("Choose the plane and press Draw Map.")
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        row = self._row(layout)
        self.settings_button = QPushButton("Map Settings...")
        self.settings_button.setToolTip("Colors, lines, sizes and saved images")
        self.settings_button.clicked.connect(self.open_settings)
        self.settings_dialog = None
        row.addWidget(self.settings_button)
        row.addStretch(1)
        self.csv_button = QPushButton("Export CSV...")
        self.csv_button.clicked.connect(self.export_csv)
        self.image_button = QPushButton("Save Image...")
        self.image_button.clicked.connect(self.save_image)
        close_button = QPushButton("Close")
        close_button.clicked.connect(self.close)
        for button in (
            self.settings_button,
            self.csv_button,
            self.image_button,
            close_button,
        ):
            button.setAutoDefault(False)
            row.addWidget(button)
        self.csv_button.setEnabled(False)
        self.image_button.setEnabled(False)

        for combo in self.atoms:
            combo.currentIndexChanged.connect(self._new_plane)
        self.offset.valueChanged.connect(self._show_automatic)
        self.offset.valueChanged.connect(lambda _: self._tell_about_ranges())
        self.set_atoms(section.default_atoms(owner.wfn.coords, self._charges()))
        self._show_automatic()
        if owner.selected_point() is not None:
            self.use_selected_point()

    # -- building ---------------------------------------------------------

    def _range_box(self):
        """Which values the colors cover, and which part of the plane is shown."""
        box = QGroupBox("Range")
        rows = QVBoxLayout(box)
        empty = " Leave it empty for the automatic value, which is shown in gray."
        self.fields = {}

        def pair(row, text, low, high, tip, changed):
            for key, label in ((low, text), (high, "to")):
                field = _AutoNumber(tip + empty)
                field.changed.connect(changed)
                self.fields[key] = field
                self._labelled(row, label, field)

        row = self._row(rows)
        tip = "Lowest and highest value with a color or line of its own."
        pair(row, "Values (a.u.):", "low", "high", tip, self._change_values)
        self.scale = QComboBox()
        for key, text in settings.MAP_SCALES.items():
            self.scale.addItem(text, key)
        self.scale.setCurrentIndex(
            self.scale.findData(self.owner.settings["map_scale"])
        )
        self.scale.currentIndexChanged.connect(
            lambda _: self.change("map_scale", self.scale.currentData())
        )
        self._labelled(row, "Levels:", self.scale)
        self._spin(row, "map_steps", "Steps:", 1, 0)
        row.addStretch(1)
        row = self._row(rows)
        tip = "Part of the plane that is shown. Draw Map calculates just this part."
        pair(row, "Horizontal (Å):", *_SIDES[:2], tip, self._change_window)
        pair(row, "Vertical (Å):", *_SIDES[2:], tip, self._change_window)
        row.addStretch(1)
        self.reset_button = QPushButton("Automatic")
        self.reset_button.setToolTip("Empty all fields of this group")
        self.reset_button.setAutoDefault(False)
        self.reset_button.clicked.connect(self.reset_ranges)
        row.addWidget(self.reset_button)
        self._show_values()
        return box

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
        return [0 if s in ("H", "D", "T") else 6 for s in self.owner.wfn.symbols]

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

    def _chosen_plane(self):
        return [combo.currentIndex() for combo in self.atoms], self.offset.value()

    def _show_automatic(self, *_):
        """Show what is used for the fields that are empty."""
        coords = self.owner.wfn.coords
        atoms, plane, margin = self._plane(coords)
        size = self.owner.settings["map_size"]
        low, high = section.automatic_limits(coords, plane, atoms, margin)
        self._automatic = [
            float(x * BOHR_TO_ANGSTROM) for pair in zip(low, high) for x in pair
        ]
        for key, x in zip(_SIDES, self._automatic):
            self.fields[key].setPlaceholderText(f"{x:.2f}")
        if self._window_is_valid():
            window = self._window()
            sides = section.axes(coords, plane, atoms, margin, size, window=window)
            self.spins["map_size_short"].set_automatic(min(map(len, sides)))

    # -- ranges -----------------------------------------------------------

    def _window(self):
        """The chosen limits of the map in bohr, None where they are automatic."""
        numbers = [self.fields[key].number for key in _SIDES]
        return tuple(None if x is None else x / BOHR_TO_ANGSTROM for x in numbers)

    def _window_is_valid(self):
        ends = [
            auto if field.number is None else field.number
            for auto, field in zip(
                self._automatic, (self.fields[key] for key in _SIDES)
            )
        ]
        return ends[1] - ends[0] >= 0.1 and ends[3] - ends[2] >= 0.1

    def _new_plane(self, *_):
        """Limits of another plane mean nothing here."""
        for key in _SIDES:
            self.fields[key].set_number(None)
        self._show_automatic()
        self._tell_about_ranges()

    def _change_window(self):
        self._show_automatic()
        self._tell_about_ranges()
        self.draw()

    def _show_values(self):
        """Show the range of the values for the chosen quantity."""
        options, quantity = self.owner.settings, self.owner.settings["map_quantity"]
        automatic = section.value_range(quantity, options["map_scale"])
        for key, number in zip(("low", "high"), automatic):
            self.fields[key].setPlaceholderText(f"{number:g}")
            self.fields[key].set_number(options[f"map_{key}_{quantity}"])
        self.spins["map_steps"].setEnabled(options["map_scale"] == "equal")

    def _change_values(self):
        quantity = self.owner.settings["map_quantity"]
        self.owner.store_settings(
            {
                f"map_{key}_{quantity}": self.fields[key].number
                for key in ("low", "high")
            }
        )
        self._tell_about_ranges()
        self._redraw()

    def _values_are_valid(self):
        options, quantity = self.owner.settings, self.owner.settings["map_quantity"]
        low, high = (options[f"map_{key}_{quantity}"] for key in ("low", "high"))
        low, high = section.value_range(quantity, options["map_scale"], low, high)
        return low < high and (quantity != "rho" or high > 0)

    def _tell_about_ranges(self):
        text = ""
        if not self._window_is_valid():
            text = "The horizontal or vertical range is empty and is not used."
        elif not self._values_are_valid():
            text = "The range of the values is empty; the automatic one is used."
        elif self.section is not None and self._chosen_plane() != self._drawn_plane:
            text = (
                f"The map still shows the {self.title}. Press Draw Map to calculate the "
                "chosen plane."
            )
        elif self.section is not None and self._window() != self._drawn_window:
            text = "Press Draw Map to calculate the chosen part with all grid points."
        elif self.section is not None and self.section.plane.arbitrary:
            holds = "is parallel to" if "moved by" in self.title else "holds"
            text = (
                f"The atoms lie on a line: the map {holds} that line, the direction "
                "across it was chosen freely."
            )
        elif self.section is None:
            text = "Choose the plane and press Draw Map."
        self.status.setText(text)

    def reset_ranges(self):
        for key in _SIDES:
            self.fields[key].set_number(None)
        for key in ("low", "high"):
            self.fields[key].set_number(None)
        self._show_automatic()
        self._change_values()

    def calculate(self):
        if not self._window_is_valid():
            self._tell_about_ranges()
            return
        wfn = self.owner.wavefunction()
        if wfn is None:
            return
        window = self._window()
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
            return section.compute(
                wfn, plane, atoms, margin, size, progress, short, window
            )

        chosen = self._chosen_plane()

        def deliver(done):
            self.take(done, title, window, chosen)

        self.owner.start(wfn, work, deliver, self)

    def forget(self):
        """Drop the map, whose wavefunction file has changed."""
        self.section = self._picture = self._drawn_plane = None
        self.csv_button.setEnabled(False)
        self.image_button.setEnabled(False)
        self.figure.clear()
        self.canvas.draw_idle()
        self._tell_about_ranges()

    def take(self, done, title, window=None, plane=None):
        """Show a finished calculation."""
        self.section, self.title, self._picture = done, title, None
        self._drawn_plane = self._chosen_plane() if plane is None else plane
        self._drawn_window = (None,) * 4 if window is None else window
        self.csv_button.setEnabled(True)
        self.image_button.setEnabled(True)
        self._tell_about_ranges()
        self.draw()
        if self.in_3d.isChecked():
            self.owner.draw()

    # -- the figure -------------------------------------------------------

    def change(self, key, value):
        """Keep a changed setting; the size of the map waits for the next one."""
        self.owner.store_settings({key: value})
        if key in ("map_margin", "map_size", "map_size_short"):
            self._show_automatic()
            if key == "map_margin":
                self._tell_about_ranges()
            return
        if key in ("map_quantity", "map_scale"):
            self._show_values()
            self._tell_about_ranges()
        if key in (
            "map_quantity",
            "map_scale",
            "map_steps",
            "map_opacity",
            "map_lines",
            "map_fill",
        ):
            self._redraw()
        else:
            self.draw()

    def open_settings(self):
        """How the maps look, apart from the drawing in the 3D view."""
        if self.settings_dialog is None:
            self.settings_dialog = MapSettingsDialog(
                self.owner.settings, self.owner.map_presets, self
            )
            self.settings_dialog.changed.connect(self._change_look)
            self.settings_dialog.finished.connect(self.owner.save_settings)
        self.settings_dialog.show()
        self.settings_dialog.raise_()

    def _change_look(self, new):
        self.owner.store_settings(new)
        self._redraw()

    def _redraw(self):
        """Draw what the 3D view may show as well."""
        self.draw()
        if self.in_3d.isChecked():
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
        levels = map_levels(quantity, options)
        text = settings.MAP_QUANTITIES[quantity]
        filled, lines = paint(ax, done, options, options["map_fill"])
        if filled is not None and options["map_colorbar"]:
            step = max(1, round(len(levels) / 6))
            zero = np.flatnonzero(levels == 0)  # always gets a number
            shown = levels[zero[0] % step if len(zero) else 0 :: step]
            bar = self.figure.colorbar(filled, ax=ax, ticks=shown, shrink=0.8)
            bar.ax.set_yticklabels([f"{x:g}" for x in shown])
            bar.set_label(f"{text} / a.u.")
        if lines is not None and options["map_values"]:
            ax.clabel(lines, fmt="%g", fontsize=0.8 * options["size_map_text"])
        self._mark(ax)
        ends = [u[0], u[-1], v[0], v[-1]]
        if self._window_is_valid():
            chosen = [self.fields[key].number for key in _SIDES]
            ends = [a if x is None else x for a, x in zip(ends, chosen)]
        if ends[0] < ends[1] and ends[2] < ends[3]:
            ax.set_xlim(*ends[:2])
            ax.set_ylim(*ends[2:])
        ax.set_xlabel("Å")
        ax.set_ylabel("Å")
        if options["map_title"]:
            ax.set_title(f"{text}, {self.title}", fontsize=10)
        if not options["map_axes"]:
            ax.set_axis_off()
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
            shown_xy = atoms[shown, :2]
            for i, k in enumerate(shown):
                text = report.atom_label(wfn, k)
                gap = np.array([dot + 0.35 * size * len(text) + 3, dot + 0.8 * size])
                ax.annotate(
                    text, atoms[k, :2],
                    gap * free_side(shown_xy, i), textcoords="offset points",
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
        """The rectangle and picture the 3D view is to show, or None."""
        if self.section is None or not self.in_3d.isChecked():
            return None
        # The host draws often, and the picture takes longer than all the rest.
        options = self.owner.settings
        now = {k: x for k, x in options.items() if "map_" in k and k != "map_opacity"}
        if self._picture is None or self._picture[:2] != (id(self.section), now):
            self._picture = id(self.section), now, picture(self.section, options)
        return surface(self.section), self._picture[2]

    # -- files ------------------------------------------------------------

    def _save(self, caption, ending, kinds, write):
        base = os.path.splitext(self.owner.path)[0]
        name = "map" if ending == ".csv" else self.owner.settings["map_quantity"]
        start = f"{base}_{name}{ending}"
        path, kind = QFileDialog.getSaveFileName(self, caption, start, kinds)
        if not path:
            return
        known = CSV_ENDINGS
        if ending != ".csv":  # the chosen kind, and whatever Matplotlib can write
            chosen = re.search(r"\*(\.\w+)", kind or "")
            ending = chosen.group(1) if chosen else ending
            known = ["." + k for k in self.canvas.get_supported_filetypes()]
        path = with_ending(self, path, ending, known)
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
        if self.section is None:
            return
        header = report.csv_header(
            self.owner.path,
            report.PLUGIN_VERSION,
            f"Map: {self.title}",
            *report.file_notes(self.owner.wfn),
        )
        content = header + section.to_csv(self.section)

        def write(path):
            with open(path, "w", encoding="utf-8", newline="\n") as handle:
                handle.write(content)

        self._save("Export Map", ".csv", "CSV files (*.csv)", write)

    def save_image(self):
        if self.section is None:
            return

        def write(path):
            key = {".png": "Software", ".svg": "Creator", ".pdf": "Creator"}.get(
                os.path.splitext(path)[1].lower()
            )
            note = {"metadata": {key: report.stamp()}} if key else {}
            options = self.owner.settings
            self.figure.savefig(
                path,
                dpi=options["map_dpi"],
                transparent=options["map_transparent"],
                **note,
            )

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
        if self.settings_dialog is not None:  # a change there would draw again
            self.settings_dialog.close()
        if self.owner._progress is not None and self.owner._progress.parent() is self:
            self.owner.cancel()
            self.owner._close_progress()
        # A queued redraw must not reach the canvas once Qt has deleted it.
        self.canvas._draw_pending = False
        self.in_3d.setChecked(False)
