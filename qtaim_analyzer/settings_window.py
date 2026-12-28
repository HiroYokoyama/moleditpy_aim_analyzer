"""The windows Drawing Settings and Map Settings, both with presets."""

from __future__ import annotations

import numpy as np
from matplotlib import colormaps
from PySide6.QtCore import QSize, Signal
from PySide6.QtGui import QColor, QIcon, QImage, QPixmap, qGray
from PySide6.QtWidgets import (
    QCheckBox,
    QColorDialog,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
)

from . import settings

_POINTS = {
    "BCP": "Bond",
    "RCP": "Ring",
    "CCP": "Cage",
    "NCP": "Non-nuclear",
    "paths": "Bond paths",
}


def no_default_button(window):
    """Enter in a field must not press the first button of the window."""
    for button in window.findChildren(QPushButton):
        button.setAutoDefault(False)
        button.setDefault(False)


class _SettingsDialog(QDialog):
    """Values with presets; every change is reported at once."""

    changed = Signal(dict)
    title = ""
    keys = ()  # what a preset holds

    def __init__(self, values, presets, parent=None):
        super().__init__(parent)
        self.setWindowTitle(self.title)
        self.values = dict(values)
        self.presets = presets  # {name: values}, changed in place
        self._preset = ""  # the last one chosen or saved
        self.colors, self.spins, self.checks, self.choices = {}, {}, {}, {}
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

        self.build(left, right)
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

    def build(self, left, right):
        """Fill the two columns."""
        raise NotImplementedError

    def _choice(self, form, key, text, items):
        combo = QComboBox()
        for name, shown in items.items():
            combo.addItem(shown, name)
        combo.currentIndexChanged.connect(
            lambda _: self.set_value(key, combo.currentData())
        )
        self.choices[key] = combo
        form.addRow(text, combo)
        return combo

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
            button.setStyleSheet(
                f"QPushButton {{ background-color: {color}; color: {text} }}"
                "QPushButton:disabled { background-color: #d8d8d8; color: #a0a0a0 }"
            )
        widgets = [*self.spins.values(), *self.checks.values(), *self.choices.values()]
        for widget in widgets:
            widget.blockSignals(True)
        for key, spin in self.spins.items():
            spin.setValue(self.values[key])
        for key, check in self.checks.items():
            check.setChecked(self.values[key])
        for key, combo in self.choices.items():
            combo.setCurrentIndex(combo.findData(self.values[key]))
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
        """Back to the defaults, except for what the other windows choose."""
        self.apply_preset(settings.DEFAULT_PRESET)

    # -- presets ----------------------------------------------------------

    def _all_presets(self):
        names = sorted(self.presets, key=str.lower)
        return {
            settings.DEFAULT_PRESET: settings.preset_values({}, self.keys),
            **{name: self.presets[name] for name in names},
        }

    def show_preset(self):
        """List the presets and select the one with the current values, if any."""
        presets, now = (
            self._all_presets(),
            settings.preset_values(self.values, self.keys),
        )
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
        self.presets[name] = settings.preset_values(self.values, self.keys)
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


class DrawingSettingsDialog(_SettingsDialog):
    """Appearance of the overlay in the 3D view."""

    title = "QTAIM Drawing Settings"
    keys = settings.PRESET_KEYS

    def build(self, left, right):
        form = self._group(left, "Points and paths")
        for key, text in _POINTS.items():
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
        self._check(form, "label_NCP", "Non-nuclear attractors")
        self.content = self._choice(
            form, "label_content", "Text:", settings.LABEL_CONTENTS
        )
        self._spin(form, "label_decimals", "Decimals:", 1, 0)
        self._spin(form, "label_size", "Font size:", 1, 0)
        self._check(form, "label_bold", "Bold")
        self._color(form, "color_label", "Text color:")


def color_strip(name, width=64, height=12):
    """A picture of the color map *name* for the list."""
    line = (255 * colormaps[name](np.linspace(0, 1, width))[:, :3]).astype(np.uint8)
    data = np.repeat(line[None], height, axis=0).tobytes()
    image = QImage(data, width, height, 3 * width, QImage.Format.Format_RGB888)
    return QIcon(QPixmap.fromImage(image.copy()))  # the copy owns its data


_TWO_COLORS = {
    "laplacian": ("color_map_positive", "color_map_zero", "color_map_negative"),
    "rho": ("color_map_low", "color_map_high"),
}


class MapSettingsDialog(_SettingsDialog):
    """Appearance of the 2D maps."""

    title = "QTAIM Map Settings"
    keys = settings.MAP_PRESET_KEYS

    def build(self, left, right):
        form = self._colors(left, "laplacian")
        self._color(form, "color_map_positive", "Positive:")
        self._color(form, "color_map_zero", "Zero:")
        self._color(form, "color_map_negative", "Negative:")
        form = self._colors(left, "rho")
        self._color(form, "color_map_low", "Low:")
        self._color(form, "color_map_high", "High:")

        form = self._group(right, "Lines and marks")
        self._color(form, "color_map_lines", "Contour lines:")
        self._spin(form, "size_map_lines", "Contour line width (pt):", 0.1, 1)
        self._check(form, "map_values", "Values on contour lines")
        self._spin(form, "size_map_paths", "Bond path width (pt):", 0.5, 1)
        self._spin(form, "size_map_points", "Point size (pt):", 1, 1)
        self._spin(form, "size_map_text", "Atom name size (pt):", 1, 0)
        form = self._group(right, "Figure")
        self._check(form, "map_colorbar", "Color bar")
        self._check(form, "map_title", "Title")
        self._check(form, "map_axes", "Axes")
        self._spin(form, "map_dpi", "Resolution of saved images (dpi):", 50, 0)
        self._check(form, "map_transparent", "Transparent background when saved")

    def _colors(self, layout, quantity):
        form = self._group(layout, f"Colors of {settings.MAP_QUANTITIES[quantity]}")
        key = "map_colors_" + quantity
        combo = self._choice(form, key, "Scheme:", settings.MAP_COLORS)
        combo.setIconSize(QSize(64, 12))
        for k in range(combo.count()):
            if combo.itemData(k) != "two":
                combo.setItemIcon(k, color_strip(combo.itemData(k)))
        self._check(form, "map_reverse_" + quantity, "Reversed")
        return form

    def show_preset(self):
        """Called after every change: the single colors belong to one scheme only."""
        super().show_preset()
        for quantity, keys in _TWO_COLORS.items():
            for key in keys:
                two = self.values["map_colors_" + quantity] == "two"
                self.colors[key].setEnabled(two)
