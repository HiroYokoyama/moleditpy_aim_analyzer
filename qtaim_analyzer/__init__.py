"""Plugin entry points and metadata for the QTAIM Analyzer plugin."""

import logging
import ntpath
import os

PLUGIN_NAME = "QTAIM Analyzer"
PLUGIN_VERSION = "0.8.12"
PLUGIN_AUTHOR = "HiroYokoyama"
PLUGIN_DESCRIPTION = (
    "Atoms-in-molecules (QTAIM) analysis of wavefunction files (.wfn, .wfx): finds the bond, "
    "ring and cage critical points of the electron density, lists their properties and "
    "draws them with the bond paths in the 3D view. 2D maps of the density and its "
    "Laplacian. Atomic charges and shared electrons from the atomic basins."
)
PLUGIN_CATEGORY = "Analysis"
PLUGIN_TAGS = ["Analysis", "DFT", "Wavefunction"]
PLUGIN_DEPENDENCIES = ["matplotlib>=3.6.2"]  # older ones fail with PySide6
PLUGIN_OPTIONAL_DEPENDENCIES = []
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_SUPPORTED_PYTHON_VERSION = ">=3.9"
PLUGIN_LICENSE = "LGPL-3.0-or-later"

WINDOW_ID = "qtaim_analyzer"
_LOG = logging.getLogger(__name__)


def _current_wfn_file(context):
    """Return the host's current file path if it is an existing .wfn/.wfx file."""
    get_file = getattr(context, "get_current_file", None)
    path = get_file() if callable(get_file) else None
    if (
        isinstance(path, str)
        and os.path.splitext(path)[1].lower() in (".wfn", ".wfx")
        and os.path.isfile(path)
    ):
        return path
    return None


def _open_window(context, auto_load=False):
    """Show the window, reusing an open one."""
    from .gui import AimDialog, discard, same_path

    window = context.get_window(WINDOW_ID)
    try:
        visible = window is not None and window.isVisible()
    except RuntimeError:
        window, visible = None, False
    if not visible:
        old, window = window, AimDialog(context, context.get_main_window())
        context.register_window(WINDOW_ID, window)
        if old is not None:
            try:
                discard(old)  # it would keep its results
            except RuntimeError:
                pass
    window.show()
    window.raise_()
    window.activateWindow()
    current = _current_wfn_file(context) if auto_load else None
    if current and (
        window.wfn is None
        or not any(
            p and same_path(current, p) for p in (window.path, window.results_for)
        )
    ):
        window.load_current(current)
    return window


def _find_file(path, project):
    """The file of that name beside *project*, or *path*, or None.

    A copied project must not read the file of the folder it was copied from.
    """
    # ntpath knows the separators of all systems; the project may come from another one.
    beside = os.path.join(os.path.dirname(project or ""), ntpath.basename(path))
    for candidate in (beside if project else "", path):
        if candidate and os.path.isfile(candidate):
            return candidate
    return None


def initialize(context):
    """Register the menu entry, the project handlers and the reset handler.

    There is deliberately no file opener or drop handler for .wfn: the host would make
    the file its current file. Wavefunction files are opened from the window only.
    """

    unread = {}  # what a project holds while its wavefunction file cannot be used

    def handle_reset():
        window = context.get_window(WINDOW_ID)
        unread.clear()
        try:
            if window is not None and not window.opening:
                window.close()
        except RuntimeError as exc:  # the Qt object is already gone
            _LOG.warning("QTAIM Analyzer: closing the window on reset failed: %s", exc)

    def save_state():
        window = context.get_window(WINDOW_ID)
        try:
            state = window.state_for_project() if window is not None else {}
        except RuntimeError:  # the Qt object is already gone
            state = {}
        if not state and unread:
            from .gui import same_geometry

            current = context.current_molecule
            if current is not None and same_geometry(unread["molecule"], current):
                return unread["state"]
        return state

    def load_state(state):
        unread.clear()
        path = state.get("wfn") if isinstance(state, dict) else None
        if not isinstance(path, str) or not path:
            return
        from PySide6.QtCore import QTimer

        # The host calls this before it has restored the molecule of the project.
        QTimer.singleShot(0, lambda: reopen(path, state))

    def reopen(path, state):
        molecule, results = context.current_molecule, state.get("results")
        if molecule is not None and molecule.GetNumConformers():
            # Saving the project again must not lose the entry if it cannot be used.
            unread.update(state=state, molecule=type(molecule)(molecule))
        found = _find_file(path, context.get_current_file())
        if results is None and found is None:
            context.show_status_message(
                f"QTAIM Analyzer: {ntpath.basename(path)} was not found."
            )
            return
        if _open_window(context).restore(found or path, results):
            unread.clear()

    context.register_save_handler(save_state)
    context.register_load_handler(load_state)
    context.register_document_reset_handler(handle_reset)
    context.add_menu_action(
        "Analysis/Wavefunction/QTAIM Analyzer...",
        lambda: _open_window(context, auto_load=True),
    )
