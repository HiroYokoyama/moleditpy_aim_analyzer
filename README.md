# AIM Analyzer

[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![CI](https://github.com/HiroYokoyama/moleditpy_aim_analyzer/actions/workflows/test.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_aim_analyzer/actions/workflows/test.yml)
![License](https://img.shields.io/badge/license-LGPL--3.0--or--later-blue)

A [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor) plugin for the topology
of the electron density (QTAIM, atoms in molecules). It opens a wavefunction file (`.wfn`) of
ORCA or Gaussian, finds the bond, ring and cage critical points, lists their properties and
draws them with the bond paths in the 3D view of the main window.

![MoleditPy with the AIM Analyzer: critical points and bond paths of cubane](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_aim_analyzer/main/img/aim_analyzer.png)

*Cubane: bond (green), ring (red) and cage (blue) critical points with the bond paths.*

## Features

- Bond, ring and cage critical points with a check of the Poincaré–Hopf relation
- Table of ρ, ∇²ρ, ellipticity, G, V, H, \|V\|/G and the bond path length, with CSV export
- Bond paths, dashed where ρ is small, such as hydrogen bonds
- Labels, colors, sizes and opacity set in **Drawing Settings...**
- Results kept in the MoleditPy project file
- No external program needed

![Water dimer with ρ labels and the drawing settings](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_aim_analyzer/main/img/drawing_settings.png)

*Water dimer: the dashed path is the hydrogen bond. The labels show ρ in atomic units.*

## Usage

1. Write a `.wfn` file. ORCA: `orca_2aim name` after the calculation. Gaussian: `Output=WFN` in
   the route and the file name at the end of the input.
2. Choose **Extensions ▸ AIM Analyzer...** and open the file with **Open WFN File...** It does
   not become the current file of MoleditPy.
3. Press **Calculate**. Small molecules take less than a second, 60 atoms about 12 s. A longer
   search shows its progress and can be cancelled; what was shown before stays.
4. Select a row of the table to mark that critical point. **Export CSV...** saves the table with
   the positions.

**Change Model** switches the molecule between the AIM model (small atoms, thin sticks), the
normal view, a translucent one and none. This and the drawing settings are kept for later
sessions.

| Column | Meaning (atomic units, path length in Å) |
| :--- | :--- |
| CP, Atoms | Name of the critical point; the atoms that its bond path joins |
| rho, Laplacian | Electron density ρ and its Laplacian ∇²ρ |
| Ellipticity | λ₁/λ₂ − 1, for bond critical points |
| G, V, H | Kinetic, potential and total energy density |
| \|V\|/G | Ratio of potential and kinetic energy density |
| Path / A | Length of the bond path |

The line under the table says whether the numbers of critical points satisfy the Poincaré–Hopf
relation. If they do not, some are missing.

### Projects

A project saved while the window is open keeps the results and the full path of the `.wfn` file.
Opening the project shows the results again without calculating and without the file. If there
were no results yet, the file is opened from its path or from the folder of the project.

## Limits

- `.wfn` files with functions up to g; no `.wfx` files
- No atomic basins, so no AIM charges or delocalization indices
- With an effective core potential, values near that atom are unreliable; the window says so

## Installation

Install it through the MoleditPy Plugin Installer, or download it from the
[MoleditPy Plugin Explorer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=AIM+Analyzer)
and unpack the zip into your plugins folder.

## Requirements

- MoleditPy 5.0 or later
- numpy, pyvista, PySide6, rdkit (all provided by MoleditPy)

## Development

Run the tests with `python run_tests.py`. [docs/AIM_CALCULATION.md](docs/AIM_CALCULATION.md)
describes the calculation, its verification and the literature;
[tests/README.md](tests/README.md) gives the origin of the test data, which come from ORCA 6.1.1
and Gaussian 16.

## License

LGPL-3.0-or-later. See [LICENSE](LICENSE), [COPYING](COPYING) and
[LICENSING.md](LICENSING.md).
