# AIM Analyzer

A [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor) plugin for the
topology of the electron density (QTAIM, atoms in molecules). It opens a wavefunction file
(`.wfn`), finds the bond, ring and cage critical points, lists their properties and draws
them with the bond paths in the 3D view of the main window.

## Usage

1. Write a `.wfn` file. ORCA: `orca_2aim name` after the calculation. Gaussian:
   `Output=WFN` and the file name at the end of the input.
2. Choose **Extensions ▸ AIM Analyzer...** and open the file with **Open WFN File...**
   It does not become the current file of MoleditPy.
3. Press **Calculate**. Small molecules take less than a second, 60 atoms about 12 s.
   A longer search shows its progress and can be cancelled; what was shown before stays.
4. Select a row of the table to mark that critical point. **Export CSV...** saves the table
   with the positions.

**Change Model** switches the molecule between the AIM model (small atoms, thin sticks),
the normal view, a translucent one and none. **Drawing Settings...** sets colors, sizes,
opacity, dashed paths for weak bonds and labels (name, ρ, ∇²ρ, ellipticity or H). The
settings are kept for later sessions.

A project saved while the window is open keeps the full path of the file and the results.
Opening the project shows them again without calculating and without the file. If there were
no results yet, the file is opened from its path or from the folder of the project.

The line under the table says whether the critical points satisfy the Poincaré–Hopf
relation. If they do not, some are missing.

## Method

[docs/AIM_CALCULATION.md](docs/AIM_CALCULATION.md) describes the calculation, its
verification, its limits and the literature. [tests/README.md](tests/README.md) gives the
origin of the test data.

The wavefunction files used for testing were written by ORCA. The keywords for Gaussian
follow its documentation; a `.wfn` file from Gaussian has not been tested yet.

## License

LGPL-3.0-or-later. See [LICENSE](LICENSE), [COPYING](COPYING) and
[LICENSING.md](LICENSING.md).
