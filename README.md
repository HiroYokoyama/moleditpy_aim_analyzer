# QTAIM Analyzer

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25655505.svg)](https://doi.org/10.5281/zenodo.25655505)
[![MoleditPy](https://img.shields.io/badge/MoleditPy->=5.0.0-3577F7)](https://github.com/HiroYokoyama/python_molecular_editor)
[![CI](https://github.com/HiroYokoyama/moleditpy_qtaim_analyzer/actions/workflows/test.yml/badge.svg)](https://github.com/HiroYokoyama/moleditpy_qtaim_analyzer/actions/workflows/test.yml)
[![GitHub Downloads](https://img.shields.io/github/downloads/HiroYokoyama/moleditpy_qtaim_analyzer/total)](https://github.com/HiroYokoyama/moleditpy_qtaim_analyzer/releases)
![License](https://img.shields.io/badge/license-LGPL--3.0--or--later-blue)

A [MoleditPy](https://github.com/HiroYokoyama/python_molecular_editor) plugin for the topology
of the electron density (QTAIM, atoms in molecules). It opens a wavefunction file (`.wfn` or `.wfx`)
of ORCA or Gaussian, finds the bond, ring and cage critical points, lists their properties and
draws them with the bond paths in the 3D view of the main window.

![MoleditPy with the QTAIM Analyzer: critical points and bond paths of cubane](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_qtaim_analyzer/main/img/qtaim_analyzer.png)

*Cubane: bond (green), ring (red) and cage (blue) critical points with the bond paths.*

## Features

- Bond, ring and cage critical points with a check of the Poincaré–Hopf relation
- Table of ρ, ∇²ρ, ellipticity, G, V, H, \|V\|/G and the bond path length, with CSV export
- Bond paths, dashed where ρ is small, such as hydrogen bonds
- 2D maps of ρ and ∇²ρ on any plane through the molecule, also shown in the 3D view
- Atomic charges, localization and delocalization indices from the atomic basins
- Effective core potentials: the core density in a `.wfx` file of Gaussian is used
- Labels, colors, sizes and opacity set in **Drawing Settings...**
- Results kept in the MoleditPy project file
- No external program needed

![Water dimer with ρ labels and the drawing settings](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_qtaim_analyzer/main/img/drawing_settings.png)

*Water dimer: the dashed path is the hydrogen bond. The labels show ρ in atomic units.*

![2D map of the Laplacian of cubane, in its window and in the 3D view](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_qtaim_analyzer/main/img/map_2d.png)

*Cubane: ∇²ρ on a diagonal plane, with the critical points and bond paths that lie in it.*

## Usage

What the values mean, and how QTAIM relates to NCI, IGMH, ESP, ELF and Fukui functions:
[Reading a Wavefunction](docs/WAVEFUNCTION_ANALYSIS.md) ([日本語](docs/WAVEFUNCTION_ANALYSIS_JP.md)),
or in short: [Six Wavefunction Analyses in Brief](docs/WAVEFUNCTION_SUMMARY.md) ([日本語](docs/WAVEFUNCTION_SUMMARY_JP.md)).
Terms such as ρ, ∇²ρ and BCP from the beginning:
[Wavefunction Analysis from the Beginning](docs/WAVEFUNCTION_BASICS.md) ([日本語](docs/WAVEFUNCTION_BASICS_JP.md)).

1. Write a wavefunction file. ORCA: `orca_2aim name` after the calculation. Gaussian:
   `Output=WFN` or, with an effective core potential, `Output=WFX` in the route and the file name
   at the end of the input.
2. Choose **Analysis ▸ Wavefunction ▸ QTAIM Analyzer...** and open the file with **Open WFN/WFX File...**
   or drop it on this window. Its molecule replaces the open document; MoleditPy asks first if there
   are unsaved changes. The file does not become the current file of MoleditPy.
3. Check what you want and press **Calculate**. The critical points of small molecules take less
   than a second, of 60 atoms about 12 s. A longer calculation shows its progress and can be
   cancelled; what was shown before stays.
4. Select a row of the table to mark that critical point; **Unselect** removes the mark. **Export CSV...** saves the table that
   is shown.
5. The charges and shared electrons of the atoms are off at first, because they take longer. They
   can be added later. When all that is checked is calculated, the button becomes **Recalculate** and
   repeats it with the installed version. The old results stay until the new ones are complete.

**Model** shows the molecule as the AIM model (small atoms, thin sticks), as usual, translucent
or not at all. **Drawing Settings...** sets colors, sizes, opacity and labels. **Atom labels** there
names the atoms in the 3D view as in the tables and the 2D map, which helps to choose the plane of
a map. **Save As...** keeps the values of that window as a preset. The settings are saved when the window closes and kept for later sessions.

| Column | Meaning (atomic units, path length in Å) |
| :--- | :--- |
| CP, Atoms | Name of the critical point; the atoms that its bond path joins |
| rho, Laplacian | Electron density ρ and its Laplacian ∇²ρ |
| Ellipticity | λ₁/λ₂ − 1, for bond critical points |
| G, V, H | Kinetic, potential and total energy density |
| \|V\|/G | Ratio of potential and kinetic energy density |
| Path / A | Length of the bond path |

The line under the table says whether the numbers of critical points satisfy the Poincaré–Hopf
relation. If they do not, some are missing. It also names the version of the plugin that
calculated the results, which for those of a project can be an older one.

### Atoms

**Atomic charges and shared electrons** divides the molecule into atomic basins, bounded by the
surfaces that no gradient path of ρ crosses, and integrates over each. Water takes a few seconds
and benzene about 12 s; the time grows with the size of the molecule.

| Column | Meaning |
| :--- | :--- |
| Electrons, Charge | Electrons in the basin; nuclear charge minus electrons |
| Localization | Electrons that stay in the basin (localization index) |
| Integral of Laplacian | Zero for an exact basin; shows the error of its surface |
| Delocalization | Electrons shared by two atoms (delocalization index), from 0.01 on |

![Water dimer with the charges of its atoms](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_qtaim_analyzer/main/img/atoms.png)

*Water dimer: electrons, charges and localization indices of the atoms.*

Charges are accurate to about 0.003. The line under the table compares the sum of the electrons
with the molecule.

### 2D maps

**2D Map...** opens a window for maps on a plane through three atoms. **From Selected Point**
chooses the atoms around the critical point selected in the table. The plane can be moved along
its normal with **Offset**. **Draw Map** calculates ρ and ∇²ρ together, so switching between them
needs no new calculation. This works before **Calculate** too, but then without critical points
and bond paths.

- **Grid points** sets how fine the map is, along the longer × the shorter side. An empty second
  field takes the same distance between the points in both directions and shows the number in gray.
- The contours are at 2, 4 and 8 times powers of ten (atomic units). For ∇²ρ, red is
  positive and blue is negative, where the density is concentrated. **Contour lines** adds lines,
  solid for positive and dashed for negative values.
- **Range** limits the values that get a color, and the part of the plane that is shown. ρ and ∇²ρ
  have values of their own. Empty fields are automatic and show the value used in gray. After a
  change of the horizontal or vertical range, **Draw Map** calculates that part with all grid points.
- **Levels** switches from the powers of ten to **Equal steps** between the two values.
- **Map Settings...** sets how the map looks: two colors of your choice or a color map such as jet,
  viridis or coolwarm for each quantity, line widths and sizes, values on contour lines, color bar,
  title and axes, and the resolution and background of saved images. It has its own presets. For
  ∇²ρ the middle of the colors is always at zero.
- Atoms, critical points and bond paths are marked if they lie within the given distance of the
  plane; the others are left out.
- **Atoms** draws a black dot at each nucleus, **Atom labels** the name beside it.
- **Show in 3D view** draws the map on its plane in the main window, with its contour lines if they are on.
- **Export CSV...** writes the values with their positions, **Save Image...** a PNG, SVG or PDF.

![Map Settings with the color map jet, and the map in its window and in the 3D view](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_qtaim_analyzer/main/img/map_settings.png)

*∇²ρ of cubane with the color map jet and equal steps from −1 to 1.*

Maps are not saved in the project file.

Exported CSV files start with comment lines (`#`): the version of the plugin, the wavefunction file
and, for results from a project, the version that calculated them if it was another one. Skip them
with `comment="#"` in pandas. Images hold the version in their metadata.

### Projects

A project saved while the window is open keeps the results and the full path of the wavefunction file.
Opening the project shows the results again without calculating and without the file. If there
were no results yet, the file is opened from its path or from the folder of the project.

## Limits

- Functions up to g
- With an effective core potential, only `.wfx` files of Gaussian contain the core density. With
  other files the values near that atom are unreliable; the window says so. If the density then has
  no maximum at the atom, as for iodine with LANL2DZ, the atoms cannot be integrated
- Delocalization indices of DFT use the formula for a single determinant, and with correlated
  methods they are approximations

## Installation

Install it through the MoleditPy Plugin Installer, or download it from the
[MoleditPy Plugin Explorer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=QTAIM+Analyzer)
and unpack the zip into your plugins folder.

## Requirements

- MoleditPy 5.0 or later
- numpy, matplotlib, pyvista, PySide6, rdkit (all provided by MoleditPy)

## Development

Run the tests with `python run_tests.py`. [docs/AIM_CALCULATION.md](docs/AIM_CALCULATION.md)
describes the calculation, its verification and the literature;
[tests/README.md](tests/README.md) gives the origin of the test data, which come from ORCA 6.1.1
and Gaussian 16.

## Validation

Critical points and basins were compared with Multiwfn 3.8(dev), update of 8 December 2024, for
wavefunctions of ORCA and Gaussian: water, its dimer, triplet CH₂, HCl, HI, Li₂, benzene, cubane,
the pyrene cation, ferrocene and Ni(CO)₄. Both programs found the same critical points. ρ, ∇²ρ, the
ellipticity, G, V and H agree within 2 × 10⁻⁹ a.u., except V and H of HI, where the core density is treated
differently (up to 0.045). Atomic charges differ by up to 0.010, LI by 0.017 and DI by 0.009. Where the charges
differ most, a separate integration agrees with this plugin within 0.0002. The atoms of each bond (32 wavefunctions of up to
26 atoms, with La, Ce, Gd, Lu and U) and the values on 2D maps (8 systems) agree too. See
[tests/README.md](tests/README.md) for the tables and what was not compared.

## License

This is a standard open-source project, provided as is, without warranty. The results were
carefully verified (see [Verification](docs/AIM_CALCULATION.md#6-verification)), but please check
them yourself before you rely on them.

LGPL-3.0-or-later. See [LICENSE](LICENSE), [COPYING](COPYING) and
[LICENSING.md](LICENSING.md).
