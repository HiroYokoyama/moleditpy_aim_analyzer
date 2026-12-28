# Test data and notices

## Sample outputs

The files in `sample_outputs/` come from calculations of small textbook molecules (water,
its dimer, triplet CH₂, the methyl radical, benzene, cubane, pyrene cation, Li₂,
hydrogen iodide and chloride, HeH⁺) made for this project with ORCA 6.1.1 and, where the
name starts with `gaussian_`, with Gaussian 16 (B3LYP):

| Files | Origin |
|---|---|
| `*.wfn` | written by `orca_2aim` from the converged orbitals |
| `*.out` | output of the same jobs, passed through `tools/sanitize_orca_output.py` |
| `orca_molden_density.csv` | densities at 60 points per system, evaluated from the Molden file that `orca_2mkl` wrote for the same job, with the orbital engine of the Molden Analyzer plugin |
| `h2o_def2svp.*` | `.wfn` and `.wfx` that ORCA wrote for one job, B3LYP/def2-SVP |
| `gaussian_hi_ecp.wfx` | written by Gaussian (`Output=WFX`), B3LYP/def2-SVP with the core density of iodine; title changed |
| `hi_lanl2dz.wfx`, `gaussian_hi_lanl2dz.*` | HI with a large effective core potential, B3LYP/LANL2DZ, by ORCA and Gaussian |
| `gaussian_ch3.*` | `.wfx` and `.wfn` that Gaussian wrote for the methyl radical, UB3LYP/6-31G(d) |
| `pyrene_cation.*` | ORCA UHF/6-31G(d) `.wfn` (105 orbitals, including `MO100`–`MO105`) and sanitized `.out` |
| `li2.*` | ORCA RHF/6-311G(d) `.wfn` (with a non-nuclear attractor at the bond midpoint) and sanitized `.out` |
| `gaussian_*.wfn` | written by Gaussian (`Output=WFN`) |
| `gaussian_*.log` | output of the same jobs, passed through `tools/sanitize_gaussian_log.py` |
| `gaussian_cubegen.csv` | density without the 1s core and Laplacian at 60 grid points per system, taken from cubes that `cubegen` wrote for the same jobs |
| `critical_points.csv` | critical points and their properties in atomic units, computed by this plugin and written by `tools/make_reference_points.py`; it detects changes and is not an independent check |

`test_fixture_privacy.py` checks that they name no user, machine or path.

The automated tests compare with these ORCA and Gaussian results, with finite differences and with
the Poincaré–Hopf relation. None of them needs or contains output of Multiwfn.

## Notice: comparison with Multiwfn

During development the critical points of the systems below were also compared, by hand,
with those found by Multiwfn 3.8(dev), update of 8 December 2024. No code of Multiwfn is
included in or distributed with this plugin, and its author has not reviewed or endorsed
it.

| System | n, b, r, c (both) | Input of Multiwfn |
|---|---|---|
| Water, RHF/6-31G(d) | 3, 2, 0, 0 | `.wfn` |
| Water, RHF/cc-pVQZ | 3, 2, 0, 0 | `.wfn` |
| Water dimer, RHF/6-311++G(d,p) | 6, 5, 0, 0 | `.wfn` |
| Benzene, RHF/6-31G(d) | 12, 12, 1, 0 | `.wfn` |
| Cubane, RHF/6-31G(d) | 16, 20, 6, 1 | `.wfn` |
| HBr, RHF/def2-TZVP | 2, 1, 0, 0 | `.wfn` |
| Br₂, RHF/def2-SVP | 2, 1, 0, 0 | `.wfn` |
| Pyrene cation, UHF/6-31G(d) (105 MOs) | 26, 29, 4, 0 (Multiwfn default search: 28 BCPs) | `.wfn` |
| Li₂, RHF/6-311G(d) (with NNA) | 3, 2, 0, 0 (Multiwfn default search: 3 attractors) | `.wfn` |

Every bond, ring and cage critical point had its counterpart. The largest differences
in these systems were 1 × 10⁻⁷ bohr in position,
5 × 10⁻¹¹ in ρ, 2 × 10⁻⁷ in ∇²ρ and 3 × 10⁻⁸ in G, V and H (atomic units). For triplet CH₂
Multiwfn did not finish the search, from the `.wfn` or the Molden file of ORCA, so that
system was not compared. For HCl (RHF/def2-TZVP) the searches from the nuclei and the midpoint did not
find the bond point; evaluated at the position this plugin finds, Multiwfn gives a gradient of
5 × 10⁻¹⁰ and the same ρ, ∇²ρ, G and V within 2 × 10⁻⁹.

The values of this plugin in this section, except the attempt with CH₂, are from version 0.7.3.
Pyrene cation and Li₂ were added in version 0.8.3: across the 32 matched non-nuclear critical points
of pyrene cation, the largest differences were 2.5 × 10⁻⁸ bohr in position, 4.7 × 10⁻¹¹ in ρ,
2.8 × 10⁻⁹ in ∇²ρ and 1.7 × 10⁻⁹ in G, V and H; for Li₂, the non-nuclear attractor matched within
1 × 10⁻¹⁰ bohr in position and 5 × 10⁻¹² in ρ, and at the Li–NNA bond critical point Multiwfn gave
a gradient of 4.3 × 10⁻⁸ and the same ρ, ∇²ρ, G, V and H within 10⁻⁸.

The values in `critical_points.csv` for the first five systems are the ones that were compared.
The bond path lengths, the atoms assigned to each bond and all values of CH₂ and of the Gaussian files were not.

The atomic basins were compared with the same program (basin analysis, mixed grids with exact
refinement of the boundaries):

| Quantity | This plugin | Multiwfn, 0.10 bohr | Multiwfn, 0.06 bohr |
|---|---|---|---|
| q(O), water RHF/6-31G(d) | −1.1651 | −1.1682 | −1.1680 |
| ∫∇²ρ over O, same | 0.0004 | 0.0067 | 0.0036 |
| q(O), donor of the water dimer | −1.2576 | −1.2672 | −1.2650 |
| q(H), benzene | 0.024 | 0.023 to 0.029 | |
| DI(C, C) of a bond, benzene | 1.399 | 1.402 | |
| q(Cl), HCl RHF/def2-TZVP | −0.3095 | −0.3106 | |
| ∫∇²ρ over Cl, same | 0.0002 | −0.0033 | |
| q(Br), HBr RHF/def2-TZVP | −0.1149 | −0.1141 | |
| ∫∇²ρ over Br, same | −0.0004 | 0.0039 | |
| q(Li), Li₂ RHF/6-311G(d) | +0.5614 | | +0.5588 |
| N(NNA1), Li₂ RHF/6-311G(d) | 1.1107 | | 1.1175 |

The values of this plugin for water, the dimer, HCl, HBr and Li₂ are those with 1500 or more rays. The
differences of up to 0.01 in the charges come at least partly from the grid of Multiwfn, whose
charge of the dimer moves towards the value of this plugin when the grid is refined; for Li₂,
0.012 e of the diffuse 2s tail lies beyond the 9 bohr ray cutoff of this plugin.

Multiwfn asks to be cited wherever it is used:

- T. Lu, F. Chen, *J. Comput. Chem.* **33**, 580–592 (2012),
  [doi:10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885)
- T. Lu, *J. Chem. Phys.* **161**, 082503 (2024),
  [doi:10.1063/5.0216272](https://doi.org/10.1063/5.0216272)
