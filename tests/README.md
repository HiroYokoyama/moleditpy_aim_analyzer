# Test data and notices

## Sample outputs

The files in `sample_outputs/` come from calculations of small textbook molecules (water,
its dimer, triplet CH₂, benzene, cubane) made for this project with ORCA 6.1.1 and, where the
name starts with `gaussian_`, with Gaussian 16 (B3LYP):

| Files | Origin |
|---|---|
| `*.wfn` | written by `orca_2aim` from the converged orbitals |
| `*.out` | output of the same jobs, passed through `tools/sanitize_orca_output.py` |
| `orca_molden_density.csv` | densities at 60 points per system, evaluated from the Molden file that `orca_2mkl` wrote for the same job, with the orbital engine of the Molden Analyzer plugin |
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

Every bond, ring and cage critical point had its counterpart. The largest differences
in these systems were 1 × 10⁻⁷ bohr in position,
5 × 10⁻¹¹ in ρ, 2 × 10⁻⁷ in ∇²ρ and 3 × 10⁻⁸ in G, V and H (atomic units). For triplet CH₂
Multiwfn did not finish the search, from the `.wfn` or the Molden file of ORCA, so that
system was not compared.

The values in `critical_points.csv` for these five systems are the ones that were compared.
The bond path lengths, the atoms assigned to each bond and all values of CH₂ and of the Gaussian files were not.

Multiwfn asks to be cited wherever it is used:

- T. Lu, F. Chen, *J. Comput. Chem.* **33**, 580–592 (2012),
  [doi:10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885)
- T. Lu, *J. Chem. Phys.* **161**, 082503 (2024),
  [doi:10.1063/5.0216272](https://doi.org/10.1063/5.0216272)
