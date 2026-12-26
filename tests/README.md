# Test data and notices

## Sample outputs

The files in `sample_outputs/` were computed for this project with ORCA 6.1.1:

| Files | Origin |
|---|---|
| `*.wfn` | written by `orca_2aim` from the converged orbitals |
| `*.out` | output of the same jobs, passed through `tools/sanitize_orca_output.py` |
| `orca_molden_density.csv` | densities at 60 points per system, evaluated from the Molden file that `orca_2mkl` wrote for the same job, with the orbital engine of the Molden Analyzer plugin |

`test_fixture_privacy.py` checks that they name no user, machine or path.

The automated tests compare with these ORCA results, with finite differences and with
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

Multiwfn asks to be cited wherever it is used:

- T. Lu, F. Chen, *J. Comput. Chem.* **33**, 580–592 (2012),
  [doi:10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885)
- T. Lu, *J. Chem. Phys.* **161**, 082503 (2024),
  [doi:10.1063/5.0216272](https://doi.org/10.1063/5.0216272)
