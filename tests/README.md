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
| `gdcl3_ecp.wfn.gz` | GdCl₃, octet, UPBE/def2-SVP with the core potential of def2 on Gd, idealized geometry; compressed |
| `gaussian_hi_ecp.wfx` | written by Gaussian (`Output=WFX`), B3LYP/def2-SVP with the core density of iodine; title changed |
| `hi_lanl2dz.wfx`, `gaussian_hi_lanl2dz.*` | HI with a large effective core potential, B3LYP/LANL2DZ, by ORCA and Gaussian |
| `gaussian_ch3.*` | `.wfx` and `.wfn` that Gaussian wrote for the methyl radical, UB3LYP/6-31G(d) |
| `pyrene_cation.*` | ORCA UHF/6-31G(d) `.wfn` (105 orbitals, including `MO100`–`MO105`) and sanitized `.out` |
| `li2.*` | ORCA RHF/6-311G(d) `.wfn` (with a non-nuclear attractor at the bond midpoint) and sanitized `.out` |
| `gaussian_*.wfn` | written by Gaussian (`Output=WFN`) |
| `water_counterpoise.wfn` | acceptor water in the basis set of the water dimer, RHF/def2-TZVP, written by PySCF 2.14; the donor is a ghost, its labels changed to `Bq` |
| `gaussian_*.log` | output of the same jobs, passed through `tools/sanitize_gaussian_log.py` |
| `gaussian_cubegen.csv` | density without the 1s core and Laplacian at 60 grid points per system, taken from cubes that `cubegen` wrote for the same jobs |
| `critical_points.csv` | critical points and their properties in atomic units, computed by this plugin and written by `tools/make_reference_points.py`; it detects changes and is not an independent check |

`test_fixture_privacy.py` checks that they name no user, machine or path.

The automated tests compare with these ORCA and Gaussian results, with finite differences and with
the Poincaré–Hopf relation. None of them needs or contains output of Multiwfn.

## Notice: comparison with Multiwfn

The results of the systems below were also compared, by hand, with Multiwfn 3.8(dev), update of
8 December 2024. No code of Multiwfn is included in or distributed with this plugin, and its
author has not reviewed or endorsed it. All values are in atomic units.

### Critical points

Both programs read the same file. The searches of Multiwfn from the nuclei, the midpoints of pairs and the centers
of triangles and tetrahedra were completed with random start points, because without these it did not find all
bond points of CH₂, HCl and Li₂.

| System | Wavefunction | n, b, r, c (both) | Position | ρ | ∇²ρ | ε | G, V, H | Path length |
|---|---|---|---|---|---|---|---|---|
| Water | RHF/6-31G(d) | 3, 2, 0, 0 | 4 × 10⁻¹³ | 4 × 10⁻¹¹ | 3 × 10⁻¹⁰ | 7 × 10⁻¹¹ | 5 × 10⁻¹¹ | 2 × 10⁻⁶ |
| Water | RHF/cc-pVQZ | 3, 2, 0, 0 | 5 × 10⁻¹³ | 5 × 10⁻¹¹ | 3 × 10⁻¹⁰ | 5 × 10⁻¹¹ | 5 × 10⁻¹¹ | 8 × 10⁻⁶ |
| Water, relaxed density | MP2(Full)/6-311++G(d,p) | 3, 2, 0, 0 | 5 × 10⁻¹³ | 3 × 10⁻¹¹ | 8 × 10⁻¹¹ | 1 × 10⁻¹⁰ | 1 × 10⁻¹¹ | 4 × 10⁻⁶ |
| Water dimer | RHF/6-311++G(d,p) | 6, 5, 0, 0 | 6 × 10⁻¹³ | 4 × 10⁻¹¹ | 4 × 10⁻¹⁰ | 4 × 10⁻¹⁰ | 4 × 10⁻¹¹ | 2 × 10⁻⁵ |
| CH₂, triplet | UHF/6-31G(d) | 3, 2, 0, 0 | 2 × 10⁻¹³ | 1 × 10⁻¹¹ | 4 × 10⁻¹¹ | 5 × 10⁻¹¹ | 5 × 10⁻¹¹ | 7 × 10⁻⁶ |
| Benzene | RHF/6-31G(d) | 12, 12, 1, 0 | 6 × 10⁻¹³ | 4 × 10⁻¹¹ | 4 × 10⁻¹⁰ | 2 × 10⁻¹⁰ | 5 × 10⁻¹¹ | 6 × 10⁻⁶ |
| Cubane | RHF/6-31G(d) | 16, 20, 6, 1 | 8 × 10⁻¹³ | 5 × 10⁻¹¹ | 5 × 10⁻¹¹ | 1 × 10⁻¹⁰ | 5 × 10⁻¹¹ | 1 × 10⁻⁵ |
| Pyrene cation | UHF/6-31G(d) | 26, 29, 4, 0 | 8 × 10⁻¹³ | 5 × 10⁻¹¹ | 5 × 10⁻¹⁰ | 2 × 10⁻¹⁰ | 5 × 10⁻¹¹ | 9 × 10⁻⁶ |
| HCl | RHF/def2-TZVP | 2, 1, 0, 0 | 2 × 10⁻¹⁴ | 5 × 10⁻¹¹ | 1 × 10⁻¹¹ | 0 | 1 × 10⁻¹¹ | 4 × 10⁻⁶ |
| Li₂ (with NNA) | RHF/6-311G(d) | 3, 2, 0, 0 | 4 × 10⁻¹³ | 5 × 10⁻¹² | 2 × 10⁻¹² | 0 | 4 × 10⁻¹³ | 9 × 10⁻⁷ |
| HI, `.wfx` with core density | B3LYP/def2-SVP | 2, 1, 0, 0 | 1 × 10⁻¹³ | 8 × 10⁻¹² | 1 × 10⁻¹² | 0 | **4 × 10⁻⁶** | 3 × 10⁻⁶ |
| HI, `.wfx` with core density | B3LYP/LANL2DZ | 2, 1, 0, 0 | 5 × 10⁻¹³ | 5 × 10⁻¹¹ | 4 × 10⁻¹² | 0 | **0.045** | 6 × 10⁻⁶ |
| Ferrocene | PBE0/def2-SVP | 21, 30, 10, 0 | 8 × 10⁻¹³ | 5 × 10⁻¹¹ | 4 × 10⁻¹⁰ | 2 × 10⁻⁹ | 5 × 10⁻¹¹ | 7 × 10⁻⁵ |
| Ni(CO)₄ | PBE0/def2-SVP | 9, 8, 0, 0 | 6 × 10⁻¹³ | 5 × 10⁻¹¹ | 4 × 10⁻¹⁰ | 4 × 10⁻¹⁰ | 5 × 10⁻¹⁰ | 6 × 10⁻⁶ |

The columns are the largest differences over all bond, ring and cage points and non-nuclear attractors, for the
path lengths over all bonds. Those in ρ and most others are the rounding of the ten digits that Multiwfn prints.
Path lengths are compared up to the density maximum, where Multiwfn ends; this plugin ends at the nucleus,
up to 0.05 bohr farther.

- **HI:** V, and so H, differ by a quarter of the ∇²ρ of the core density (0.182 for LANL2DZ). This plugin takes V from
  ∇²ρ of the whole density, Multiwfn from that of the orbitals. The window has a note where this matters.
- **Ghost atoms** (`water_counterpoise.wfn`): both find the points with ρ above 10⁻⁶ around the ghost oxygen. Multiwfn
  lists an attractor and a cage point with lower ρ as well, which this plugin leaves out.

### Bond atoms

The nuclei at the two ends of each bond path are the same in both programs for every bond of: water (RHF/cc-pVQZ and
relaxed MP2), its dimer, triplet CH₂, benzene, cubane, naphthalene, aspirin, caffeine, the benzene dimer (24 atoms),
the pyrene cation, HCl, Li₂ (with its non-nuclear attractor), O₃ (MP2), CH₃Br, formaldehyde, HI, Ni(CO)₄,
ferrocene, OsO₄, YCl₃, [Co(CN)₆]³⁻, [Mn(H₂O)₆]²⁺, [IrCl₆]³⁻, and LaCl₃, GdCl₃, LuCl₃, CeF₄ and UF₆ with core
potentials (PBE/def2-TZVP), the last three also with all electrons (PBE-DKH/DKH-def2-SVP, SARC-DKH-TZVP on the metal).

Up to version 0.8.11, the bonds of Gd with the core potential of def2 had no atoms. Its 4s orbital leaves a density of
4013 a.u. at the nucleus, which was taken for that of the core. The trichlorides of all lanthanides from Ce to Yb were
calculated with def2-SVP and (except Gd) def2-TZVP to look for others: Tb and Dy have such a density too. All
of them now get their three bonds, and the missing core is reported.

### 2D maps

Multiwfn calculated ρ and ∇²ρ at 60 × 50 points of the plane through atoms 1, 2 and 3 of the water dimer,
benzene, O₃ (MP2), ferrocene, Ni(CO)₄, CH₂, OsO₄ and water (cc-pVQZ), and the plugin at the coordinates it wrote. These have
five decimals (in Å). More than 0.2 bohr from the nuclei, each difference is smaller than the change of the value by that rounding.

### Atomic basins

600 rays (the default) against the mixed grids of Multiwfn with exact refinement of the boundaries:

| System | Grid of Multiwfn (bohr) | Example | Plugin | Multiwfn | Largest ΔN | ΔLI | ΔDI |
|---|---|---|---|---|---|---|---|
| Water, relaxed MP2 | 0.10 | N(H) | 0.4304 | 0.4280 | 0.0046 | | |
| | 0.06 | | | 0.4271 | 0.0067 | | |
| Water dimer | 0.10 | N(O), acceptor | 9.2231 | 9.2332 | 0.0101 | 0.0165 | 0.0087 |
| | 0.06 | | | 9.2309 | 0.0078 | 0.0129 | 0.0057 |
| CH₂, triplet | 0.10 | N(C) | 6.1845 | 6.1868 | 0.0023 | 0.0028 | 0.0005 |
| | 0.06 | | | 6.1863 | 0.0018 | 0.0023 | 0.0003 |
| HCl | 0.10 | N(Cl) | 17.3092 | 17.3107 | 0.0015 | 0.0022 | 0.0010 |
| | 0.06 | | | 17.3095 | 0.0003 | 0.0005 | 0.0003 |
| Li₂ | 0.10 | N(NNA1) | 1.1103 | 1.1152 | 0.0049 | 0.0017 | 0.0031 |
| Benzene | 0.10 | DI(C, C) | 1.3996 | 1.3991 | 0.0059 | 0.0062 | 0.0007 |
| Cubane | 0.10 | DI(C, C) | 0.9600 | 0.9594 | 0.0017 | 0.0017 | 0.0006 |
| HI, def2-SVP, core density | 0.10 | N(I) | 52.8848 | 52.8843 | 0.0013 | 0.0012 | 0.0004 |
| | 0.06 | | | 52.8856 | 0.0008 | 0.0011 | 0.0003 |
| HI, LANL2DZ, core density | 0.10 | N(I) | 52.9478 | 52.9481 | 0.0003 | 0.0006 | 0.0004 |
| | 0.06 | | | 52.9495 | 0.0016 | 0.0019 | 0.0002 |
| Ni(CO)₄ | 0.10 | N(C) | 4.9368 | 4.9465 | 0.0100 | 0.0080 | 0.0050 |
| Ferrocene | 0.10 | DI(C, C) | 1.2361 | 1.2357 | 0.0085 | 0.0078 | 0.0014 |

The three largest differences were settled with a third integration, written separately, that follows the exact gradient
instead of an interpolated one:

| Atom | This plugin | Third integration | Multiwfn, finest grid |
|---|---|---|---|
| H, water, relaxed MP2 | 0.4304 | 0.4304 | 0.4271 |
| H, donor of the water dimer | 0.4083 | 0.4083 | 0.4044 |
| O, acceptor of the water dimer | 9.2231 | 9.2230 | 9.2309 |
| C, Ni(CO)₄ | 4.9368 | 4.9370 | 4.9465 |

So these differences come from the grid of Multiwfn. For water, its dimer, benzene, Li₂ and Ni(CO)₄,
2400 rays instead of 600 change N by at most 0.0015. For Li₂, 0.012 electrons of the diffuse 2s tail lie beyond the 9 bohr where the rays end.
This plugin gives no LI and DI for the MP2 file, which does not tell the spins.

LI and DI of the CASSCF(2,2) singlets of O₂ and CH₂ from `.wfn` files of PySCF, with two occupations of 1, agree with those
from the exact pair density within 0.0001.

### Files of other programs

Checked by hand: `.wfn` files of PySCF 2.14 (water with cc-pVDZ, cc-pVTZ and cc-pVQZ, so up to g functions, CH₃, O₂, HI with ECP,
water with a ghost water) give the density of PySCF within 2 × 10⁻⁷ (relative), and `.wfn` and `.wfx` files that Multiwfn wrote from
Molden files within 2 × 10⁻⁶ and 2 × 10⁻¹⁰. The limits are the digits of the `.wfn` format.

### Not compared

- `gaussian_hi_lanl2dz.wfn`, HI with a large core potential and no core density. Multiwfn adds a core density of its own; this
  plugin warns and does not integrate the atoms.
- Basins of molecules with more than 21 atoms and of compounds of the f block.
- Basins at 0.06 bohr for Li₂, benzene, cubane, ferrocene and Ni(CO)₄, and basins of the pyrene cation.
- Files of Molden2AIM, and h functions, which are not supported.

Multiwfn asks to be cited wherever it is used:

- T. Lu, F. Chen, *J. Comput. Chem.* **33**, 580–592 (2012),
  [doi:10.1002/jcc.22885](https://doi.org/10.1002/jcc.22885)
- T. Lu, *J. Chem. Phys.* **161**, 082503 (2024),
  [doi:10.1063/5.0216272](https://doi.org/10.1063/5.0216272)
