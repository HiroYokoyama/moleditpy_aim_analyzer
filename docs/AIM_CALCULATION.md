# How the Critical Points and Basins Are Calculated

Reference for `qtaim_analyzer/wavefunction.py`, `qtaim_analyzer/topology.py`,
`qtaim_analyzer/section.py` and `qtaim_analyzer/basins.py`, which read a `.wfn` or `.wfx` file,
evaluate the electron density with its derivatives, search its critical points, map it on a plane
and integrate it over the atoms. Anyone changing them should verify the result numerically, not by eye: a wrong
density still gives a plausible picture. See [Verification](#6-verification).

All quantities are in atomic units; lengths become angstrom only for display and export.

## 1. Overview

```
file      → Wavefunction → critical points → bond paths → table, CSV, 3D view
            wavefunction.py   topology.py                  report.py, gui.py, project.py
```

In the quantum theory of atoms in molecules (QTAIM) [1] the structure of a molecule is read
from the points where the gradient of the electron density ρ vanishes. They are named after
the signs of the three eigenvalues of the Hessian of ρ:

| Signs | Type | Name | Meaning |
|---|---|---|---|
| − − − | (3,−3) | NCP | maximum, normally a nucleus |
| − − + | (3,−1) | BCP | between two bonded atoms |
| − + + | (3,+1) | RCP | inside a ring |
| + + + | (3,+3) | CCP | inside a cage |

## 2. Reading the file

A `.wfn` file lists primitive Cartesian Gaussians, already uncontracted and normalized. Each
orbital is `phi_i(r) = sum_p C[i][p] * x^l y^m z^n * exp(-alpha_p * r_A^2)` with `x, y, z`
relative to the centre of the primitive. No spherical harmonics, shell order or sign
conventions are involved, so `mo_engine.py` of the other analyzers is not used here.

- `TYPE_POWERS` maps the type numbers 1–35 (s to g) to `(l, m, n)`.
- **Functions beyond g are refused.** Programs do not agree on their order, and a wrong
  order gives a wrong density without any message.
- From centre 100 on the `I3` columns touch; `_integers` then cuts the line by width.
- A file without its `END DATA` line, or whose blocks do not match the header, is refused.
- **CASSCF from ORCA:** `orca_2aim` 6.1.1 writes only the first N/2 orbitals of a singlet with N
  electrons, so occupied active orbitals are missing and the density is wrong. The window
  warns if the number of electrons is not whole or, for `.wfx` files, not the one the file states. A
  `.wfn` file that lacks a whole electron looks like that of another ion, so check the number shown.
- `missing_cores` compares ρ at each nucleus with Z³. Where the 1s electrons are absent (an
  effective core potential), the window warns that values near that atom are unreliable.

### `.wfx` files and core electrons

`parse_wfx` reads the sections of a `.wfx` file, which hold the same data with more digits.
ORCA writes some closing tags behind the last number, so they need not be on their own line.

For atoms with an effective core potential, Gaussian adds an *Additional Electron Density
Function*: the density of the replaced electrons as a sum of s Gaussians `c exp(-a r^2)`.
`Wavefunction._core` adds it to ρ, its gradient and its Hessian. For iodine and silver with
def2-SVP it integrates to 28 electrons. ORCA 6.1.1 writes no such section, neither to `.wfn` nor
to `.wfx`, so there the warning remains. In a `.wfn` file Gaussian lists only the exponents of the
core density, without coefficients; they are skipped, and the warning asks for a `.wfx` file. The plugin has no core densities of its own.

G has no core contribution, because the file has no orbitals for it. G, V and H are therefore
meaningful only where the core density is negligible, as at a usual BCP.

## 3. Density and derivatives

With occupations `n_i`:

```
rho        = sum_i n_i phi_i^2
d_a rho    = 2 sum_i n_i phi_i d_a phi_i
d_ab rho   = 2 sum_i n_i (d_a phi_i d_b phi_i + phi_i d_ab phi_i)
G          = 1/2 sum_i n_i |grad phi_i|^2
```

All derivatives are analytic. A primitive factorizes into x, y and z, so
`Wavefunction._orbitals` needs only the one-dimensional terms

```
f   = x^l e^(-a x^2)
f'  = (l x^(l-1) - 2a x^(l+1)) e^(-a x^2)
f'' = (l(l-1) x^(l-2) - 2a(2l+1) x^l + 4a^2 x^(l+2)) e^(-a x^2)
```

Primitives with `a r^2 > 40` at every point of a batch are skipped.

## 4. Search for the critical points

`topology.analyze` starts Newton searches from many points at once:

1. **Atoms:** on the line between two atoms less than 12 bohr apart, and at the centre of
   every three atoms within 7 bohr of each other.
2. **Rings:** midway between any two ring critical points found, and at their mean. Cage
   points lie there.
3. **Grid:** only if the set is still incomplete, a 0.8 bohr grid over the molecule.
4. **Finer grid:** if it is incomplete even then, a 0.4 bohr grid, of which only the points whose first
   Newton step is at most 0.4 bohr are followed.

Step 1 also starts at every ghost atom and 0.02 to 0.3 bohr around it, and step 3 on more
directions up to 0.5 bohr. In a counterpoise calculation the functions of a ghost oxygen make a
hollow of the density at its place, with maxima, bond, ring and cage points within 0.2 bohr. Their ρ
is about 10⁻⁵.

`_newton` solves `H s = -g` in the eigenvectors of the Hessian, limits a step to 0.25 bohr
and accepts a point once the full step is below 10⁻⁷ bohr. The criterion is the step and not
the gradient, because far from the molecule the gradient is small everywhere. Points with
ρ below 10⁻⁶ are dropped and points closer than 0.01 bohr are merged.

**Nuclei** are taken as maxima without a search: Gaussians have no cusp, so the computed
maximum lies slightly off the nucleus. A critical point within 0.1 bohr of a nucleus, or of
the maximum that belongs to it, is that nucleus. Other maxima are kept as non-nuclear attractors (NNA). Ghost atoms do not count.

### Completeness

The numbers of an isolated molecule satisfy the Poincaré–Hopf relation

```
n - b + r - c = 1
```

Without its core electrons, a heavy atom can have a hollow density without any maximum. The relation can
then hold by chance, as in BiH₃ with a large-core potential, where three points between the hydrogens
look like bonds. The window names such atoms and does not call the set consistent.

The window shows whether the relation holds. If not, critical points are missing or lie where ρ is below
10⁻⁶, as between molecules more than about 7 Å apart or in the middle of a large ring. The relation is
necessary, not sufficient: a missing bond *and* ring point cancel.

### Bond paths

From each BCP the path follows the gradient uphill along both directions of the positive
eigenvalue (`_trace`: fourth-order Runge–Kutta in arc length, 0.04 bohr per step) until it
comes within 0.08 bohr of a nucleus, the density maximum that belongs to it, or an NNA. In
small basis sets the maximum of a hydrogen atom is 0.1 to 0.2 bohr away from the nucleus,
because Gaussian functions have no cusp; the path is then completed to the nucleus. These two ends are the atoms in the table. A BCP
whose path does not reach two ends is listed without atoms.

## 5. Listed quantities

| Column | Definition |
|---|---|
| rho | ρ |
| Laplacian | ∇²ρ = λ₁ + λ₂ + λ₃ |
| Ellipticity | λ₁/λ₂ − 1 with λ₁ ≤ λ₂ < 0, for BCPs |
| G | Lagrangian kinetic energy density, formula above |
| V | potential energy density from the local virial theorem, V = ∇²ρ/4 − 2G |
| H | total energy density, H = G + V |
| \|V\|/G | their ratio |
| Path | length of the bond path, not the distance between the atoms |

The local virial theorem holds for exact and Hartree–Fock densities. For Kohn–Sham
orbitals G is that of the non-interacting system, so V and H are approximations, as in other
QTAIM programs. A negative H at a BCP is commonly read as a covalent contribution [2]. The
dashed paths only mark a small ρ (threshold in the settings), not a kind of bond.

### Basins

`basins.integrate` sends 600 rays from each nucleus and NNA, spread evenly as a Fibonacci
lattice. On each ray it finds the radii where the owner of the points changes:

1. `_owner` follows the gradient uphill (second-order Runge–Kutta, 0.12 bohr or less per step)
   until the path enters a sphere around a maximum that no path can leave.
2. `_surfaces` tests points 0.25 bohr apart (0.5 beyond 4 bohr) with longer steps, then halves
   each interval in which the owner changes seven times. A ray may leave and enter a basin again.
3. Each part of a ray has Gauss–Legendre points, starting anew at 0.04, 0.3, 1.2 and 3 bohr. Rays
   end at 9 bohr.

The planes of the grid, the atoms and the pieces of a basin are independent of each other, so up to
four threads calculate them side by side (`_in_threads`). The results do not depend on the number
of threads. More threads were slower.

The gradient on the paths is interpolated from a 0.15 bohr grid, except within 1.2 bohr of a
nucleus (0.8 for hydrogen). There the interpolation is too coarse; using it moved the charge of
oxygen in water by 0.003. The integrand itself is never interpolated.

With `S_ij(A)`, the overlap of orbitals i and j in basin A, and the occupations `n` of one spin:

```
N(A)       = integral of rho over A          q(A) = Z(A) - N(A)
LI(A)      = sum over spins, i, j  sqrt(n_i n_j) S_ij(A)^2
DI(A, B)   = 2 * sum over spins, i, j  sqrt(n_i n_j) S_ij(A) S_ij(B)
```

For a single determinant LI(A) + ½ Σ DI(A, B) = N(A) [3]. The formula is also applied to
Kohn–Sham orbitals. With fractional occupations it is an approximation. Core electrons from an
effective core potential count in N and q but not in LI and DI. If the file does not tell the
spins, LI and DI are left out.

A `.wfn` file does not name the spin state either. Two orbitals with one electron each are taken as
electrons of the same spin, also if the file comes from an open-shell singlet. For CASSCF(2,2)
wavefunctions of O₂ and CH₂ with these occupations, LI and DI agree with those from the exact pair density of the
singlet within 0.0001; sharing the electrons evenly between the spins would not.

`Integral of Laplacian` vanishes for an exact basin and so shows errors of the surface. The
density of the inner electrons is too steep for the quadrature within 0.3 bohr of a nucleus; that
part follows from the slope at 0.3 bohr (`_inner_flux`, or `_core_flux` for the core density alone
if the surface comes closer).

Without the core electrons of an atom, its density first rises with the distance from the nucleus.
The sphere of step 1 then has to contain the outermost shell. If there is none, as for iodine
with LANL2DZ in a file of ORCA, the integration is refused.

## 6. Verification

`tests/` compares mainly with results that ORCA and Gaussian wrote for the same jobs:

| Check | Reference | Tolerance |
|---|---|---|
| ρ at 360 points, s to g functions | Molden file of `orca_2mkl`, through the MO engine | 10⁻⁶ relative |
| ∫ρ | number of electrons | 10⁻³ |
| ∫G | kinetic energy printed by ORCA | 10⁻⁴ relative |
| valence ρ and ∇²ρ at 120 points, s to g functions | `cubegen` of Gaussian | 5 × 10⁻⁵ relative |
| ∫G | kinetic energy printed by Gaussian | 10⁻⁵ relative |
| ∫∇²ρ | 0 | 0.05 |
| ρ and ∇²ρ of a map | density at the point and finite differences of it | 10⁻¹² and 10⁻³ relative |
| ρ and derivatives from `.wfx` and `.wfn` | the two files that ORCA wrote for one job | 10⁻⁵ relative |
| ∫ρ with core density, HI | 54 electrons | 10⁻³ in the formula, 5 × 10⁻³ over the basins |
| electrons of the basins, water | 10, and LI + ½ Σ DI for each atom | 2 × 10⁻³ |
| ∫∇²ρ over the basins of HCl, all electrons | 0 | 2 × 10⁻³ |
| electrons of HeH⁺, whose hydrogen has no density maximum (STO-3G) | 2 | 2 × 10⁻³ |
| orbitals and derivatives on the grid of the basins | the same orbitals calculated point by point | 10⁻⁷ |
| positions of atoms up to 1000 bohr from the origin, four number formats | water moved by that distance | 10⁻⁵ bohr |
| charges of water | value converged with rays, points and steps | 2 × 10⁻³ |
| gradient and Hessian | finite differences | 10⁻⁵, 10⁻⁴ |
| position and properties of every critical point | earlier results of this plugin (`critical_points.csv`) | 10⁻⁷ in ρ, 10⁻⁵ or 10⁻⁶ in the others, 10⁻³ in path length |
| numbers of critical points | H₂O, (H₂O)₂, CH₂, C₆H₆, cubane, Li₂ (with NNA), pyrene cation (105 MOs) | exact, Poincaré–Hopf |
| Li₂ non-nuclear attractor basins | symmetric Li basins (~2.44 e each) and NNA1 (~1.11 e) | 5 × 10⁻³ |

Checks that were made once and are not part of `tests/`:

- **Another program.** Critical points and their properties for 14 wavefunctions and the
  basins of 11 were compared with Multiwfn, and the basins that differed most with a third integration; see [`tests/README.md`](../tests/README.md).
- **Invariance.** Rotating, moving and reordering the atoms changed neither the critical points nor
  the bonded atoms, and ρ by less than 10⁻¹¹. Charges changed by up to 0.004, the error of 600 rays.
- **Completeness.** A denser search found no further point in 52 random clusters.

[Issue 23](https://github.com/HiroYokoyama/moleditpy_qtaim_analyzer/issues/23) is the record of the
audit of version 0.7.2, and [Issue 27](https://github.com/HiroYokoyama/moleditpy_qtaim_analyzer/issues/27)
of the audit of version 0.8.1 (fixed in 0.8.2–0.8.3), with the faults that were found, the known
limits and what was not covered.

## 7. Drawing and the timer

The host clears its 3D view on every redraw and does not notify plugins. While the window is
open with a file, a timer looks every 0.25 s whether actors of the molecule or
of this window were removed or replaced, and draws the overlay again if so. Actors that others add do not
count, or two analyzers would draw in turn without end. The timer starts when a file is loaded and stops when
the window closes.

If the host shows another molecule, moved atoms or another `.wfn`/`.wfx` file, even one with the same
geometry, the overlay is hidden and the status says why. The results stay in memory and come back with
their molecule and file.

### Opening a file

A file opened by the user becomes a new document, in the order of the host's own 3D files:
`check_unsaved_changes`, `clear_all`, the molecule, `reset_history`. `clear_all` calls the reset
handlers of all plugins; `opening` keeps this window from closing itself. While the host opens a
project there is no reset, because it would empty that project.

The menu entry loads the file that the host shows already, unless the window has it. The molecule of the host
stays if its geometry is that of the file, and becomes the first undo state if there are no undo steps yet.
Otherwise the file is opened as a new document, so the user is asked first.

A file that was written again is noticed by its SHA-256 digest before each calculation. It is read again and the
results of its old content are removed.

### Results in the project file

`project.py` turns the critical points, bond paths and atom positions into plain numbers for
the project file and back. The wavefunction itself is not saved, so **Calculate** reads the
`.wfn` file again. Basins are saved with their table values, not their surfaces. The saved results are shown only if their atoms match the molecule of the
project within 0.01 Å; damaged ones are ignored and the file is opened instead. The
file beside the project comes before the one at the stored path. If it cannot be used, the entry of the
project is kept and saved again. The results
note the plugin version that calculated them, which goes into exported CSV files. Raise
`FORMAT` when the layout changes.

### 2D maps

`section.plane_through` puts the plane through three atoms: the first axis runs from the first
to the second atom, and the offset moves the plane along the normal. Atoms on a line do not fix a
plane; one that contains the line is then chosen and the window says so.
`section.atoms_for_point` takes the end atoms of a BCP and adds the third atom from the nearest
eight that brings the plane closest to the point; for ring and cage points all three are chosen
this way.

The map covers the chosen atoms and all others within 1 bohr of the plane, plus the margin.
`section.axes` ends both sides exactly at these limits. The points of the shorter side are as many as
given for it, or as many as it takes to be no farther apart than those of the longer side.
`section.compute` evaluates ρ and ∇²ρ at every grid point with the formulas of section 3; nothing
is interpolated in the CSV file. The colored areas and lines are drawn between the grid points by
matplotlib, in the figure and in the picture that the 3D view shows on the plane.

The levels are 2, 4, 8 × 10ⁿ with n from −3 to 1; also 0.001 for ρ, and both signs and zero for ∇²ρ.
With a chosen range they are those inside it. If its largest value is below 1 for ρ or 2 for ∇²ρ, they
start at a thousandth of that value. Equal steps divide the range evenly, from 0 to 0.4 for ρ and −1 to
1 for ∇²ρ if none is given. The colors of ∇²ρ are assigned by the distance from zero, so that zero keeps
the middle color in a range that is not symmetric. A range that is empty is not used, and the window
says so.
Critical points and paths are the calculated ones, projected onto the plane.

## 8. Limits

- Functions up to g.
- Core densities only from `.wfx` files that contain them.
- Charges are accurate to about 0.003 with 600 rays. Very diffuse densities, such as anions, lose a
  little more beyond 9 bohr; the sum of the electrons shows it.
- The number of start points grows with the third power of the atoms that lie close
  together. A 60-atom stack of benzene molecules took about 12 s.

## References

1. R. F. W. Bader, *Chem. Rev.* **91**, 893–928 (1991),
   [doi:10.1021/cr00005a013](https://doi.org/10.1021/cr00005a013)
2. D. Cremer, E. Kraka, *Angew. Chem. Int. Ed. Engl.* **23**, 627–628 (1984),
   [doi:10.1002/anie.198406271](https://doi.org/10.1002/anie.198406271)
3. X. Fradera, M. A. Austen, R. F. W. Bader, *J. Phys. Chem. A* **103**, 304–314 (1999),
   [doi:10.1021/jp983362q](https://doi.org/10.1021/jp983362q)
