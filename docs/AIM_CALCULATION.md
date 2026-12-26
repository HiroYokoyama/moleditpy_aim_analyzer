# How the Critical Points Are Found

Reference for `qtaim_analyzer/wavefunction.py`, `qtaim_analyzer/topology.py` and
`qtaim_analyzer/section.py`, which read a `.wfn` file, evaluate the electron density with its
derivatives, search its critical points and map it on a plane. Anyone changing them should verify the result numerically, not by eye: a wrong
density still gives a plausible picture. See [Verification](#6-verification).

All quantities are in atomic units; lengths become angstrom only for display and export.

## 1. Overview

```
.wfn file → Wavefunction → critical points → bond paths → table, CSV, 3D view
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

## 2. Reading the `.wfn` file

A `.wfn` file lists primitive Cartesian Gaussians, already uncontracted and normalized. Each
orbital is `phi_i(r) = sum_p C[i][p] * x^l y^m z^n * exp(-alpha_p * r_A^2)` with `x, y, z`
relative to the centre of the primitive. No spherical harmonics, shell order or sign
conventions are involved, so `mo_engine.py` of the other analyzers is not used here.

- `TYPE_POWERS` maps the type numbers 1–35 (s to g) to `(l, m, n)`.
- **Functions beyond g are refused.** Programs do not agree on their order, and a wrong
  order gives a wrong density without any message.
- From centre 100 on the `I3` columns touch; `_integers` then cuts the line by width.
- A file without its `END DATA` line, or whose blocks do not match the header, is refused.
- `missing_cores` compares ρ at each nucleus with Z³. Where the 1s electrons are absent (an
  effective core potential), the window warns that values near that atom are unreliable.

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

`_newton` solves `H s = -g` in the eigenvectors of the Hessian, limits a step to 0.25 bohr
and accepts a point once the full step is below 10⁻⁷ bohr. The criterion is the step and not
the gradient, because far from the molecule the gradient is small everywhere. Points with
ρ below 10⁻⁶ are dropped and points closer than 0.01 bohr are merged.

**Nuclei** are taken as maxima without a search: Gaussians have no cusp, so the computed
maximum lies slightly off the nucleus. A critical point within 0.1 bohr of a nucleus is that
nucleus. Other maxima are kept as non-nuclear attractors (NNA). Ghost atoms do not count.

### Completeness

The numbers of an isolated molecule satisfy the Poincaré–Hopf relation

```
n - b + r - c = 1
```

The window shows whether they do. If not, critical points are missing. The relation is
necessary, not sufficient: a missing bond *and* ring point cancel.

### Bond paths

From each BCP the path follows the gradient uphill along both directions of the positive
eigenvalue (`_trace`: fourth-order Runge–Kutta in arc length, 0.04 bohr per step) until it
comes within 0.08 bohr of a nucleus or NNA. These two ends are the atoms in the table. A BCP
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
| gradient and Hessian | finite differences | 10⁻⁵, 10⁻⁴ |
| position and properties of every critical point | earlier results of this plugin (`critical_points.csv`) | 10⁻⁷ in ρ, 10⁻⁵ or 10⁻⁶ in the others, 10⁻³ in path length |
| numbers of critical points | H₂O, (H₂O)₂, CH₂, C₆H₆, cubane | exact, Poincaré–Hopf |

A one-time comparison with another program is described in
[`tests/README.md`](../tests/README.md).

## 7. Drawing and the timer

The host clears its 3D view on every redraw and does not notify plugins. While the window is
open with a file, a timer looks every 0.25 s whether the actors of the molecule were
replaced, and draws the overlay again if so. It starts when a file is loaded and stops when
the window closes. If the host shows another molecule, the results are cleared.

### Results in the project file

`project.py` turns the critical points, bond paths and atom positions into plain numbers for
the project file and back. The wavefunction itself is not saved, so **Calculate** reads the
`.wfn` file again. The saved results are shown only if their atoms match the molecule of the
project within 0.01 Å; damaged ones are ignored and the file is opened instead. Raise
`FORMAT` when the layout changes.

### 2D maps

`section.plane_through` puts the plane through three atoms: the first axis runs from the first
to the second atom, and the offset moves the plane along the normal. Atoms on a line do not fix a
plane; one that contains the line is then chosen and the window says so.
`section.atoms_for_point` takes the end atoms of a BCP and adds the third atom from the nearest
eight that brings the plane closest to the point; for ring and cage points all three are chosen
this way.

The map covers the chosen atoms and all others within 1 bohr of the plane, plus the margin.
`section.compute` evaluates ρ and ∇²ρ at every grid point with the formulas of section 3; nothing
is interpolated. The 3D view shows the same grid with the colors of the figure.

The levels are 0.001 and 2, 4, 8 × 10ⁿ with n from −3 to 1, for ∇²ρ with both signs and zero.
Critical points and paths are the calculated ones, projected onto the plane.

## 8. Limits

- No atomic basins: no AIM charges or delocalization indices.
- Only `.wfn`, not `.wfx`; functions up to g.
- The number of start points grows with the third power of the atoms that lie close
  together. A 60-atom stack of benzene molecules took about 12 s.

## References

1. R. F. W. Bader, *Chem. Rev.* **91**, 893–928 (1991),
   [doi:10.1021/cr00005a013](https://doi.org/10.1021/cr00005a013)
2. D. Cremer, E. Kraka, *Angew. Chem. Int. Ed. Engl.* **23**, 627–628 (1984),
   [doi:10.1002/anie.198406271](https://doi.org/10.1002/anie.198406271)
