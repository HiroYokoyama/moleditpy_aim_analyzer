# Wavefunction Analysis from the Beginning: from ρ to Critical Points

[日本語](WAVEFUNCTION_BASICS_JP.md)

This page explains symbols and terms such as ρ, ∇²ρ and BCP step by step, without assuming that you know them. How to read each of the six analyses is described in the next page, [Reading a Wavefunction: Six Analyses](WAVEFUNCTION_ANALYSIS.md). To look up a single term, go to the [list at the end](#9-symbols-and-abbreviations).

## 1. Wavefunction and orbitals

A quantum chemical calculation gives a **wavefunction**, which describes the state of the electrons. Hartree–Fock and DFT express it by a set of **molecular orbitals** φ (phi). An orbital holds up to two electrons; the number in it is its **occupation** n.

A `.wfn` or `.wfx` file contains three things:

- the kinds and positions of the atoms
- the shapes of the occupied orbitals, as sums of Gaussian functions
- the occupation and energy of each orbital

Empty orbitals are normally absent. The analyses described here need only the occupied ones.

## 2. The electron density ρ (rho)

**ρ is the Greek letter rho and stands for the electron density.** It tells how densely the electrons are found at a place. It is the sum of the squared orbitals, each times its occupation:

```
ρ(r) = Σ nᵢ |φᵢ(r)|²
```

Here r is a position in space. ρ has one value at each place. Added up (integrated) over all space, it gives the number of electrons. It is never negative.

Its unit is electrons per volume. This page uses **atomic units** (a.u.), which for ρ means electrons per bohr³. One bohr is 0.529 Å.

| Place | ρ / a.u. |
| :--- | ---: |
| At the nucleus of carbon (benzene) | about 120 |
| Middle of a C–C bond (benzene) | 0.320 |
| Within an O–H bond (water dimer) | 0.37 |
| Within the hydrogen bond O···H (water dimer) | 0.022 |
| Center of the benzene ring | 0.020 |
| Value taken as the "surface" of a molecule | 0.001 |

The density is extremely high near a nucleus, moderate in a bond, and falls quickly outside the molecule. Most weak interactions take place at less than a tenth of the density of a covalent bond, so finding them needs special functions.

![Electron density and critical points in the plane of benzene](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_qtaim_analyzer/main/img/basics_density.png)

*ρ in the plane of benzene. Darker means denser, and each line joins points of equal value. Section 5 explains the green and red points.*

## 3. Showing a quantity that fills space

There are three main ways to draw a quantity that has a value at every place:

- **Isosurface:** the surface that joins all points of the same value, the **isovalue**. Think of a contour line on a map, in three dimensions. Another isovalue gives a surface of another size.
- **Section:** the values on one plane, as colors or contour lines, as in the picture above.
- **Colored surface:** the isosurface of one quantity, colored by another. For the ESP, the surface is one of ρ and the color is the electrostatic potential.

The program divides space into a fine grid and calculates the value at each point. The distance between the points is the **spacing**, and the space left around the molecule is the **margin**. Half the spacing gives a smoother picture but eight times as many points. A **cube file** stores the values of such a grid.

## 4. How the density changes: ∇ρ, ∇²ρ, λ

Not only the value of ρ but also **the way it changes** carries information. Compare it with a landscape in which ρ is the altitude.

The **gradient ∇ρ** (nabla rho) is the slope. It is an arrow in the direction in which ρ increases fastest, and its length \|∇ρ\| is the steepness. Where the ground is level it is zero.

The **Hessian** is a 3 × 3 table that describes how the slope itself changes, that is, the curvature. It yields three directions at right angles, each with its curvature λ₁ ≤ λ₂ ≤ λ₃ (lambda), the **eigenvalues**:

- λ negative: like a summit in this direction; ρ decreases to both sides
- λ positive: like the bottom of a valley in this direction; ρ increases to both sides

The **Laplacian ∇²ρ** (nabla squared rho) is the sum λ₁ + λ₂ + λ₃. It compares the density at the point with the average close around it:

- **∇²ρ negative:** denser than the surroundings. Electrons are **concentrated** there.
- **∇²ρ positive:** less dense than the surroundings. Electrons are **depleted** there.

A positive ∇²ρ does not mean that ρ is small. It is a comparison with the surroundings, not a value of the density.

## 5. Critical points: BCP, RCP, CCP

A **critical point (CP)** is a point where the slope ∇ρ is zero. In a landscape these are summits, passes and the bottoms of basins. The signs of the three λ divide them into four kinds:

| Short | Name | Signs of λ | In a landscape | Where |
| :--- | :--- | :--- | :--- | :--- |
| NCP | nuclear critical point | − − − | summit | normally at a nucleus |
| **BCP** | **bond critical point** | − − + | mountain pass | between two bonded atoms |
| RCP | ring critical point | − + + | low point inside a ring | inside a ring |
| CCP | cage critical point | + + + | bottom in all directions | inside a cage |

**A BCP is a mountain pass.** Walk along the ridge from one summit (atom) to the next: the lowest point of the way is the pass. Along the line from atom to atom the density is lowest there; at right angles to it, it is highest. The green points in the picture above are the BCPs of benzene, six for C–C and six for C–H. The red point is the RCP at the center of the ring.

A **bond path** is the line of highest density from a BCP to the atoms on both sides: the ridge in this comparison. It usually runs close to the straight line of the bond, and can bend outward in strained rings.

The BCP is used as the point that represents a bond. "The density of the bond" usually means ρ at its BCP.

**Checking the numbers.** For an isolated molecule, the numbers of the four kinds always satisfy the Poincaré–Hopf relation:

```
NCP − BCP + RCP − CCP = 1

benzene: 12 − 12 + 1 − 0 = 1
cubane:  16 − 20 + 6 − 1 = 1
```

If they do not, some points have not been found. If they do, one BCP and one RCP may still be missing together.

The **ellipticity ε** (epsilon) is λ₁/λ₂ − 1. It tells whether the density around the BCP is round or flattened in cross-section; round gives 0. It is 0.23 for C–C in benzene and 0.006 for C–C in cubane, which has only single bonds. Double-bond character (π electrons) tends to make it larger.

## 6. Energy densities: G, V, H

Energy, too, can be described by a density at each place.

| Symbol | Name | Sign | Meaning |
| :--- | :--- | :--- | :--- |
| G | kinetic energy density | positive | motion of the electrons; large where they are confined |
| V | potential energy density | negative | stabilization, mainly by the attraction of the nuclei |
| H | total energy density | either | H = G + V |

They are connected with ∇²ρ by the local virial theorem (atomic units):

```
¼ ∇²ρ = 2G + V
```

If the stabilization V outweighs the motion G, H is negative; at a BCP this is read as covalent character. The ratio **\|V\|/G** expresses the same: above 1, H is negative, and above 2, ∇²ρ is negative as well.

All three are densities at one place. **V or H at a BCP is not the energy of the bond.**

## 7. Atoms in a molecule: basins, charges, shared electrons

The electron density has no borders of atoms drawn in it. An atomic charge needs a rule that tells which electrons belong to which atom, and there are several:

- A **basin** is the rule of QTAIM. From any point, walking uphill in ρ normally leads to one of the nuclei. All points that lead to the same nucleus form the basin of that atom. It depends on ρ alone, and its border is a sharp surface.
- The **Hirshfeld** partition draws no border. It places isolated atoms at the same positions and shares the electrons at each point in the ratio of their densities. IGMH uses it.
- The **Becke** partition is smooth as well. Its ratio depends on the distances to the atoms and on their sizes. The Fukui Function Analyzer uses it for the values of the atoms.

The **charge q** is the atomic number minus the number of electrons that belong to the atom. Different rules give different charges for the same molecule.

QTAIM can also count shared electrons:

- **Localization index (LI):** the electrons that stay within an atom
- **Delocalization index (DI):** the electrons that two atoms share, a quantity close to a bond order

| Bond (RHF calculation) | DI | Meaning |
| :--- | ---: | :--- |
| C–C (cubane) | 0.95 | nonpolar single bond, about 1 |
| C–C (benzene) | 1.40 | between a single and a double bond |
| O–H (water) | 0.67 | one electron pair, shifted toward oxygen |
| O···H (hydrogen bond of the water dimer) | 0.06 | hardly any sharing |

## 8. Finding weak interactions: RDG and sign(λ₂)ρ

The **reduced density gradient (RDG)** is the slope \|∇ρ\| divided by a power of the density, so that it has no unit:

```
RDG = |∇ρ| / ( 2 (3π²)^(1/3) ρ^(4/3) )
```

It is large where ρ simply fades away, as outside a molecule, and small where the densities of two atoms overlap and their slopes cancel. At a BCP, ∇ρ = 0, so the RDG is zero too.

![ρ, ∇²ρ and RDG along the hydrogen bond of the water dimer](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_qtaim_analyzer/main/img/basics_profile.png)

*Values along O–H···O of the water dimer. The left green line is the BCP of the covalent O–H bond, the right one that of the hydrogen bond.*

This picture brings together what has been said so far:

- **ρ (top):** the scale is logarithmic. Both BCPs are low points on the way, that is, passes. The density in the hydrogen bond is about 1/16 of that in the covalent bond.
- **∇²ρ (middle):** strongly negative at the covalent BCP, slightly positive at that of the hydrogen bond.
- **RDG (bottom):** it falls to zero at both. The RDG alone cannot tell a covalent bond from a hydrogen bond, so ρ has to be considered as well.

**sign(λ₂)ρ** is ρ with the sign of λ₂. It separates attractive contacts from crowded places:

- At a BCP, λ₂ is negative and so is the value: −0.022 at the BCP of the hydrogen bond.
- At the center of a ring (RCP), λ₂ is positive and so is the value: +0.020 at the center of benzene.

Its magnitude is ρ itself, so values near zero belong to weak contacts. The colors of NCI and IGMH show this value.

## 9. Symbols and abbreviations

| Symbol | Name | Meaning |
| :--- | :--- | :--- |
| ρ | rho, electron density | how densely electrons are found at a place |
| φ | phi, orbital | molecular orbital |
| r | position | a place in space |
| ∇ρ | gradient | slope of the density |
| ∇²ρ | Laplacian | negative: electrons concentrated; positive: depleted |
| λ₁, λ₂, λ₃ | lambda, eigenvalues | curvature in three directions |
| ε | epsilon, ellipticity | how flat a bond is in cross-section at its BCP |
| CP | critical point | point where ∇ρ = 0 |
| NCP / BCP / RCP / CCP | nuclear / bond / ring / cage critical point | see section 5 |
| NNA | non-nuclear attractor | maximum of the density away from any nucleus, as in Li₂ |
| G, V, H | energy densities | kinetic, potential, total |
| q | charge | charge of an atom |
| LI, DI | localization / delocalization index | electrons kept within an atom / shared by two atoms |
| QTAIM | quantum theory of atoms in molecules | theory that finds atoms and bonds in the landscape of ρ |
| NCI | non-covalent interaction | also the name of its analysis with the RDG |
| RDG | reduced density gradient | see section 8 |
| sign(λ₂)ρ | | ρ with the sign of λ₂ |
| IGMH | independent gradient model based on Hirshfeld partition | analysis of interactions between fragments |
| δg | delta g | how far the density gradients of the parts cancel |
| ESP, V(r) | electrostatic potential | energy of a positive unit charge at a place |
| ELF | electron localization function | how well electrons are localized, from 0 to 1 |
| f⁺, f⁻, f⁰ | Fukui functions | change of ρ when an electron is added or removed |
| Δf | dual descriptor | f⁺ − f⁻ |
| ECP | effective core potential | replaces the core electrons in a calculation |
| EDF | electron density function | core density that makes up for those an ECP removed |

**Units**

| Quantity | 1 a.u. |
| :--- | :--- |
| Length | 1 bohr = 0.5292 Å |
| Energy | 1 hartree = 627.5 kcal/mol = 2625.5 kJ/mol |
| ρ | 6.748 e/Å³ |
| ∇²ρ | 24.10 e/Å⁵ |

Papers on X-ray diffraction often use e/Å³. Check the unit before you compare values.

## Where to go next

- [Six Wavefunction Analyses in Brief](WAVEFUNCTION_SUMMARY.md): what each analysis shows, on one short page
- [Reading a Wavefunction: Six Analyses](WAVEFUNCTION_ANALYSIS.md): formulas, examples and pitfalls of QTAIM, NCI, IGMH, ESP, ELF and Fukui functions, with the literature
- [Wavefunction Analysis guide](https://github.com/HiroYokoyama/moleditpy-plugins/wiki/Wavefunction-Analysis) (wiki): writing the file and using the plugins
- [How the Critical Points and Basins Are Calculated](AIM_CALCULATION.md): the method of the QTAIM Analyzer

The numbers and pictures of this page were calculated with the plugin from the sample files in the repository of the QTAIM Analyzer: benzene, cubane and water with RHF/6-31G(d), and the water dimer with RHF/6-311++G(d,p).
