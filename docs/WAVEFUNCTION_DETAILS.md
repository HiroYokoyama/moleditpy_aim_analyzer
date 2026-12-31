# Reading a Wavefunction: Details

[日本語](WAVEFUNCTION_DETAILS_JP.md)

One `.wfn` or `.wfx` file holds the occupied orbitals of a calculation, and with them the electron
density. Six MoleditPy plugins read it, each to answer another question. This page explains what
they show and how to read it, with examples and pitfalls. If *ρ*, ∇²*ρ* or BCP are new to you, start with
[Wavefunction Analysis from the Beginning](WAVEFUNCTION_BASICS.md). For a short version, see
[Reading a Wavefunction: Six Analyses](WAVEFUNCTION_ANALYSIS.md). For the choice of a plugin, writing the file and the settings, see
the [Wavefunction Analysis guide](https://github.com/HiroYokoyama/moleditpy-plugins/wiki/Wavefunction-Analysis) in the wiki.

| Question | Quantity | Plugin (download) |
| :--- | :--- | :--- |
| Which atoms are bonded, and how? | Critical points of *ρ* | [QTAIM Analyzer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=QTAIM%20Analyzer) |
| Where are weak interactions? | Reduced density gradient (RDG) | [NCI Analyzer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=NCI%20Analyzer) |
| Where do two parts of the system interact? | *δg*<sub>inter</sub> | [IGMH Analyzer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=IGMH%20Analyzer) |
| Where does a charge or a polar group go? | Electrostatic potential (ESP) | [ESP Analyzer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=ESP%20Analyzer) |
| Where are the bonds, lone pairs and shells? | Electron localization function (ELF) | [ELF Analyzer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=ELF%20Analyzer) |
| Which atom reacts? | Fukui functions, dual descriptor | [Fukui Function Analyzer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=Fukui%20Function%20Analyzer) |

The links in the last column open the plugin in the Plugin Explorer, which has the button for the download of the current version. The [Plugin Installer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=Plugin%20Installer) installs and updates plugins inside MoleditPy.

Values are in atomic units unless another unit is given. The numbers below come from the sample
files of the plugins.

## Contents

- [1. QTAIM: bonds from the topology of the density](#1-qtaim-bonds-from-the-topology-of-the-density)
- [2. NCI: weak interactions in the whole system](#2-nci-weak-interactions-in-the-whole-system)
- [3. IGMH: interactions between chosen fragments](#3-igmh-interactions-between-chosen-fragments)
- [4. ESP: what an approaching molecule feels](#4-esp-what-an-approaching-molecule-feels)
- [5. ELF: where electrons are localized](#5-elf-where-electrons-are-localized)
- [6. Fukui functions: where a molecule reacts](#6-fukui-functions-where-a-molecule-reacts)
- [7. Using them together](#7-using-them-together)
- [Repositories](#repositories)
- [References](#references)

## 1. QTAIM: bonds from the topology of the density

![Cubane: critical points and bond paths](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_qtaim_analyzer/main/img/qtaim_analyzer.png)

Figure 1. Cubane: 20 bond (green), 6 ring (red) and 1 cage (blue) critical point.

QTAIM treats *ρ* as a landscape and looks for its mountain passes, the bond critical points (BCP) [1]. If a ridge connects two atoms, there is a bond path between them (see [section 3 of the basics](WAVEFUNCTION_BASICS.md#3-critical-points-bcp-rcp-ccp)).

### Reading the kind of bond

Combine several values at the BCP:

| | Shared (covalent) | Closed-shell (ionic, hydrogen bond, van der Waals) |
| :--- | :--- | :--- |
| *ρ* | large | small |
| ∇²*ρ* | usually negative | positive |
| *H* | negative | about zero or positive |
| \|*V*\|/*G* | above 2 | below 1 |

The limits follow from the local virial theorem: *H* is negative if \|*V*\|/*G* is above 1, and ∇²*ρ* if it is above 2. In between lies the transition from closed-shell to shared interactions [8], for example strong hydrogen bonds and many metal–ligand bonds.

### Examples

Values at BCPs, calculated from the sample files:

| Bond | *ρ* | ∇²*ρ* | *H* | \|*V*\|/*G* | *ε* |
| :--- | ---: | ---: | ---: | ---: | ---: |
| O–H (acceptor of the water dimer) | 0.370 | −2.70 | −0.742 | 12.3 | 0.02 |
| C–C (benzene) | 0.320 | −0.97 | −0.336 | 4.6 | 0.23 |
| C–H (benzene) | 0.281 | −1.02 | −0.287 | 10.0 | 0.02 |
| C–C (cubane) | 0.241 | −0.59 | −0.199 | 4.9 | 0.01 |
| N···H (one of the adenine–thymine pairs) | 0.042 | +0.106 | −0.001 | 1.03 | 0.04 |
| O···H (water dimer) | 0.022 | +0.096 | +0.003 | 0.84 | 0.02 |
| N···N (between stacked bases) | 0.005 | +0.015 | +0.0003 | 0.90 | 0.83 |

- C–C has a larger *ρ* in benzene (1.40 Å) than in cubane (1.57 Å). Among bonds of the same kind, *ρ* goes well with strength and length.
- *ε* is 0.23 for C–C in benzene. Because of the π electrons, the cross-section of the density extends at right angles to the ring.
- \|*V*\|/*G* of N···H in the base pair is just above 1. This hydrogen bond is stronger than that of the water dimer.
- *ρ* between the stacked bases is less than a quarter of that in the hydrogen bonds.

### Charges and shared electrons

Integration over the atomic basins gives charges, and the delocalization index (DI) the electrons that two atoms share: about 1 for a nonpolar single bond, less if the bond is polar.

| Molecule | Charges | DI |
| :--- | :--- | :--- |
| Water | O −1.17, H +0.58 | O–H 0.67 |
| Hydrogen chloride | Cl −0.31, H +0.31 | H–Cl 0.97 |
| Benzene | C −0.02, H +0.02 | C–C 1.40, C–H 0.96, C and C in para position 0.10 |

In benzene, the DI of carbon atoms in para position (0.10) is larger than in meta position (0.07). Atoms that are not bonded directly share electrons too, which is used in discussions of aromaticity.

### Pitfalls

- Strongly polar bonds can have a positive ∇²*ρ* although they are covalent. Do not decide from one value.
- A bond path shows a line of high density. It does not by itself prove a stabilizing interaction.
- BCPs of weak contacts can appear or vanish with small changes of the geometry or the level of theory. A very large *ε* is often a sign that a BCP is about to vanish.
- QTAIM charges tend to be larger than, for example, Mulliken charges. Charges of different methods cannot be compared.

How the plugin calculates all this is described in [How the Critical Points and Basins Are Calculated](AIM_CALCULATION.md).

## 2. NCI: weak interactions in the whole system

![NCI surfaces of two stacked adenine–thymine pairs](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_nci_analyzer/main/img/nci_3d.png)

Figure 2. Two stacked adenine–thymine pairs: hydrogen bonds blue, stacking green, centers of rings red.

NCI draws the regions of small RDG as isosurfaces [2]:

> RDG = \|∇*ρ*\| / [2 (3π²)<sup>1/3</sup> *ρ*<sup>4/3</sup>]

The RDG becomes small between interacting atoms, in covalent bonds as well as in weak contacts. In weak contacts the density is low, so a density cutoff (0.05) leaves only these.

### Reading the colors

The color is *ρ* with the sign of *λ*₂, the second eigenvalue of the Hessian:

| Color | sign(*λ*₂)*ρ* | Meaning |
| :--- | :--- | :--- |
| Blue | clearly negative | strong attraction, such as a hydrogen bond |
| Green | near zero | van der Waals contact, stacking |
| Red | clearly positive | steric repulsion, center of a ring |

### Reading the scatter plot

![NCI scatter plot of two stacked adenine–thymine pairs](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_nci_analyzer/main/img/nci_scatter.png)

Figure 3. The same system: sign(*λ*₂)*ρ* on the horizontal and RDG on the vertical axis. Each dot is a point of the grid.

An interaction appears as a spike that reaches down to a small RDG. Its tip belongs to a critical point, so its horizontal position is the *ρ* of QTAIM. The main spikes of this system:

| Position of the spike | Belongs to |
| :--- | :--- |
| −0.047 and −0.042 | N–H···N hydrogen bonds (two pairs) |
| −0.027 and −0.026 | N–H···O hydrogen bonds (two pairs) |
| −0.007 to +0.006 | stacking between the base pairs |
| +0.019 and +0.025 | centers of the six-membered rings |

### Settings

The defaults are a spacing of 0.20 bohr, RDG 0.50, a density cutoff of 0.05 and a color range from −0.035 to +0.020. This range is not symmetric, so zero lies slightly on the red side of green.

- A lower cutoff removes the surfaces of highest density first. *ρ* of a strong hydrogen bond is close to 0.05, so a cutoff that is too low removes it too.
- Small rings can lie above the cutoff and stay invisible. The center of a four-membered ring of cubane has 0.080 and is not shown, whereas the center of the cage (0.029) is.

### Pitfalls

- Colors depend on the chosen range, so compare pictures only with the same range.
- sign(*λ*₂)*ρ* is positive at the center of every ring. A red surface there does not mean unusual strain.
- The size of a surface is not the strength of the interaction. Hydrogen bonds usually have small surfaces and stacking large ones.

## 3. IGMH: interactions between chosen fragments

![IGMH surfaces of two stacked adenine–thymine pairs](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_igmh_analyzer/main/img/igmh_3d.png)

Figure 4. The same system with four molecules as fragments: only the interactions between them remain.

NCI also shows surfaces within a molecule, such as those of rings. IGMH first divides the system into parts (fragments) and then extracts only what happens between them [3].

In the region between two parts, their density gradients point in opposite directions and cancel when added. The amount that cancels is *δg* (delta g):

> *δg*<sub>inter</sub> = Σ<sub>*A*</sub> \|∇*ρ*<sub>*A*</sub>\| − \|∇*ρ*\|

∇*ρ*<sub>*A*</sub> is the sum of the density gradients of the atoms in fragment *A*. That of an atom is defined as *w*∇*ρ* − *ρ*∇*w*, with its weight *w* in the Hirshfeld partition [10]. This is not the gradient of the weighted density *wρ*, but a form chosen because it shows interactions better. *δg*<sub>inter</sub> is large where atoms of different fragments interact, *δg*<sub>intra</sub> where atoms of the same fragment do. Their sum is *δg*<sub>total</sub>. The colors mean the same as for NCI.

### Choosing the fragments

Divide the system so that the interaction in question lies between fragments. The plugin separates molecules that are not bonded to each other. For the sample, the choice decides what is seen:

| Fragments | What is shown | Largest *δg*<sub>inter</sub> (spacing 0.20 bohr) |
| :--- | :--- | ---: |
| Four molecules (`1-18; 19-36; 37-54; 55-72`) | hydrogen bonds and stacking | 0.082 |
| Two base pairs (`1-36; 37-72`) | stacking only | 0.012 |

### Reading the contributions of the atoms

The table lists the share of each atom in the integral of *δg*<sub>inter</sub>. For the water dimer:

| Atom | Share |
| :--- | ---: |
| H in the hydrogen bond | 35 % |
| O of the acceptor | 34 % |
| O of the donor | 12 % |
| H of the acceptor (two) | 8 % each |
| Other H of the donor | 3 % |

The two atoms H and O of the hydrogen bond make up about 70 %. For the stacking of the base pairs no atom has more than 4 %: many atoms contribute a little each, over a wide area.

### Settings

The defaults are a spacing of 0.20 bohr and *δg* 0.005.

### Pitfalls

- *δg* measures how far the density gradients of the parts cancel each other. It is not an energy, and the shares of the atoms are not a division of an energy.
- Atoms that are in no fragment contribute nothing.
- If the division cuts a covalent bond, that bond appears as a large *δg*<sub>inter</sub>.

## 4. ESP: what an approaching molecule feels

![ESP on the density surface of benzene](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_esp_analyzer/main/img/esp_3d.png)

Figure 5. Benzene, *ρ* = 0.001: negative above the ring (−20.6 kcal/mol), positive at the hydrogen atoms (+14.6 kcal/mol).

The electrostatic potential is the energy of a positive unit charge at a point, with the molecule kept as it is.

> *V*(***r***) = Σ<sub>*A*</sub> *Z*<sub>*A*</sub> / \|***r*** − ***R***<sub>*A*</sub>\| − ∫ *ρ*(***r***′) / \|***r*** − ***r***′\| d***r***′

The potential is usually shown on the surface *ρ* = 0.001 a.u. [4]. This is roughly the surface of the molecule drawn with van der Waals radii.

### Reading the extrema

- Minima (*V*<sub>min</sub>) lie at lone pairs and π systems. They attract cations and hydrogen-bond donors.
- Maxima (*V*<sub>max</sub>) lie at acidic hydrogen atoms and at σ-holes, for example at the end of a C–I bond. A σ-hole is a place poor in electrons on a halogen atom, opposite to its bond. It is the main explanation of halogen bonds.

Values of the samples (kcal/mol, *ρ* = 0.001):

| Molecule | *V*<sub>min</sub> | *V*<sub>max</sub> |
| :--- | :--- | :--- |
| Water (RHF/6-31G(d)) | −41.9 (lone-pair side of O) | +49.7 (H) |
| Benzene (RHF/6-31G(d)) | −20.6 (above and below the ring) | +14.6 (H) |
| Caffeine (B3LYP-D3/def2-SVP) | −37.7 and −34.0 (two C=O), −30.4 (N of the imidazole ring) | +31.5 (C–H of the imidazole ring) |

### Surface statistics

These numbers sum up the whole surface. They are used to correlate properties such as solubility or boiling point [9].

| Value | Meaning | Water | Benzene |
| :--- | :--- | ---: | ---: |
| *V̄*<sub>S</sub>⁺, *V̄*<sub>S</sub>⁻ | averages of the positive and of the negative part (kcal/mol) | +27.5, −24.6 | +8.1, −10.4 |
| *Π* | average deviation from the mean; how strongly charge is separated (kcal/mol) | 26.0 | 9.2 |
| *σ*²<sub>tot</sub> | sum of the variances of the two parts; large if there are strong extrema ((kcal/mol)²) | 352 | 53 |
| *ν* | balance of the two parts; at most 0.25, when both are equally strong | 0.245 | 0.205 |

Benzene has no dipole moment, but its *Π* is not zero. Unlike the dipole moment, *Π* describes the separation of charge within the molecule.

### Pitfalls

- Check which end of the color scale is negative. The default here is red for negative; some programs do the opposite.
- For ions the whole surface can have one sign. Then only the differences on it are informative.
- The extrema depend on the isovalue of *ρ*. Compare them on the same surface and at the same level of theory.
- The electrons move when a partner approaches (polarization). The ESP does not include this; it is an estimate of the electrostatic part.

## 5. ELF: where electrons are localized

![ELF isosurface of benzene](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_elf_analyzer/main/img/elf_3d.png)

Figure 6. Benzene, ELF = 0.80: C–H bonds outside, C–C bonds in the ring.

![ELF in the plane of benzene](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_elf_analyzer/main/img/elf_2d.png)

Figure 7. The same function on the plane of the ring.

In *ρ* itself, lone pairs and the electron pairs of bonds do not form distinct hills. The ELF puts a number to this idea: the less likely another electron of the same spin is found close to an electron, the better the pair is localized [5].

> ELF = 1 / [1 + (*D* / *D*₀)²]
>
> *D* = ½ Σ<sub>*i*</sub> *n*<sub>*i*</sub> \|∇*φ*<sub>*i*</sub>\|² − \|∇*ρ*\|² / (8*ρ*)
>
> *D*₀ = (3/10) (3π²)<sup>2/3</sup> *ρ*<sup>5/3</sup>

*D* is the part of the kinetic energy that is due to the Pauli principle. It is small where there is only one pair of electrons. *D*₀ is its value in a uniform electron gas of the same density, which serves as the reference. These formulas hold for closed shells; for open shells the two spins are treated separately.

### Reading the values

The ELF lies between 0 and 1.

| ELF | Meaning |
| :--- | :--- |
| Near 1 | well localized pair: core, bond or lone pair |
| 0.5 | as in a uniform electron gas |
| Low | border between shells or regions |

### Examples

| Place | ELF | *ρ* |
| :--- | ---: | ---: |
| Middle of a C–C bond of benzene | 0.96 | 0.320 |
| Lone pairs of O in water (two places, 0.60 Å from O) | 0.93 | 0.312 |
| Around H in water and benzene | 1.00 | 0.3–0.4 |
| Center of the benzene ring | 0.02 | 0.020 |

It is 1.00 around hydrogen because the only pair there is that of the X–H bond. Between heavier atoms, the bond has a maximum of its own.

### Choosing the isovalue

The default is 0.80. As the isovalue rises, connected surfaces separate one after another, and the value at which they do tells how closely the regions are connected.

### Pitfalls

- The ELF tells how localized electrons are, not how many there are. A higher ELF does not mean a stronger bond.
- Far from the atoms it can be close to 1 although there is almost no density. Such separate shells have no chemical meaning, and the 3D view leaves them out.
- Atoms with an effective core potential (ECP) do not show the maxima of the core electrons that it replaces.

## 6. Fukui functions: where a molecule reacts

![Dual descriptor of formaldehyde](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_fukui_analyzer/main/img/fukui_3d.png)

Figure 8. Formaldehyde, dual descriptor Δ*f* = ±0.005: positive blue, negative red.

A Fukui function tells how the density changes with the number of electrons at a fixed geometry [6]. It is defined as a derivative; the plugin uses the usual approximation, the difference for one whole electron. This needs the files of two or three states. *N* is the number of electrons of the molecule itself.

| Function | Difference | Large where the molecule is attacked by |
| :--- | :--- | :--- |
| *f*⁺ | *ρ*(*N*+1) − *ρ*(*N*) | a nucleophile (it accepts electrons here) |
| *f*⁻ | *ρ*(*N*) − *ρ*(*N*−1) | an electrophile (it gives electrons here) |
| *f*⁰ | (*f*⁺ + *f*⁻)/2 | a radical |
| Δ*f* | *f*⁺ − *f*⁻ | positive: a nucleophile, negative: an electrophile [7] |

Roughly, *f*⁺ resembles the LUMO and *f*⁻ the HOMO. Unlike a single orbital, they include the change of the other orbitals when an electron is added or removed.

### Values of the atoms

Integration over atoms (Becke partition [11]) gives a number for each. *f*⁺, *f*⁻ and *f*⁰ add up to 1 over all atoms, and Δ*f* to 0. For formaldehyde (B3LYP/6-31+G(d)):

| Atom | *f*⁺ | *f*⁻ | *f*⁰ | Δ*f* |
| :--- | ---: | ---: | ---: | ---: |
| C | 0.41 | 0.18 | 0.30 | +0.24 |
| O | 0.28 | 0.47 | 0.37 | −0.19 |
| H (each) | 0.16 | 0.18 | 0.17 | −0.02 |

Nucleophiles add to the carbon atom, where *f*⁺ and Δ*f* are largest. Electrophiles such as H⁺ bind to the oxygen atom, where *f*⁻ is largest and Δ*f* negative.

### Preparing the calculations

All three use the same geometry, that of the molecule itself, the same method and the same basis set. Diffuse functions are advisable for the anion.

### Pitfalls

- Compare atoms within one molecule. Fukui functions alone do not tell which of two molecules is more reactive.
- These values describe the first step of a reaction that the frontier density controls. Charges, steric hindrance and solvent are not included.
- In large molecules the values are spread over many atoms and become small. Look at the order, not at the absolute values.
- If the HOMO or LUMO is degenerate, as in benzene, the result depends on which of the orbitals gains or loses the electron, and the symmetry can be lost.

## 7. Using them together

- Hydrogen bond or stacking: NCI or IGMH shows where it is; QTAIM gives *ρ* at the bond critical point as a number to compare.
- Halogen bond: ESP shows the σ-hole of the free molecule, IGMH or NCI the contact in the complex.
- Unusual bond: QTAIM for *ρ*, ∇²*ρ* and the delocalization index, ELF for the position of the electron pair.
- Reactivity: ESP for approach at long range, Fukui functions for the orbital-controlled part.

None of these quantities is an energy. For the strength of an interaction, calculate the interaction energy too.

## Repositories

The source code, sample files and comparisons with Multiwfn are in the repositories. Problems can be reported there as issues.

- [QTAIM Analyzer](https://github.com/HiroYokoyama/moleditpy_qtaim_analyzer)
- [NCI Analyzer](https://github.com/HiroYokoyama/moleditpy_nci_analyzer)
- [IGMH Analyzer](https://github.com/HiroYokoyama/moleditpy_igmh_analyzer)
- [ESP Analyzer](https://github.com/HiroYokoyama/moleditpy_esp_analyzer)
- [ELF Analyzer](https://github.com/HiroYokoyama/moleditpy_elf_analyzer)
- [Fukui Function Analyzer](https://github.com/HiroYokoyama/moleditpy_fukui_analyzer)
- [WFN/WFX Opener](https://github.com/HiroYokoyama/moleditpy_wfn_opener)

## References

1. R. F. W. Bader, *Chem. Rev.* **1991**, 91, 893. [doi:10.1021/cr00005a013](https://doi.org/10.1021/cr00005a013)
2. E. R. Johnson, S. Keinan, P. Mori-Sánchez, J. Contreras-García, A. J. Cohen, W. Yang, *J. Am. Chem. Soc.* **2010**, 132, 6498. [doi:10.1021/ja100936w](https://doi.org/10.1021/ja100936w)
3. T. Lu, Q. Chen, *J. Comput. Chem.* **2022**, 43, 539. [doi:10.1002/jcc.26812](https://doi.org/10.1002/jcc.26812)
4. J. S. Murray, P. Politzer, *WIREs Comput. Mol. Sci.* **2011**, 1, 153. [doi:10.1002/wcms.19](https://doi.org/10.1002/wcms.19)
5. A. D. Becke, K. E. Edgecombe, *J. Chem. Phys.* **1990**, 92, 5397. [doi:10.1063/1.458517](https://doi.org/10.1063/1.458517)
6. R. G. Parr, W. Yang, *J. Am. Chem. Soc.* **1984**, 106, 4049. [doi:10.1021/ja00326a036](https://doi.org/10.1021/ja00326a036)
7. C. Morell, A. Grand, A. Toro-Labbé, *J. Phys. Chem. A* **2005**, 109, 205. [doi:10.1021/jp046577a](https://doi.org/10.1021/jp046577a)
8. E. Espinosa, I. Alkorta, J. Elguero, E. Molins, *J. Chem. Phys.* **2002**, 117, 5529. [doi:10.1063/1.1501133](https://doi.org/10.1063/1.1501133)
9. J. S. Murray, K. E. Riley, T. Brinck, *Crystals* **2024**, 14, 995. [doi:10.3390/cryst14110995](https://doi.org/10.3390/cryst14110995)
10. F. L. Hirshfeld, *Theor. Chim. Acta* **1977**, 44, 129. [doi:10.1007/BF00549096](https://doi.org/10.1007/BF00549096)
11. A. D. Becke, *J. Chem. Phys.* **1988**, 88, 2547. [doi:10.1063/1.454033](https://doi.org/10.1063/1.454033)
