# Reading a Wavefunction: Six Analyses

[日本語](WAVEFUNCTION_ANALYSIS_JP.md)

One `.wfn` or `.wfx` file holds the occupied orbitals of a calculation, and with them the electron
density. Six MoleditPy plugins read it, each to answer another question. This page explains what
they show and how to read it. For the choice of a plugin, writing the file and the settings, see
the [Wavefunction Analysis guide](https://github.com/HiroYokoyama/moleditpy-plugins/wiki/Wavefunction-Analysis) in the wiki.

| Question | Quantity | Plugin | Download |
| :--- | :--- | :--- | :--- |
| Which atoms are bonded, and how? | Critical points of ρ | QTAIM Analyzer | [Download](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=QTAIM%20Analyzer) |
| Where are weak interactions? | Reduced density gradient (RDG) | NCI Analyzer | [Download](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=NCI%20Analyzer) |
| Where do two parts of the system interact? | δg_inter | IGMH Analyzer | [Download](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=IGMH%20Analyzer) |
| Where does a charge or a polar group go? | Electrostatic potential (ESP) | ESP Analyzer | [Download](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=ESP%20Analyzer) |
| Where are the bonds, lone pairs and shells? | Electron localization function (ELF) | ELF Analyzer | [Download](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=ELF%20Analyzer) |
| Which atom reacts? | Fukui functions, dual descriptor | Fukui Function Analyzer | [Download](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=Fukui%20Function%20Analyzer) |

The links in the last column open the plugin in the Plugin Explorer, which has the button for the download of the current version. The [Plugin Installer](https://hiroyokoyama.github.io/moleditpy-plugins/explorer/?n=Plugin%20Installer) installs and updates plugins inside MoleditPy.

Values are in atomic units unless another unit is given. The numbers below come from the sample
files of the plugins.

## 1. QTAIM: bonds from the topology of the density

![Cubane: critical points and bond paths](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_qtaim_analyzer/main/img/qtaim_analyzer.png)

*Cubane: 20 bond (green), 6 ring (red) and 1 cage (blue) critical point.*

Critical points are the places where the gradient of ρ vanishes [1]. A bond critical point lies on
the path that joins two bonded atoms, a ring critical point inside a ring, a cage critical point
inside a cage. The values at the bond critical point tell the kind of bond:

| | Shared (covalent) | Closed-shell (ionic, hydrogen bond, van der Waals) |
| :--- | :--- | :--- |
| ρ | large | small |
| ∇²ρ | usually negative | positive |
| H | negative | about zero or positive |
| \|V\|/G | above 2 | below 1 |
| O–H in the water dimer | ρ = 0.374, ∇²ρ = −2.69, \|V\|/G = 11.5 | |
| O···H in the water dimer | | ρ = 0.022, ∇²ρ = +0.096, \|V\|/G = 0.84 |

The limits follow from the local virial theorem: H is negative if \|V\|/G is above 1, and ∇²ρ if it is
above 2. In between lies the transition from closed-shell to shared interactions [8], for example strong
hydrogen bonds and many metal–ligand bonds. Strongly polar bonds can have a positive ∇²ρ, so read several values together.
A bond path shows a line of high density. It does not by itself prove a stabilizing interaction.

Integration over the atomic basins gives charges, and the delocalization index the electrons that
two atoms share: about 1 for a nonpolar single bond, less if the bond is polar. How the plugin
calculates all this is described in [How the Critical Points and Basins Are Calculated](AIM_CALCULATION.md).

## 2. NCI: weak interactions in the whole system

![NCI surfaces of two stacked adenine–thymine pairs](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_nci_analyzer/main/img/nci_3d.png)

*Two stacked adenine–thymine pairs: hydrogen bonds blue, stacking green, strain inside the rings red.*

The reduced density gradient becomes small between interacting atoms, in covalent bonds as well as in weak
contacts [2]. In weak contacts the density is low, so a density cutoff (0.05) leaves only these. The surfaces show them, and the color is ρ with the sign of λ₂, the second
eigenvalue of the Hessian:

| Color | sign(λ₂)ρ | Meaning |
| :--- | :--- | :--- |
| Blue | clearly negative | strong attraction, such as a hydrogen bond |
| Green | near zero | van der Waals contact, stacking |
| Red | clearly positive | steric repulsion, center of a ring |

In the scatter plot, each interaction is a spike that reaches down to a small RDG. The position of the
spike on the horizontal axis indicates its strength. Colors depend on the chosen range, so compare
pictures only with the same range.

## 3. IGMH: interactions between chosen fragments

![IGMH surfaces of two stacked adenine–thymine pairs](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_igmh_analyzer/main/img/igmh_3d.png)

*The same system with four molecules as fragments: only the interactions between them remain.*

IGMH compares the density gradient of the system with that of its parts, taken from a Hirshfeld
partition [3]. δg_inter is large where atoms of different fragments interact, δg_intra where atoms of
the same fragment do. Unlike NCI, it separates the two, so contacts within a molecule do not clutter the
picture. The colors mean the same as for NCI. The table lists how much each atom contributes.

δg measures how far the density gradients of the parts cancel each other. It is not an energy.

## 4. ESP: what an approaching molecule feels

![ESP on the density surface of benzene](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_esp_analyzer/main/img/esp_3d.png)

*Benzene, ρ = 0.001: negative above the ring (−20.6 kcal/mol), positive at the hydrogen atoms (+14.6 kcal/mol).*

The electrostatic potential is the energy of a positive unit charge at a point, with the molecule
kept as it is. It is usually shown on the surface ρ = 0.001 a.u. [4].

- **Minima (V_min)** lie at lone pairs and π systems. They attract cations and hydrogen-bond donors.
- **Maxima (V_max)** lie at acidic hydrogen atoms and at σ-holes, for example at the end of a C–I bond.
- The table gives the area and the averages and variances of the positive and negative parts, which are used to
  correlate properties such as solubility or boiling point [9].

For ions the whole surface can have one sign. Then only the differences on it are informative. Check which end of the
color scale is negative before comparing with a picture from elsewhere: the default here is red for negative.

## 5. ELF: where electrons are localized

![ELF isosurface of benzene](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_elf_analyzer/main/img/elf_3d.png)

*Benzene, ELF = 0.80: C–H bonds outside, C–C bonds in the ring.*

![ELF in the plane of benzene](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_elf_analyzer/main/img/elf_2d.png)

*The same function on the plane of the ring.*

The ELF lies between 0 and 1 [5]. Near 1, an electron pair is well localized: a core, a bond or a lone pair.
0.5 is the value of a uniform electron gas. Low values separate the shells and the regions.

The ELF tells how localized electrons are, not how many there are. Far from the atoms it can be close to 1
although there is almost no density. Such separate shells have no chemical meaning, and the 3D view leaves them out.

## 6. Fukui functions: where a molecule reacts

![Dual descriptor of formaldehyde](https://raw.githubusercontent.com/HiroYokoyama/moleditpy_fukui_analyzer/main/img/fukui_3d.png)

*Formaldehyde, dual descriptor Δf = ±0.005: positive blue, negative red.*

A Fukui function tells how the density changes with the number of electrons at a fixed geometry [6]. It is
defined as a derivative; the plugin uses the usual approximation, the difference for one whole electron. This
needs the files of two or three states.

| Function | Difference | Large where the molecule is attacked by |
| :--- | :--- | :--- |
| f⁺ | ρ(N+1) − ρ(N) | a nucleophile |
| f⁻ | ρ(N) − ρ(N−1) | an electrophile |
| f⁰ | (f⁺ + f⁻)/2 | a radical |
| Δf | f⁺ − f⁻ | positive: a nucleophile, negative: an electrophile [7] |

For formaldehyde the atomic values are f⁺ = 0.41 and Δf = +0.24 at C, and f⁻ = 0.47 and Δf = −0.19 at O:
nucleophiles add to the carbon atom, and electrophiles such as H⁺ bind to the oxygen atom.

These values describe the first step of a reaction that the frontier density controls. Charges, steric hindrance
and solvent are not included.

## 7. Using them together

- **Hydrogen bond or stacking:** NCI or IGMH shows where it is; QTAIM gives ρ at the bond critical point as a number to compare.
- **Halogen bond:** ESP shows the σ-hole of the free molecule, IGMH or NCI the contact in the complex.
- **Unusual bond:** QTAIM for ρ, ∇²ρ and the delocalization index, ELF for the position of the electron pair.
- **Reactivity:** ESP for approach at long range, Fukui functions for the orbital-controlled part.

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
