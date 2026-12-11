# Superconductivity through Green's Functions

### From BCS Theory to Flat-Band Superconductivity in the Lieb Lattice

**Many-Particle Physics Group Project | NISER Bhubaneswar | 2026**

## Overview

This project investigates superconductivity using the Nambu–Gor'kov Green's function formalism and the Bogoliubov–de Gennes (BdG) framework. Starting with conventional single-band BCS superconductivity, we extend the analysis to multiband superconductivity in the Lieb lattice, exploring the role of flat bands, orbital-dependent pairing, Wannier localization and quantum geometry.

The project combines analytical theory with numerical simulations to connect microscopic pairing mechanisms with quasiparticle spectra and spectral properties.

## Topics Covered

### 1. Conventional BCS superconductivity

- Bogoliubov–de Gennes Hamiltonian and quasiparticle dispersion
- BCS coherence factors
- Normal and anomalous Green's functions
- Quasiparticle poles and momentum-resolved spectral functions
- Normal-state and superconducting density of states

### 2. Flat-band superconductivity

- Lieb lattice and flat-band formation
- Orbital-dependent superconducting pairing amplitudes
- Multiband BdG quasiparticle spectrum
- Wannier functions, localization and pair hopping
- Quantum metric and Wannier spread
- Influence of finite bandwidth on superconducting pairing

## Repository Contents

| File | Description |
| --- | --- |
| [Project_Report.pdf](Project_Report.pdf) | Detailed theoretical and numerical analysis of the project. |
| [Plots_and_References.pdf](Plots_and_References.pdf) | Collection of all 11 figures and relevant academic references. |
| [Plots_creator.py](Plots_creator.py) | Python source code used to generate the plots. |
| YouTube Link for Video Presentation | Link to the group project video presentation, provided in the repository. |

## Reproducing the Plots

Clone the repository:

```bash
git clone https://github.com/RoshanatNiser/MPP_Group_Project_Superconductivity.git
cd MPP_Group_Project_Superconductivity
```

Install the Python dependencies required by `Plots_creator.py`, then run:

```bash
python Plots_creator.py
```

The [plot-generation script](https://github.com/RoshanatNiser/MPP_Group_Project_Superconductivity/blob/main/Plots_creator.py) contains the numerical implementation used to produce the project figures.

## Key Physical Insights

- The superconducting pairing gap modifies the quasiparticle dispersion and density of states.
- Normal and anomalous Green's functions provide a unified description of single-particle propagation and superconducting pairing correlations.
- Flat bands provide a distinct regime for superconducting pairing in which the geometry of Bloch states becomes particularly relevant.
- Wannier localization and the quantum metric help characterize the spatial and geometric properties of flat-band states.
- Finite bandwidth can suppress pairing relative to the perfectly flat-band limit, as illustrated by the numerical results for the model considered here.

## Selected References

1. J. Bardeen, L. N. Cooper and J. R. Schrieffer, *Theory of Superconductivity*, Phys. Rev. **108**, 1175 (1957). [DOI](https://doi.org/10.1103/PhysRev.108.1175)
2. Y. Nambu, Phys. Rev. **117**, 648 (1960). [DOI](https://doi.org/10.1103/PhysRev.117.648)
3. S. Peotta and P. Törmä, *Superfluidity in Topologically Nontrivial Flat Bands*, Nat. Commun. **6**, 8944 (2015). [DOI](https://doi.org/10.1038/ncomms9944)
4. A. Julku et al., *Geometric Origin of Superfluidity in the Lieb-Lattice Flat Band*, Phys. Rev. Lett. **117**, 045303 (2016). [DOI](https://doi.org/10.1103/PhysRevLett.117.045303)
5. L. Liang et al., Phys. Rev. B **95**, 024515 (2017). [DOI](https://doi.org/10.1103/PhysRevB.95.024515)
6. N. Verma, T. Hazra and M. Randeria (2021). [arXiv:2103.08540](https://arxiv.org/abs/2103.08540)

The complete reference list is available in [Plots_and_References.pdf](Plots_and_References.pdf).

## Academic Context

This repository documents a group project undertaken as part of the Many-Particle Physics course at the National Institute of Science Education and Research (NISER), Bhubaneswar. It is intended for academic study and reproducibility of the numerical results.
