# Phonon Filters for Quantum Sensing and Qubits

Reproducible calculations and figures for

> **Theoretical Design of Phonon Filters for Quantum Sensing and Qubits**
> M. R. Krisshnamurthi, M. A. Hussien, S. Lubner, S. M. Griffin.

This repository computes the frequency-, angle-, and polarization-dependent
phonon transmittance of a Si / SiGe / Al (or Nb) layer stack, demonstrating how
a SiGe scattering layer acts as a sharp phonon filter that blocks pair-breaking
athermal phonons while passing thermal phonons. Every Python-generated figure in
the manuscript can be regenerated from the bundled inputs with one command.

## The physics, in brief

Two mechanisms are combined:

1. **Acoustic Mismatch Model (AMM)** — phonons are treated as plane waves that
   refract specularly at interfaces (Snell's law). The interface energy
   transmission is set by the acoustic-impedance contrast,
   `alpha = 1 - R` with `R = ((Z1 cos θ1 - Z2 cos θ2)/(Z1 cos θ1 + Z2 cos θ2))^2`
   (`Z = ρc`). This gives the angular and polarization dependence (Figs. 5, 6, S1).

2. **Tamura mass-difference scattering** — random mass substitution in the SiGe
   alloy scatters phonons at a rate `∝ ω² D(ω)`, yielding a frequency-dependent
   mean free path `Λ(ω)`. The scattering layer is then solved as a phonon
   radiative-transport problem (the phonon analogue of the radiative transfer
   equation) with the discrete-ordinates solver **PythonicDISORT** (D. J. X.
   Ho; `pip install PythonicDISORT`) to obtain the transmittance spectrum
   (Figs. 2, 3, 4, S6, S7, S8).

The cumulative transmittance is the product of the AMM (angular) and
scattering (spectral & angular) contributions.

## Installation

```bash
python -m venv venv && source venv/bin/activate
pip install -r requirements.txt
```

Requires Python 3.9+ and `PythonicDISORT` (the radiative-transport solver).

## Quick start

Regenerate every figure into `figures/`:

```bash
python generate_all_figures.py
```

or step through the annotated walkthrough:

```bash
jupyter notebook notebooks/reproduce_figures.ipynb
```

Programmatic use:

```python
import numpy as np
import phonon_filters as pf
from phonon_filters import dataio, scattering, transport, figures

# DFT density of states -> SiGe mean free path
nu_THz, _, dos = dataio.read_dos_average(dataio.default_dos_paths())
_, mfp = scattering.mass_difference_mfp_dft(nu_THz, dos)
nu_Hz, mfp_tr, _ = dataio.truncate_mfp(nu_THz * 1e12, mfp, dos)

# transmittance vs frequency for a few single-scattering albedos
sweep = transport.flux_albedo_sweep(mfp_tr, [0.001, 0.5, 0.99, 0.999999], L_um=1.0)
figures.figure4(nu_Hz / 1e9, sweep, [0.001, 0.5, 0.99, 0.999999])
```

## Paper figures

`python make_paper_figures.py [OUTDIR]` regenerates every data figure in the manuscript (vector PDFs plus PNG previews, default `figures/paper/`): main-text Figs. 3, 4 and 5 (file stems `fig2_transmittance`, `fig3_sensitivity`, `fig4_transmittance_albedo`, the code's original numbering) and SI Figs. S5, S7 and S9.

- DFT branch (Figs. 3-5, S9): `read_dos_average` divides each phase's per-unit-cell DOS by the atoms in its cell (`dataio.SIGE_DOS_FILES_AND_ATOMS`: 2 cubic, 4 hexagonal, 32 monoclinic) before averaging, so `V0*D` is the per-atom DOS of the Tamura rate. The script checks that each file integrates to 3 x its atom count before it runs. It also uses the three-phase-average SiGe sound velocities (`MATERIALS['SiGe_avg']`) in the Tamura mean free path and a 10 um SiGe layer for Figs. 3, 5 and S9.
- BvK branch (Figs. S5, S7): `scattering.alloy_lifetime` counts the sine-branch DOS once per acoustic polarization and uses the volume per atom, the same per-atom normalization, which reproduces Klemens' long-wavelength limit `1/tau = V_atom g omega^4 / (4 pi v^3)`. `per_atom=False` in `mfp_vs_composition`, `alloy_mfp_min_composition` and `alloy_transmittance_database` reproduces figures made before this correction (2/3 of the rate for two-atom cells, 1/3 for one-atom cells).
- The schematic insets of main-text Fig. 3 (layer stack, phonon direction, theta at the final interface) are added in the paper's PowerPoint figure deck on top of the data plot this script writes.

## Repository layout

```
phonon_filters/        importable package
  materials.py         acoustic property tables, alloy lists, elemental loader
  dataio.py            DOS file reading, element<->symbol maps, array truncation
  dispersion.py        Born--von Karman group velocity and density of states
  scattering.py        Tamura mass-difference lifetimes and mean free paths
  amm.py               acoustic-mismatch interface and multilayer transmission
  transport.py         DISORT radiative-transport sweeps
  thermal.py           Bose-Einstein occupation, DOS weighting, Debye integrand
  figures.py           one generator per manuscript figure
data/                  DFT DOS files (3 SiGe phases) + elemental properties JSON
notebooks/             reproduce_figures.ipynb (full walkthrough)
figures/               generated output
generate_all_figures.py  one-shot driver
```

## Figure map

| Figure | What it shows | Entry point |
|--------|---------------|-------------|
| 2a/2b  | Cumulative transmittance, Si/SiGe/Al (both directions) | `figures.figure2` |
| 3      | Sensitivity to model parameters | `figures.compute_sensitivity` + `figure3` |
| 4      | Transmittance vs frequency, albedo sweep | `transport.flux_albedo_sweep` + `figure4` |
| 5      | Single-interface transmission vs angle (Al stack) | `figures.figure5` |
| 6      | Single-interface transmission vs angle (Nb) | `figures.figure6` |
| S1     | Effective (angle-averaged) transmission | `figures.figureS1` |
| S4     | Alloy MFP vs composition | `figures.figureS4` |
| S5     | Debye specific-heat integrand | `figures.figureS5` |
| S6     | Transmittance survey over many alloys | `transport.alloy_transmittance_database` + `figureS6` |
| S7     | Component fluxes vs optical depth | `transport.flux_vs_thickness` + `figureS7` |
| S8     | Reflectance vs frequency, albedo sweep | `figures.figureS8` |

Figures 1, S2, S3, S9 are schematics / DFT band structures / crystal structures
and are not generated by this code.

## Inputs

The only primary inputs are the three DFT phonon density-of-states files in
`data/` (the cubic, hexagonal and monoclinic SiGe phases), which are read and averaged
onto a common grid. The elemental property table (`data/elemental_properties.json`)
supplies atomic masses, densities, sound velocities, and atoms per primitive
cell for the Born--von Karman dispersion. Everything else (mean free paths,
optical depths, transmittance grids) is computed.


## References
The physics models are cited inline in each module's docstring. Consolidated:

| Model (module) | Reference | DOI |
|---|---|---|
| Acoustic mismatch, α = 1 − R (`amm.py`) | Little, *Can. J. Phys.* **37**, 334 (1959); Swartz & Pohl, *Rev. Mod. Phys.* **61**, 605 (1989) | [p59-037](https://doi.org/10.1139/p59-037), [RMP61.605](https://doi.org/10.1103/RevModPhys.61.605) |
| Tamura mass-difference scattering (`scattering.py`) | Tamura, *Phys. Rev. B* **27**, 858 (1983); Klemens, *Proc. Phys. Soc. A* **68**, 1113 (1955) | [PRB27.858](https://doi.org/10.1103/PhysRevB.27.858), [Klemens](https://doi.org/10.1088/0370-1298/68/12/303) |
| Phonon radiative transport / EPRT (`transport.py`) | Majumdar, *J. Heat Transfer* **115**, 7 (1993); Prasher, *Appl. Phys. Lett.* **83**, 48 (2003) | [JHT115.7](https://doi.org/10.1115/1.2910673), [APL83.48](https://doi.org/10.1063/1.1590421) |
| Discrete-ordinates solver (`transport.py`) | Ho, PythonicDISORT, *J. Open Source Softw.* **9**(103), 6442 (2024) | [JOSS.06442](https://doi.org/10.21105/joss.06442) |
| Henyey–Greenstein phase function (`transport.py`) | Henyey & Greenstein, *Astrophys. J.* **93**, 70 (1941) | [ApJ93.70](https://doi.org/10.1086/144246) |
| Born–von Kármán dispersion / DOS (`dispersion.py`) | Born–von Kármán lattice dynamics (`dispersion.py`) | C. Kittel, *Introduction to Solid State Physics*, 8th ed. (2004) |
| Bose–Einstein / Debye (`thermal.py`) | Ashcroft & Mermin, *Solid State Physics* (1976); Chen, *Nanoscale Energy Transport and Conversion* (2005) | — (textbooks) |
