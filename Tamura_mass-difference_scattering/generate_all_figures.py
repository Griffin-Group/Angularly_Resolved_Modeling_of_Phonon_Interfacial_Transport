#!/usr/bin/env python
"""
Regenerate every manuscript figure from scratch.

Runs the full pipeline:
  DFT DOS  ->  mass-difference MFP  ->  DISORT transport  +  AMM interfaces
  ->  Figs 2, 3, 4, 5, 6, S1, S4, S5, S6, S7, S8.

Outputs are written to ``figures/``. This script mirrors, in plain-script form,
the walkthrough in ``notebooks/reproduce_figures.ipynb``.

Usage:
    python generate_all_figures.py
"""

import os
os.environ.setdefault("MPLBACKEND", "Agg")

import numpy as np

import phonon_filters as pf
from phonon_filters import dataio, scattering, transport, figures

OUT = "figures"


def main():
    print("Loading DFT density of states and computing SiGe mean free path ...")
    nu_THz, _, dos = dataio.read_dos_average(dataio.default_dos_paths(), num_points=110)
    vL, vT = pf.MATERIALS["SiGe_avg"]["cL"], pf.MATERIALS["SiGe_avg"]["cT"]
    _, mfp = scattering.mass_difference_mfp_dft(nu_THz, dos, v_La=vL, v_Ta=vT)
    nu_tr_Hz, mfp_tr, _ = dataio.truncate_mfp(nu_THz * 1e12, mfp, dos)
    nu_GHz = nu_tr_Hz / 1e9
    elemental = pf.load_elemental_properties()

    # Paper settings: SiGe layer 10 um thick, single-scattering albedo 0.5,
    # SiGe sound velocities and density = averaged phases of SI Table S1.
    L_BASE_UM = 10.0
    SSA = 0.5

    # ---- Fig. 3: cumulative transmittance (both stack directions) ----
    print("Fig 3: cumulative transmittance (Si/SiGe/Al) ...")
    mu0_array = np.linspace(0.01, 1.0, 21)
    scat_matrix = transport.transmittance_matrix(mfp_tr, mu0_array, L_um=L_BASE_UM, ssa=SSA)
    figures.figure2(["Si", "SiGe_avg", "Al"], nu_GHz, mu0_array, scat_matrix,
                    pf.MATERIALS, shade_high_freq=True, outdir=OUT)
    figures.figure2(["Al", "SiGe_avg", "Si"], nu_GHz, mu0_array, scat_matrix,
                    pf.MATERIALS, elemental_data=elemental, temp_overlay=True, outdir=OUT)

    # ---- Fig. 4: parameter sensitivity (base case 10 um; thickness 1, 10, 100 um) ----
    print("Fig 4: transmittance sensitivity ...")
    base_params = {"m_Si": 28.08 * 1.66e-27, "m_Ge": 72.63 * 1.66e-27, "V0": 48e-30,
                   "v_La": vL, "v_Ta": vT, "n_aly": 2, "DoS": dos}
    param_factors = {"m_Si": 0.25, "m_Ge": 1.75, "v_La": 1.75, "v_Ta": 1.75, "DoS": 1.75}
    lengths = [1.0, 10.0, 100.0]
    mu0_list = [mu0_array[-1], mu0_array[15], mu0_array[6]]
    stack, nu3 = figures.compute_sensitivity(
        nu_THz, dos, pf.MATERIALS, base_params, param_factors,
        lengths, mu0_list, ["Si", "SiGe_avg", "Al"], "L", ssa=SSA)
    figures.figure3(stack, nu3, mu0=1.0, lengths=lengths, param_factors=param_factors,
                    highlight_length=L_BASE_UM, outdir=OUT)

    # ---- Figs. 5 / S9: albedo sweeps ----
    print("Figs 5 & S9: single-scattering-albedo sweep ...")
    albedos = [0.001, 0.5, 0.99, 0.999999]
    sweep = transport.flux_albedo_sweep(mfp_tr, albedos, mu0=1.0, L_um=L_BASE_UM)
    figures.figure4(nu_GHz, sweep, albedos, outdir=OUT)
    figures.figureS9(nu_GHz, sweep, albedos, outdir=OUT)

    # ---- Figs. 6 / S1 / S2: single-interface AMM ----
    print("Figs 6, S1, S2: single-interface acoustic mismatch ...")
    figures.figure5(pf.MATERIALS, outdir=OUT)
    figures.figureS1(pf.MATERIALS, outdir=OUT)
    figures.figureS2(pf.MATERIALS, outdir=OUT)

    # ---- Fig. S5: alloy MFP vs composition ----
    print("Fig S5: alloy MFP vs composition ...")
    figures.figureS5("Silicon", "Germanium", elemental, n_aly=2.00, outdir=OUT)

    # ---- Fig. S6: Debye integrand ----
    print("Fig S6: Debye specific-heat integrand ...")
    figures.figureS6(x_max=25.0, outdir=OUT)

    # ---- Fig. S7: broad alloy survey (thickness 1, 10, 100 um) ----
    print("Fig S7: alloy transmittance survey (this is the slow step) ...")
    database = transport.alloy_transmittance_database(
        pf.FULLY_SOLUBLE_ALLOYS, elemental, lengths, ssa=SSA, n_aly=2.00)
    figures.figureS7(database, pf.FULLY_SOLUBLE_ALLOYS, lengths, outdir=OUT)

    # ---- Fig. S8: component fluxes vs optical depth ----
    print("Fig S8: component fluxes vs optical depth ...")
    tau = np.logspace(-3, 3, 100)
    fluxes = transport.flux_vs_thickness(tau, (1.0, 0.1), ssa=0.999999)
    figures.figureS8(tau, fluxes, outdir=OUT)

    print(f"Done. Figures written to {OUT}/")


if __name__ == "__main__":
    main()
