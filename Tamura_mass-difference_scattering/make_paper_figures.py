"""Regenerate the data figures exactly as they appear in the manuscript (main-text Figs. 3, 4, 5 and SI Figs. S5, S7, S9).

Run from the Tamura_mass-difference_scattering folder:

    python make_paper_figures.py [OUTDIR]        # default OUTDIR = figures/paper

It writes fig2_transmittance.pdf, fig3_sensitivity.pdf, fig4_transmittance_albedo.pdf,
figS5_mfp_composition.pdf, figS7_alloy_survey.pdf and figS9_reflectance_albedo.pdf (vector PDF)
plus a PNG preview of each. The file stems keep the code's original numbering; since the two
schematic figures were added at the front of the manuscript they are main-text Figs. 3, 4 and 5.
The transmittance figure in the manuscript adds two schematic insets (the Al/SiGe/Si layer stack, the phonon
direction and theta at the final interface), drawn as editable shapes in the paper's PowerPoint
figure deck on top of this script's data plot; the other figures are this script's output
unchanged.

Physics. DFT branch (Figs. 3-5, S9): each SiGe phase's DFT density of states, computed per unit
cell, is divided by the number of atoms in that cell (2 cubic, 4 hexagonal, 32 monoclinic;
dataio.SIGE_DOS_FILES_AND_ATOMS) before the three phases are averaged, so V0*D is the per-atom
density of states that Tamura's rate requires; the three-phase-average SiGe sound velocities
(MATERIALS['SiGe_avg']) enter the Tamura mean free path; the SiGe layer is 10 um thick in Figs. 3,
5 and S9, and Fig. 4 shows the sensitivity at L = 10 um and the thickness dependence (1, 10, 100 um) of the base
case. BvK branch (Figs. S5, S7): one isotropic sine branch per acoustic polarization, with the
same per-atom Tamura normalization (scattering.alloy_lifetime with atoms per primitive cell),
n_aly = 2, sigma_p = 0.5, normal incidence, at the composition minimising the 100 GHz MFP.

Presentation choices (2026-10): perceptually uniform sequential colour maps (viridis, cividis) in
place of a rainbow map, five incidence angles in the transmittance figure instead of 21, the Al pair-breaking
threshold 2*Delta/h drawn as a dashed line, bold panel letters, and Figs. 3 and 4 laid out as two
stacked panels at single-column width.
"""
import os
import sys
from pathlib import Path

import numpy as np
import matplotlib
import matplotlib.ticker
import matplotlib.patches

matplotlib.use(os.environ.get("MPLBACKEND", "Agg"))
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

import phonon_filters as pf  # noqa: E402
from phonon_filters import dataio, scattering, transport, figures, thermal  # noqa: E402
from phonon_filters.dataio import element_symbol_to_name  # noqa: E402

RC = {"font.size": 9, "font.family": ["Arial", "DejaVu Sans"], "axes.linewidth": 0.8,
      "lines.linewidth": 1.4, "legend.fontsize": 7.5, "legend.frameon": False,
      "xtick.direction": "in", "ytick.direction": "in", "pdf.fonttype": 42,
      "axes.grid": True, "axes.axisbelow": True, "grid.color": "0.88", "grid.linewidth": 0.5}
# Light major grid lines on every axis help read values off log-frequency plots.
GAP = figures._AL_GAP_GHZ                     # 2*Delta/h for Al (GHz)
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#D55E00", "#CC79A7", "#0072B2"]
VERMILION, BLUE = "#D55E00", "#0072B2"         # thermal and athermal phonons in every figure
LA_STYLE = {"color": "#000000", "ls": "-"}       # polarization alone: LA solid black ...
TA_STYLE = {"color": "#7F7F7F", "ls": (0, (3, 1.5))}   # ... TA dashed grey, drawn on top
# The paper's figure deck draws every label, legend, panel letter and title as an editable
# shape over a data-only plot. build(annotate=False) returns that data layer (axes, ticks,
# axis labels, curves, fills); annotate=True (the default) returns complete stand-alone figures.
ANNOTATE = True
SINGLE_COL_IN = 3.4                           # PRX single-column width (inches)
DOUBLE_COL_IN = 6.4                           # 0.9 x PRX text width, as included in main.tex


def panel_title(ax, letter, text=""):
    """Bold panel letter, optionally followed by a short plain description, above the axes."""
    if not ANNOTATE:
        return
    ax.set_title(rf"$\bf{{({letter})}}$" + (f"  {text}" if text else ""), loc="left", fontsize=9, pad=3)


def gap_line(ax, y_label, shade_to=None):
    """Dashed line at 2*Delta/h for Al with its label to the right; optional light blue shading above it."""
    ax.axvline(GAP, color="0.35", lw=0.9, ls=(0, (4, 2)), zorder=0)
    if shade_to is not None:
        ax.axvspan(GAP, shade_to, color="#56B4E9", alpha=0.15, zorder=-1, lw=0)
    if ANNOTATE:
        ax.text(GAP * 1.07, y_label, r"$2\Delta_{\rm Al}/h$", transform=ax.get_xaxis_transform(),
                ha="left", va="top", fontsize=7.5, color="0.25")


def check_dos_atom_counts(rtol=0.03):
    """Guard the file-to-atom-count pairing: each per-cell DOS must integrate to 3 x its atom count."""
    for path, n in zip(dataio.default_dos_paths(), dataio.DEFAULT_SIGE_DOS_ATOMS):
        a = np.loadtxt(path, comments="#")
        m = a[:, 0] > 0
        modes = np.trapezoid(a[m, 1], a[m, 0])
        if abs(modes / (3 * n) - 1) > rtol:
            raise ValueError(f"{path.name}: DOS integrates to {modes:.2f}, not 3 x {n} atoms; "
                             "check dataio.SIGE_DOS_FILES_AND_ATOMS")


def corrected_inputs():
    check_dos_atom_counts()
    nu_THz, _, dos = dataio.read_dos_average(dataio.default_dos_paths(),
                                             atom_per_cell=dataio.DEFAULT_SIGE_DOS_ATOMS, num_points=110)
    vL, vT = pf.MATERIALS["SiGe_avg"]["cL"], pf.MATERIALS["SiGe_avg"]["cT"]
    _, mfp = scattering.mass_difference_mfp_dft(nu_THz, dos, v_La=vL, v_Ta=vT)
    nu_tr_Hz, mfp_tr, _ = dataio.truncate_mfp(nu_THz * 1e12, mfp, dos)
    return nu_THz, dos, vL, vT, mfp_tr, nu_tr_Hz / 1e9


def crossing(nu, t, level):
    """Lowest frequency where transmittance t first falls to `level` (log-linear interpolation)."""
    t = np.real(np.asarray(t))
    below = np.where(t <= level)[0]
    if len(below) == 0 or below[0] == 0:
        return np.nan
    k = below[0]
    x0, x1 = np.log(nu[k - 1]), np.log(nu[k])
    return float(np.exp(x0 + (level - t[k - 1]) * (x1 - x0) / (t[k] - t[k - 1])))


def _label(artist_call, *args, **kwargs):
    """Draw a text label or legend only for stand-alone figures (see ANNOTATE)."""
    return artist_call(*args, **kwargs) if ANNOTATE else None


def build(annotate=True):
    """Return {file stem: matplotlib Figure} for the manuscript data figures.

    annotate=False gives the data layer only, for the figure deck (see ANNOTATE)."""
    global ANNOTATE
    ANNOTATE = annotate
    nu_THz, dos, vL, vT, mfp_tr, nu_GHz = corrected_inputs()
    out = {}
    with plt.rc_context(RC):
        # ---------------------------------------------------------- main-text Fig. 3 (stem fig2)
        mu_grid = np.linspace(0.05, 1.0, 20)   # contains the plotted mu values exactly
        scat = transport.transmittance_matrix(mfp_tr, mu_grid, L_um=10, ssa=0.5)
        res = {k[0]: figures.figure2(k, nu_GHz, mu_grid, scat, pf.MATERIALS, outdir=None, show=False)
               for k in (["Si", "SiGe_avg", "Al"], ["Al", "SiGe_avg", "Si"])}
        plt.close("all")
        mu_targets = [1.0, 0.75, 0.5, 0.25, 0.05]
        cols = [plt.get_cmap("viridis")(x) for x in np.linspace(0.05, 0.85, len(mu_targets))]
        fig, axs = plt.subplots(1, 2, figsize=(DOUBLE_COL_IN, 2.9), sharey=True, layout="constrained")
        for ax, src, letter, title in ((axs[0], "Si", "a", r"Si $\rightarrow$ SiGe $\rightarrow$ Al"),
                                       (axs[1], "Al", "b", r"Al $\rightarrow$ SiGe $\rightarrow$ Si")):
            r = res[src]
            for c, mt in zip(cols, mu_targets):
                j = int(np.argmin(np.abs(r["mu"] - mt)))
                ax.semilogx(r["freq_GHz"], r["L"][j], color=c, ls="-")
                ax.semilogx(r["freq_GHz"], r["T"][j], color=c, ls=(0, (3, 1.5)))
            gap_line(ax, 0.97, shade_to=r["freq_GHz"].max() if src == "Si" else None)
            ax.set_xlim(r["freq_GHz"].min(), r["freq_GHz"].max())
            ax.set_ylim(-0.03, 1.0)            # curves at exactly zero stay visible above the axis
            ax.set_xlabel(r"Phonon frequency, $\nu_p$ (GHz)")
            panel_title(ax, letter, title)
        axs[0].set_ylabel(r"Transmittance, $\alpha_{\rm total}$")
        ax2 = axs[1].twinx()                   # normalized f_BE * DOS of Al at three temperatures
        # thermal distributions in vermilion, the colour of thermal phonons in every figure;
        # lower temperature = stronger tint, as the fills overlap
        for T, a_fill in zip(figures._OVERLAY_TEMPS, (0.30, 0.20, 0.12)):
            _, _, dn, _ = thermal.dos_times_occupation(element_symbol_to_name("Al") or "Aluminium",
                                                       nu_GHz * 2 * np.pi * 1e9, T, pf.load_elemental_properties())
            ax2.fill_between(nu_GHz, dn / dn.max(), color=VERMILION, alpha=a_fill, lw=0)
            k = int(np.argmax(dn))
            # label inside its own shaded region, near the bottom, clear of the 2*Delta/h label at the top
            _label(ax2.text, max(nu_GHz[k], nu_GHz.min() * 1.6), 0.07, f"{T:g} K", ha="center", va="bottom",
                     fontsize=7, color="0.25")
        ax2.set_ylim(-0.03 * 1.15, 1.15)
        ax2.set_yticks([])
        ax2.grid(False)
        axs[1].set_zorder(ax2.get_zorder() + 1)   # transmittance curves drawn over the thermal fills
        axs[1].patch.set_visible(False)
        # mu = cos(theta), theta the angle of incidence on the final interface (defined in the legend)
        handles = [Line2D([], [], color="none", label=r"$\mu = \cos\theta$:")]
        handles += [Line2D([], [], color=c, lw=1.6, label=f"{m:.2f}") for c, m in zip(cols, mu_targets)]
        handles += [Line2D([], [], color="0.2", ls="-", label="LA"),
                    Line2D([], [], color="0.2", ls=(0, (3, 1.5)), label="TA")]
        _label(fig.legend, handles=handles, loc="outside lower center", ncol=8, handlelength=1.8, columnspacing=1.0)
        out["fig2_transmittance"] = fig

        # ---------------------------------------------------------- main-text Fig. 4 (stem fig3)
        base_params = {"m_Si": 28.08 * 1.66e-27, "m_Ge": 72.63 * 1.66e-27, "V0": 48e-30,
                       "v_La": vL, "v_Ta": vT, "n_aly": 2, "DoS": dos}
        factors = {"m_Si": 0.25, "m_Ge": 1.75, "v_La": 1.75, "v_Ta": 1.75, "DoS": 1.75}
        lengths = [1.0, 10.0, 100.0]
        mu0_grid = np.linspace(0.01, 1.0, 7)
        stack, nu3 = figures.compute_sensitivity(nu_THz, dos, pf.MATERIALS, base_params, factors,
                                                 lengths, mu0_grid, ["Si", "SiGe_avg", "Al"], "L", ssa=0.5)
        mu0 = mu0_grid[-1]
        labels = {"m_Si": r"$m_{\rm Si}\times0.25$", "m_Ge": r"$m_{\rm Ge}\times1.75$",
                  "v_La": r"$v_{\rm LA}\times1.75$", "v_Ta": r"$v_{\rm TA}\times1.75$", "DoS": r"$\mathrm{DOS}\times1.75$"}
        fig, axs = plt.subplots(2, 1, figsize=(SINGLE_COL_IN, 4.9), sharex=True, layout="constrained")
        ax = axs[0]
        styles = {"m_Si": "-", "m_Ge": (0, (4, 1.5)), "v_La": "-", "v_Ta": (0, (1.5, 1)), "DoS": (0, (6, 1.5, 1.5, 1.5))}
        # Okabe-Ito hues except vermilion and blue, which mean thermal and athermal phonons throughout the paper;
        # v_TA takes dark grey (dotted), distinct from the thick solid black base case
        s_cols = {"m_Si": OKABE_ITO[0], "m_Ge": OKABE_ITO[1], "v_La": OKABE_ITO[2], "v_Ta": "#595959", "DoS": OKABE_ITO[4]}
        for p in factors:
            ax.semilogx(nu3, np.real(stack[p][10.0][mu0]), color=s_cols[p], ls=styles[p], label=labels[p])
        ax.semilogx(nu3, np.real(stack["base"][10.0][mu0]), color="k", lw=2.2, label="Base case")
        _label(ax.legend, loc="center left", bbox_to_anchor=(0.16, 0.46), handlelength=1.6, fontsize=7, labelspacing=0.3)
        panel_title(ax, "a", r"Si$\rightarrow$SiGe$\rightarrow$Al, LA, normal incidence, $L$ = 10 µm")
        ax = axs[1]
        for L, g, lw, ls in zip(lengths, ("0.6", "k", "0.6"), (1.6, 2.2, 1.6), ("--", "-", ":")):
            ax.semilogx(nu3, np.real(stack["base"][L][mu0]), color=g, lw=lw, ls=ls, label=f"$L$ = {L:g} µm")
        _label(ax.legend, loc="center left", bbox_to_anchor=(0.2, 0.42), handlelength=1.6)
        panel_title(ax, "b", r"Si$\rightarrow$SiGe$\rightarrow$Al, LA, normal incidence, base case")
        for ax in axs:
            gap_line(ax, 0.97)
            ax.set_xlim(50, 2e3)
            ax.set_ylim(0, 1.0)
            ax.set_ylabel(r"Transmittance, $\alpha_{\rm total}$")
        axs[1].set_xlabel(r"Phonon frequency, $\nu_p$ (GHz)")
        out["fig3_sensitivity"] = fig

        # ---------------------------------------------------------- main-text Fig. 5 (stem fig4) and SI Fig. S9
        albedos = [0.001, 0.5, 0.99, 0.999999]
        sweep = transport.flux_albedo_sweep(mfp_tr, albedos, mu0=1.0, L_um=10)
        acols = [plt.get_cmap("cividis")(x) for x in np.linspace(0.0, 0.85, len(albedos))]
        dense = list(1 - np.logspace(-6, np.log10(0.999), 60))
        sweep_d = transport.flux_albedo_sweep(mfp_tr, dense, mu0=1.0, L_um=10)
        fig, axs = plt.subplots(2, 1, figsize=(SINGLE_COL_IN, 4.9), layout="constrained")
        ax = axs[0]
        for c, a in zip(acols, albedos):
            ax.semilogx(nu_GHz, np.real(sweep[a]["transmittance"]), color=c,
                        label=f"{a:g}")   # sigma_p = 0.5 is the transmittance-figure value (caption)
        gap_line(ax, 0.6)
        ax.set_xlim(50, 2e3)
        ax.set_ylim(0, 1.05)
        ax.set_xlabel(r"Phonon frequency, $\nu_p$ (GHz)")
        ax.set_ylabel(r"Transmittance, $\alpha_{\rm mass\text{-}diff}$")
        _label(ax.legend, loc="lower left", bbox_to_anchor=(0.17, 0.02), handlelength=1.6, fontsize=7, labelspacing=0.3,
                  title="Single-scattering\nalbedo, $\\sigma_p$", title_fontsize=7.5)
        panel_title(ax, "a")
        ax = axs[1]
        om = 1 - np.array(dense)
        for lev, ls in zip((0.5, 0.1, 0.01), ("-", "--", ":")):
            f = [crossing(nu_GHz, sweep_d[a]["transmittance"], lev) for a in dense]
            ax.semilogx(om, f, color="k", ls=ls, label=rf"$\alpha_{{\rm mass\text{{-}}diff}}$ = {lev:g}")
            # direct label above the left end of each curve (no legend)
            _label(ax.text, om[0] * 1.3, f[0] + 30, rf"$\alpha_{{\rm mass\text{{-}}diff}}$ = {lev:g}", ha="left", va="bottom", fontsize=7.5)
        ax.set_xlabel(r"Inelastic fraction per scattering event, $1-\sigma_p$")
        # defined on the axis: the lowest frequency at which the layer transmittance falls to each level
        ax.set_ylabel("Crossing frequency (GHz), the $\\nu_p$\nwhere $\\alpha_{\\rm mass\\text{-}diff}$ = curve label")
        ax.set_ylim(300, 1600)
        panel_title(ax, "b")
        out["fig4_transmittance_albedo"] = fig

        fig, ax = plt.subplots(figsize=(SINGLE_COL_IN, 2.7), layout="constrained")
        for c, a in zip(acols, albedos):
            ax.semilogx(nu_GHz, np.real(sweep[a]["reflectance"]), color=c, label=f"{a:g}")
        gap_line(ax, 0.45)
        ax.set_xlim(50, 2e3)
        ax.set_xlabel(r"Phonon frequency, $\nu_p$ (GHz)")
        ax.set_ylabel(r"Reflectance, $R_{\rm mass\text{-}diff}$")
        _label(ax.legend, loc="upper left", bbox_to_anchor=(0.17, 1.0), handlelength=1.6,
                  title=r"Single-scattering albedo, $\sigma_p$", title_fontsize=7.5)
        out["figS9_reflectance_albedo"] = fig

        # ---------------------------------------------------------- SI Fig. S5 (BvK branch)
        elemental = pf.load_elemental_properties()
        x_b, mfp_um, _, x_min = scattering.mfp_vs_composition("Silicon", "Germanium", elemental,
                                                          freqs_THz=(0.087, 0.745, 1.39), n_aly=2.00)
        fig, ax = plt.subplots(figsize=(SINGLE_COL_IN, 2.7), layout="constrained")
        for c, f, m in zip((OKABE_ITO[5], OKABE_ITO[0], OKABE_ITO[2]), ("87 GHz", "745 GHz", "1.39 THz"), mfp_um):
            ax.loglog(x_b, m, color=c)
            # direct label above the dilute-alloy end of the curve, where the three curves are decades apart
            _label(ax.text, 0.05, m[np.argmin(np.abs(x_b - 0.05))] * 1.8, rf"$\nu_p$ = {f}", color=c, fontsize=8,
                    ha="center", va="bottom")
        ax.axvline(x_min, color="0.45", lw=0.8, ls=(0, (1.2, 1.2)), zorder=0)
        _label(ax.text, x_min / 1.08, 2.5e3, f"broad minimum\nnear $x$ = {x_min:.2f}", ha="right", va="center", fontsize=8, color="0.3")
        # log-log as in the authors' original: the dilute-alloy end (x -> 0.01) and the minimum both read
        ax.set_xlim(0.008, 1.0)
        ax.set_ylim(0.2, 2e6)   # the 1.39 THz curve bottoms out at 0.54 um near x = 0.36
        ax.set_xlabel(r"Ge fraction, $x$ in Si$_{1-x}$Ge$_x$")
        ax.set_ylabel(r"Mass-difference MFP, $\Lambda_{\rm mass\text{-}diff}$ (µm)")
        out["figS5_mfp_composition"] = fig

        # ---------------------------------------------------------- SI Fig. S7 (BvK branch)
        lengths_s7 = [1.0, 10.0, 100.0]
        db = transport.alloy_transmittance_database(pf.FULLY_SOLUBLE_ALLOYS, elemental, lengths_s7,
                                                    ssa=0.5, n_aly=2.00)
        alloys = [a for a in pf.FULLY_SOLUBLE_ALLOYS if a in db]
        groups = [alloys[i:i + 4] for i in range(0, len(alloys), 4)]
        nrows = int(np.ceil(len(groups) / 2))
        l_styles = [(0, (4, 1.5)), "-", (0, (1.2, 1.2))]
        a_cols = [OKABE_ITO[5], OKABE_ITO[0], OKABE_ITO[2], "0.1"]   # blue, orange, green, black: no orange/vermilion pair
        fig, axs = plt.subplots(nrows, 2, figsize=(DOUBLE_COL_IN, 2.15 * nrows + 0.35), sharex=True,
                                sharey=True, layout="constrained")
        axs = np.atleast_1d(axs).flatten()
        for gi, (ax, group) in enumerate(zip(axs, groups)):
            for c, alloy in zip(a_cols, group):
                a, b = alloy.split()
                sym = (element_name_to_symbol_safe(a)) + (element_name_to_symbol_safe(b))
                for L, ls in zip(lengths_s7, l_styles):
                    d = db[alloy].get(L)
                    if d is not None and len(d["nu"]):
                        nu, t = d["nu"] / 1e9, np.real(d["transmittance"])
                        # stop each curve shortly after it reaches zero, so no stubs run along the baseline
                        z = np.nonzero(t < 1e-3)[0]
                        if len(z):
                            nu, t = nu[:z[0] + 1], t[:z[0] + 1]
                        ax.semilogx(nu, t, color=c, ls=ls, lw=2.0 if alloy == "Silicon Germanium" else 1.2)
                        if t[-1] > 0.02:       # curve ends at the BvK cutoff before reaching zero: mark the end
                            ax.plot(nu[-1], t[-1], marker="o", ms=2.6, color=c, zorder=4)
                ax.plot([], [], color=c, lw=2.4 if alloy == "Silicon Germanium" else 1.6, label=sym)
            # reference frequencies of the original figure: 2*Delta/h for Al, Nb and NbN
            for nu_ref, txt in ((GAP, "Al"), (745, "Nb"), (1390, "NbN")):
                # solid light grey behind the data: dashed would read as an L = 1 um curve
                ax.axvline(nu_ref, color="0.72", lw=0.9, zorder=0)
                _label(ax.text, nu_ref * 1.06, 1.005, txt, transform=ax.get_xaxis_transform(), ha="left", va="bottom",
                        fontsize=8, color="0.3")
            ax.set_xlim(50, 1e4)
            ax.set_ylim(-0.02, 1.05)
            # "best" places each key where it covers the fewest curves; no frame, so no data is hidden
            _label(ax.legend, loc="best", handlelength=1.4, fontsize=8, labelspacing=0.25, borderaxespad=0.3)
            panel_title(ax, "abcdefgh"[gi])
            if gi % 2 == 0:
                ax.set_ylabel(r"Transmittance, $\alpha_{\rm mass\text{-}diff}$")
            if gi >= len(groups) - 2:
                ax.set_xlabel(r"Phonon frequency, $\nu_p$ (GHz)")
        for ax in axs[len(groups):]:
            ax.axis("off")
        lh = [Line2D([], [], color="0.2", ls=ls, lw=1.2, label=f"$L$ = {L:g} µm") for L, ls in zip(lengths_s7, l_styles)]
        lh.append(Line2D([], [], color="0.2", ls="none", marker="o", ms=3.5,
                         label="curve ends at the BvK cutoff frequency"))
        _label(fig.legend, handles=lh, loc="outside lower center", ncol=4, handlelength=2.2)
        out["figS7_alloy_survey"] = fig

        # ---------------------------------------------------------- SI Fig. S6 (Debye integrand)
        # black and grey, not the vermilion/blue pair, which means thermal/athermal phonons throughout the paper
        x, integrand, cumulative = thermal.debye_integrand_cumulative(x_max=15.0)
        fig, ax1 = plt.subplots(figsize=(SINGLE_COL_IN, 2.8), layout="constrained")
        ax1.plot(x, integrand, color="#000000")
        ax1.set_xlabel(r"$x = \dfrac{h\nu_p}{k_B T_q}$")
        ax1.set_ylabel(r"$\dfrac{x^4 e^x}{(e^x-1)^2}$", color="#000000")
        ax1.tick_params(axis="y", labelcolor="#000000")
        ax1.set_xlim(0, 15)
        ax1.set_xticks([0, 5, 10, 15])
        ax1.set_ylim(bottom=0)
        ax2 = ax1.twinx()
        ax2.plot(x, cumulative, color="#7F7F7F", ls=(0, (4, 2)))
        ax2.set_ylabel(r"$\int_0^x \dfrac{t^4 e^t}{(e^t-1)^2}\,dt$", color="#595959")
        ax2.tick_params(axis="y", labelcolor="#595959")
        ax2.set_ylim(bottom=0)
        ax2.grid(False)
        # key for the two line styles (the two curves share the x axis but not the y axis); below the axes,
        # since the crossing curves leave no clear area inside them
        _label(fig.legend, handles=[Line2D([], [], color="#000000", label="Integrand (left axis)"),
                                    Line2D([], [], color="#7F7F7F", ls=(0, (4, 2)), label="Running integral (right axis)")],
               loc="outside lower center", ncol=2, fontsize=8, handlelength=2.0, columnspacing=1.2)
        out["figS6_debye_integrand"] = fig

        # ---------------------------------------------------------- SI Fig. S8 (component fluxes)
        tau = np.logspace(-3, 3, 100)
        fluxes = transport.flux_vs_thickness(tau, (1.0, 0.1), ssa=0.999999)
        # five distinct Okabe-Ito hues (no orange/vermilion or sky-blue/blue pair); alpha in black
        flux_style = {"F_u": (OKABE_ITO[0], r"$F_u$"), "F_d": (OKABE_ITO[2], r"$F_d$"),
                      "F_s": (OKABE_ITO[4], r"$F_s$"), "reflectance": (OKABE_ITO[1], r"$R = F_u/F_i$"),
                      "transmittance": ("#000000", r"$\alpha = (F_s + F_d)/F_i$")}
        fig, ax = plt.subplots(figsize=(SINGLE_COL_IN, 2.9), layout="constrained")
        for mu0, ls in zip((1.0, 0.1), ("-", (0, (4, 2)))):
            for q, (c, _) in flux_style.items():
                ax.loglog(tau, fluxes[mu0][q], color=c, ls=ls)
        ax.set_xlim(1e-3, 1e3)
        ax.set_ylim(1e-3, 10)
        ax.set_xlabel(r"Acoustic thickness, $\tau_p$")
        ax.set_ylabel(r"Component fluxes ($F_s$, $F_u$, $F_d$)")
        handles = [Line2D([], [], color=c, label=lab) for c, lab in flux_style.values()]
        handles += [Line2D([], [], color="0.2", ls=ls, label=rf"$\mu_0$ = {m:g}")
                    for m, ls in ((1.0, "-"), (0.1, (0, (4, 2))))]
        _label(fig.legend, handles=handles, loc="outside lower center", ncol=4, handlelength=1.8, fontsize=7)
        out["figS8_fluxes"] = fig

        # ---------------------------------------------------------- main-text Fig. 6, SI Figs. S1, S2 (AMM)
        # Same physics as figures.figure5 / figureS1 / figureS2 (Table S1 velocities, SiGe_avg), drawn at
        # print size. Polarization: LA solid black, TA dashed grey on top (figures._interface_panel).
        from phonon_filters import amm
        mats = pf.MATERIALS
        mu = np.linspace(0.0, 1.0, 500)

        def interface(ax, m1, m2, letter, title):
            ax.plot(mu, amm.interface_power_transmission(mats[m1], mats[m2], "L", mu), **LA_STYLE, lw=1.4)
            ax.plot(mu, amm.interface_power_transmission(mats[m1], mats[m2], "T", mu), **TA_STYLE, lw=1.4)
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1.05)
            ax.set_xticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
            panel_title(ax, letter, title)

        pol_key = [Line2D([], [], **LA_STYLE, lw=1.4, label="LA"), Line2D([], [], **TA_STYLE, lw=1.4, label="TA")]
        rows6 = [("SiGe_avg", "Al", "SiGe → Al"), ("SiGe_avg", "Nb", "SiGe → Nb"), ("SiGe_avg", "NbN", "SiGe → NbN"),
                 ("Al", "SiGe_avg", "Al → SiGe"), ("Nb", "SiGe_avg", "Nb → SiGe"), ("NbN", "SiGe_avg", "NbN → SiGe")]
        fig, axs = plt.subplots(2, 3, figsize=(DOUBLE_COL_IN, 3.9), sharex=True, sharey=True, layout="constrained")
        for ax, (m1, m2, t), letter in zip(axs.flat, rows6, "abcdef"):
            interface(ax, m1, m2, letter, t)
        for ax in axs[1]:
            ax.set_xlabel(r"$\cos\theta$")
        for ax in axs[:, 0]:
            ax.set_ylabel(r"Transmission, $\alpha$")
        _label(fig.legend, handles=pol_key, loc="outside lower center", ncol=2, handlelength=2.2)
        out["fig6_interface_transmission"] = fig

        fig, axs = plt.subplots(1, 2, figsize=(DOUBLE_COL_IN, 2.3), sharey=True, layout="constrained")
        for ax, (m1, m2, t), letter in zip(axs, (("Si", "SiGe_avg", "Si → SiGe"), ("SiGe_avg", "Si", "SiGe → Si")), "ab"):
            interface(ax, m1, m2, letter, t)
            ax.set_xlabel(r"$\cos\theta$")
        axs[0].set_ylabel(r"Transmission, $\alpha$")
        _label(fig.legend, handles=pol_key, loc="outside lower center", ncol=2, handlelength=2.2)
        out["figS1_interface_transmission_Si_SiGe"] = fig

        pairs = [("SiGe_avg", "Al", "SiGe → Al"), ("SiGe_avg", "Nb", "SiGe → Nb"),
                 ("SiGe_avg", "NbN", "SiGe → NbN"), ("SiGe_avg", "Si", "SiGe → Si")]
        teff = [(amm.effective_transmission(mats[a], mats[b], "L"), amm.effective_transmission(mats[a], mats[b], "T"))
                for a, b, _ in pairs]
        fig, ax = plt.subplots(figsize=(SINGLE_COL_IN, 2.5), layout="constrained")
        x = np.arange(len(pairs))
        w = 0.38
        ax.bar(x - w / 2, [t[0] for t in teff], w, color="#404040")
        ax.bar(x + w / 2, [t[1] for t in teff], w, color="#A6A6A6")
        ax.set_xticks(x)
        ax.set_xticklabels([p[2].replace(" → ", " →\n") for p in pairs])
        ax.set_ylim(0, 1.0)
        ax.set_ylabel(r"Effective transmission, $T_{\rm eff}$")
        ax.grid(axis="x", visible=False)
        if ANNOTATE:
            ax.legend(handles=[matplotlib.patches.Patch(color="#404040", label="LA"),
                               matplotlib.patches.Patch(color="#A6A6A6", label="TA")], loc="upper right")
        out["figS2_effective_transmission"] = fig
    for fig in out.values():
        minor_log_grid(fig)
    return out


def minor_log_grid(fig, lighten=0.5, thin=0.6):
    """Minor gridlines (2 to 9 of each decade) on every log axis that shows major gridlines, lighter
    and thinner than the major lines: log axes are hard to read values off without them."""
    import matplotlib.colors as mcolors
    import matplotlib.ticker as mticker
    for ax in fig.axes:
        for which, axis in (("x", ax.xaxis), ("y", ax.yaxis)):
            major = [g for g in axis.get_gridlines() if g.get_visible()]
            if axis.get_scale() != "log" or not major:
                continue
            axis.set_minor_locator(mticker.LogLocator(base=10, subs=tuple(range(2, 10)), numticks=1000))
            r, g, b, _ = mcolors.to_rgba(major[0].get_color())
            ax.grid(True, which="minor", axis=which, color=tuple(c + (1 - c) * lighten for c in (r, g, b)),
                    linewidth=major[0].get_linewidth() * thin)


def element_name_to_symbol_safe(name):
    from phonon_filters.dataio import element_name_to_symbol
    return element_name_to_symbol(name) or name


def main(outdir="figures/paper"):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for stem, fig in build().items():
        with plt.rc_context(RC):                   # pdf.fonttype 42 applies at save time
            fig.savefig(outdir / f"{stem}.pdf")
            fig.savefig(outdir / f"{stem}.png", dpi=200)
        plt.close(fig)
        print("wrote", outdir / f"{stem}.pdf")


if __name__ == "__main__":
    main(*sys.argv[1:2])
