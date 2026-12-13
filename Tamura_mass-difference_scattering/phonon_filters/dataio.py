"""
Input/output and array-conditioning helpers.

Covers:
  * reading the DFT phonon density-of-states (DOS) files and averaging across
    SiGe phases onto a common frequency grid,
  * converting between element names and chemical symbols (for plot labels),
  * truncating / filtering frequency-dependent arrays to a physical range.
"""

from __future__ import annotations

import math
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib import rc_context
import matplotlib.colors as mcolors
from matplotlib.lines import Line2D


import numpy as np
from scipy.interpolate import interp1d

# Canonical element name -> chemical symbol (used only for figure labels).
NAME_TO_SYMBOL: dict[str, str] = {
    "Hydrogen": "H", "Helium": "He", "Lithium": "Li", "Beryllium": "Be", "Boron": "B", "Carbon": "C",
    "Nitrogen": "N", "Oxygen": "O", "Fluorine": "F", "Neon": "Ne", "Sodium": "Na", "Magnesium": "Mg",
    "Aluminium": "Al", "Silicon": "Si", "Phosphorus": "P", "Sulfur": "S", "Chlorine": "Cl", "Argon": "Ar",
    "Potassium": "K", "Calcium": "Ca", "Scandium": "Sc", "Titanium": "Ti", "Vanadium": "V", "Chromium": "Cr",
    "Manganese": "Mn", "Iron": "Fe", "Cobalt": "Co", "Nickel": "Ni", "Copper": "Cu", "Zinc": "Zn",
    "Gallium": "Ga", "Germanium": "Ge", "Arsenic": "As", "Selenium": "Se", "Bromine": "Br", "Krypton": "Kr",
    "Rubidium": "Rb", "Strontium": "Sr", "Yttrium": "Y", "Zirconium": "Zr", "Niobium": "Nb", "Molybdenum": "Mo",
    "Technetium": "Tc", "Ruthenium": "Ru", "Rhodium": "Rh", "Palladium": "Pd", "Silver": "Ag", "Cadmium": "Cd",
    "Indium": "In", "Tin": "Sn", "Antimony": "Sb", "Tellurium": "Te", "Iodine": "I", "Xenon": "Xe",
    "Cesium": "Cs", "Barium": "Ba", "Lanthanum": "La", "Cerium": "Ce", "Praseodymium": "Pr", "Neodymium": "Nd",
    "Promethium": "Pm", "Samarium": "Sm", "Europium": "Eu", "Gadolinium": "Gd", "Terbium": "Tb", "Dysprosium": "Dy",
    "Holmium": "Ho", "Erbium": "Er", "Thulium": "Tm", "Ytterbium": "Yb", "Lutetium": "Lu", "Hafnium": "Hf",
    "Tantalum": "Ta", "Tungsten": "W", "Rhenium": "Re", "Osmium": "Os", "Iridium": "Ir", "Platinum": "Pt",
    "Gold": "Au", "Mercury": "Hg", "Thallium": "Tl", "Lead": "Pb", "Bismuth": "Bi", "Polonium": "Po",
    "Astatine": "At", "Radon": "Rn", "Francium": "Fr", "Radium": "Ra", "Actinium": "Ac", "Thorium": "Th",
    "Protactinium": "Pa", "Uranium": "U", "Neptunium": "Np", "Plutonium": "Pu", "Americium": "Am", "Curium": "Cm",
    "Berkelium": "Bk", "Californium": "Cf", "Einsteinium": "Es", "Fermium": "Fm", "Mendelevium": "Md", "Nobelium": "No",
    "Lawrencium": "Lr", "Rutherfordium": "Rf", "Dubnium": "Db", "Seaborgium": "Sg", "Bohrium": "Bh", "Hassium": "Hs",
    "Meitnerium": "Mt", "Darmstadtium": "Ds", "Roentgenium": "Rg", "Copernicium": "Cn", "Nihonium": "Nh", "Flerovium": "Fl",
    "Moscovium": "Mc", "Livermorium": "Lv", "Tennessine": "Ts", "Oganesson": "Og",
}
SYMBOL_TO_NAME: dict[str, str] = {sym: name for name, sym in NAME_TO_SYMBOL.items()}


def element_name_to_symbol(name: str) -> str | None:
    """'Silicon' -> 'Si'. Returns None if unknown."""
    return NAME_TO_SYMBOL.get(name.strip().capitalize())


def element_symbol_to_name(symbol: str) -> str | None:
    """'Si' -> 'Silicon'. Returns None if unknown."""
    return SYMBOL_TO_NAME.get(symbol.strip().capitalize())


def round_sig(x: float, sig: int) -> float:
    """Round ``x`` to ``sig`` significant figures."""
    if x == 0:
        return 0.0
    return round(x, sig - int(math.floor(math.log10(abs(x)))) - 1)

# Default DOS files for the phase-averaged SiGe scattering layer (Figs. 3-5, S9).
# Each entry pairs a file with the number of atoms in the cell its DOS is computed
# for; read_dos_average divides by that count. Checked against the files: the DOS
# integrates to 6.07, 11.83 and 97.3, i.e. 3 x (2, 4, 32) to within 1.5 %.
SIGE_DOS_FILES_AND_ATOMS = (
    ("SiGe_cubic_dos.dat", 2),
    ("SiGe_hexagonal_dos.dat", 4),
    ("SiGe_monoclinic_dos.dat", 32),
)

DEFAULT_SIGE_DOS_FILES = tuple(name for name, _ in SIGE_DOS_FILES_AND_ATOMS)
DEFAULT_SIGE_DOS_ATOMS = tuple(n for _, n in SIGE_DOS_FILES_AND_ATOMS)


def read_dos_average(
    filenames,
    atom_per_cell=DEFAULT_SIGE_DOS_ATOMS,
    x_start: float = 0.005,
    num_points: int = 110,
    plot_initial: bool = False,
):
    """Read, normalize, interpolate, and average multiple DOS files.

    Each file contains two whitespace-delimited columns: frequency (THz)
    and DOS per unit cell, with optional '#' comment lines. Nonpositive
    frequencies are discarded.

    Each DOS is converted to DOS per atom by dividing by the number of atoms
    in its unit cell. Both the original DOS and normalized DOS datasets are
    independently interpolated onto the same logarithmically spaced
    frequency grid before their respective averages are calculated.

    If plot_initial is True, two side-by-side subplots are produced:
    the original DOS per unit cell and its average, and the normalized
    DOS per atom and its average. Legends include the atom count for
    each dataset.

    Parameters
    ----------
    filenames : sequence of str or Path
        Paths to the DOS files, ordered consistently with atom_per_cell.
    atom_per_cell : sequence of int, optional
        Number of atoms per unit cell for each file, in the same order as
        ``filenames``. Default (2, 4, 32) matches ``default_dos_paths()``
        (cubic F-43m, hexagonal P6_3mc, monoclinic); each file's DOS
        integrates to 3 x its atom count (6.07, 11.83, 97.3).
    x_start : float, optional
        Lower endpoint of the common frequency grid in THz. Default is 0.005.
    num_points : int, optional
        Number of points on the common logarithmic grid. Default is 110.
    plot_initial : bool, optional
        If True, plot before- and after-normalization DOS curves and their
        averages side by side. Default is False.

    Returns
    -------
    freq_common : ndarray, shape (num_points,)
        Common logarithmic frequency grid in THz.
    dos_all : ndarray, shape (n_files, num_points)
        Interpolated DOS curves per atom.
    dos_avg : ndarray, shape (num_points,)
        Mean DOS per atom across files.
    """
    from pathlib import Path

    filenames = list(filenames)
    atom_per_cell = list(atom_per_cell)

    if len(filenames) != len(atom_per_cell):
        raise ValueError(
            "filenames and atom_per_cell must have the same length."
        )
    if not filenames:
        raise ValueError("At least one DOS file is required.")
    if any(
        isinstance(n, (bool, np.bool_))
        or not isinstance(n, (int, np.integer))
        or n <= 0
        for n in atom_per_cell
    ):
        raise ValueError("All atom counts must be positive integers.")
    if x_start <= 0:
        raise ValueError("x_start must be positive.")
    if num_points < 2:
        raise ValueError("num_points must be at least 2.")

    datasets = []
    global_x_max = 0.0

    # Read each file and preserve both original and per-atom DOS.
    for filename, n_atoms in zip(filenames, atom_per_cell):
        x_vals, y_vals = [], []

        with open(filename, "r") as fh:
            for line in fh:
                s = line.strip()

                if not s or s.startswith("#"):
                    continue

                parts = s.split()
                if len(parts) < 2:
                    continue

                try:
                    xv, yv = float(parts[0]), float(parts[1])
                except ValueError:
                    continue

                if np.isfinite(xv) and np.isfinite(yv) and xv > 0:
                    x_vals.append(xv)
                    y_vals.append(yv)

        if not x_vals:
            raise ValueError(
                f"No valid positive-frequency data found in {filename}."
            )

        x = np.asarray(x_vals, dtype=float)
        y_cell = np.asarray(y_vals, dtype=float)

        # Sort frequencies.
        order = np.argsort(x)
        x, y_cell = x[order], y_cell[order]

        # Merge duplicate frequencies by averaging their DOS values.
        x_unique, inverse = np.unique(x, return_inverse=True)
        if len(x_unique) != len(x):
            y_cell = (
                np.bincount(inverse, weights=y_cell)
                / np.bincount(inverse)
            )
            x = x_unique

        y_atom = y_cell / n_atoms

        datasets.append({
            "frequency": x,
            "dos_cell": y_cell,
            "dos_atom": y_atom,
            "filename": Path(filename).stem,
            "atoms": n_atoms,
        })

        global_x_max = max(global_x_max, x.max())

    if x_start >= global_x_max:
        raise ValueError(
            f"x_start ({x_start}) must be smaller than the maximum "
            f"frequency ({global_x_max})."
        )

    # One shared logarithmic frequency grid.
    freq_common = np.logspace(
        np.log10(x_start),
        np.log10(global_x_max),
        num_points,
    )

    # Interpolate original per-cell and normalized per-atom DOS separately.
    dos_cell_all = np.vstack([
        interp1d(
            d["frequency"],
            d["dos_cell"],
            kind="linear",
            bounds_error=False,
            fill_value="extrapolate",
        )(freq_common)
        for d in datasets
    ])

    dos_all = np.vstack([
        interp1d(
            d["frequency"],
            d["dos_atom"],
            kind="linear",
            bounds_error=False,
            fill_value="extrapolate",
        )(freq_common)
        for d in datasets
    ])

    # Both averages are calculated on the same common frequency grid.
    dos_cell_avg = dos_cell_all.mean(axis=0)
    dos_avg = dos_all.mean(axis=0)

    if plot_initial:
        fig, axes = plt.subplots(
            1, 2, figsize=(14, 5), sharex=True
        )

        colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

        for i, d in enumerate(datasets):
            color = colors[i % len(colors)]
            label = f'{d["filename"]} ({d["atoms"]} atoms/cell)'

            axes[0].plot(
                d["frequency"],
                d["dos_cell"],
                color=color,
                alpha=0.8,
                label=label,
            )

            axes[1].plot(
                freq_common,
                dos_all[i],
                color=color,
                alpha=0.8,
                label=label,
            )

        # Average curves.
        axes[0].plot(
            freq_common,
            dos_cell_avg,
            "k--",
            linewidth=2.5,
            label="Average (per cell)",
        )

        axes[1].plot(
            freq_common,
            dos_avg,
            "k--",
            linewidth=2.5,
            label="Average (per atom)",
        )

        axes[0].set_title("Before normalization")
        axes[0].set_ylabel("DOS per unit cell")

        axes[1].set_title("After normalization")
        axes[1].set_ylabel("DOS per atom")

        for ax in axes:
            ax.set_xscale("log")
            ax.set_xlabel("Frequency (THz)")
            ax.grid(True, which="both", alpha=0.25)
            ax.legend(fontsize=8)

        fig.suptitle("SiGe DOS: Before and After Atom-Count Normalization")
        fig.tight_layout()
        plt.show()

    return freq_common, dos_all, dos_avg

def read_dos_average_1(
    dos_files,
    x_start: float = 0.005,
    num_points: int = 110,
    plot_initial: bool = False,
):
    """Read DOS files, convert to DOS per atom, interpolate, and average.

    Parameters
    ----------
    dos_files : sequence of tuple
        (filename, atoms_per_cell) pairs. Each file contains frequency (THz)
        and DOS per unit cell in two whitespace-delimited columns.
    x_start : float, optional
        Lower endpoint of the common logarithmic frequency grid (THz).
        Default is 0.005.
    num_points : int, optional
        Number of points on the common frequency grid. Default is 110.
    plot_initial : bool, optional
        If True, plot the original DOS curves before normalization and
        interpolation. Default is False.

    Returns
    -------
    freq_common : ndarray, shape (num_points,)
        Shared logarithmic frequency grid (THz).
    dos_all : ndarray, shape (n_files, num_points)
        Normalized, interpolated DOS curves (DOS per atom).
    dos_avg : ndarray, shape (num_points,)
        Pointwise arithmetic mean DOS (DOS per atom).

    Notes
    -----
    Each DOS is normalized using DOS_per_atom = DOS_per_cell / atoms_per_cell.
    Each dataset is independently interpolated onto the same frequency grid
    before averaging. Linear extrapolation is used outside original ranges.
    """

    if not dos_files:
        raise ValueError("dos_files must contain at least one DOS file.")
    if x_start <= 0:
        raise ValueError("x_start must be positive.")
    if num_points < 2:
        raise ValueError("num_points must be at least 2.")

    datasets = []
    global_x_max = 0.0

    for filename, atoms_per_cell in dos_files:
        if (
            isinstance(atoms_per_cell, bool)
            or not isinstance(atoms_per_cell, (int, np.integer))
            or atoms_per_cell <= 0
        ):
            raise ValueError(
                f"atoms_per_cell must be a positive integer for {filename}."
            )

        x_vals, y_vals = [], []

        with open(filename, "r") as fh:
            for line in fh:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue

                parts = s.split()
                if len(parts) < 2:
                    continue

                try:
                    xv, yv = float(parts[0]), float(parts[1])
                except ValueError:
                    continue

                if np.isfinite(xv) and np.isfinite(yv) and xv > 0:
                    x_vals.append(xv)
                    y_vals.append(yv)

        if not x_vals:
            raise ValueError(
                f"No valid positive-frequency DOS data found in {filename}."
            )

        x = np.asarray(x_vals, dtype=float)
        y = np.asarray(y_vals, dtype=float)

        order = np.argsort(x)
        x, y = x[order], y[order]

        # Merge duplicate frequencies by averaging their DOS values.
        x_unique, inverse = np.unique(x, return_inverse=True)
        if len(x_unique) != len(x):
            y = np.bincount(inverse, weights=y) / np.bincount(inverse)
            x = x_unique

        # Keep original data for plotting and normalize for averaging.
        y_original = y.copy()
        y_per_atom = y_original / atoms_per_cell

        datasets.append((x, y_original, y_per_atom, str(filename)))
        global_x_max = max(global_x_max, x.max())

    if x_start >= global_x_max:
        raise ValueError(
            f"x_start ({x_start}) must be smaller than the maximum "
            f"frequency ({global_x_max})."
        )

    if plot_initial:
        fig, ax = plt.subplots(figsize=(8, 5))

        for x, y_original, _, filename in datasets:
            ax.plot(x, y_original, label=Path(filename).stem)

        ax.set_xlabel("Frequency (THz)")
        ax.set_ylabel("DOS per unit cell")
        ax.set_title("Initial DOS curves")
        ax.set_xscale("log")
        ax.legend()
        ax.grid(True, which="both", alpha=0.25)
        fig.tight_layout()
        plt.show()

    # One shared frequency grid for all datasets.
    freq_common = np.logspace(
        np.log10(x_start),
        np.log10(global_x_max),
        num_points,
    )

    # Interpolate each normalized dataset independently onto the shared grid.
    dos_all = np.vstack([
        interp1d(
            x,
            y_per_atom,
            kind="linear",
            bounds_error=False,
            fill_value="extrapolate",
        )(freq_common)
        for x, _, y_per_atom, _ in datasets
    ])

    # Arithmetic mean of DOS per atom at each common frequency.
    dos_avg = dos_all.mean(axis=0)

    return freq_common, dos_all, dos_avg

def truncate_mfp(freq_Hz, mfp_m, dos, max_freq: float = 3e12):
    """Keep only finite, non-negative MFP points below ``max_freq``.

    Parameters
    ----------
    freq_Hz, mfp_m, dos : ndarray
        Frequency (Hz), mean free path (m), and DOS arrays of equal length.
    max_freq : float
        Upper frequency cutoff in Hz. Default 3e12 (3 THz).

    Returns
    -------
    freq_Hz, mfp_m, dos : ndarray
        The three arrays restricted to the valid mask.
    """
    mask = (freq_Hz <= max_freq) & np.isfinite(mfp_m) & (mfp_m >= 0)
    return freq_Hz[mask], mfp_m[mask], dos[mask]


def filter_acoustic_thickness(tau, omega, low, high, max_entries: int = 100):
    """Restrict optical depth ``tau`` to ``[low, high]`` and convert omega->Hz.

    Used when mapping a frequency-dependent optical depth onto the DISORT
    solver: values outside the trusted range are dropped and the result is
    down-sampled to at most ``max_entries`` evenly spaced points.

    Parameters
    ----------
    tau : ndarray
        Optical depth (acoustic thickness) per frequency.
    omega : ndarray
        Angular frequency (rad/s) per frequency.
    low, high : float
        Inclusive bounds on ``tau``.
    max_entries : int
        Maximum number of returned points.

    Returns
    -------
    tau_out : ndarray
        Filtered (and possibly down-sampled) optical depth.
    nu_out : ndarray
        Corresponding linear frequency (Hz).
    """
    tau = np.asarray(tau)
    omega = np.asarray(omega)
    mask = (tau >= low) & (tau <= high)
    tau_f = tau[mask]
    nu_f = omega[mask] / (2 * np.pi)
    if len(tau_f) <= max_entries:
        return tau_f, nu_f
    idx = np.linspace(0, len(tau_f) - 1, max_entries, dtype=int)
    return tau_f[idx], nu_f[idx]



def default_dos_paths(data_dir: str | Path | None = None) -> list[Path]:
    """Absolute paths to the three bundled SiGe DOS files."""
    if data_dir is None:
        data_dir = Path(__file__).resolve().parent.parent / "data"
    data_dir = Path(data_dir)
    return [data_dir / name for name in DEFAULT_SIGE_DOS_FILES]

