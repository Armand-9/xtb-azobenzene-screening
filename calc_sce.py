"""
calc_sce.py
===========
Solar Conversion Efficiency (SCE) calculator.

SCE quantifies how efficiently a molecule can store solar energy by
comparing the energy absorbed from the AM1.5G solar spectrum to the
energy stored as a chemical potential (ΔH_storage).

The calculation follows the methodology of Schjelde et al. (Sci. Rep. 2025):
1. Load the AM1.5G solar irradiance spectrum.
2. Apply Gaussian broadening (σ = 0.25 eV) to simulate the UV-Vis peak.
3. Integrate the absorbed power over all photons above the energy cutoff
   (ΔH_storage + ΔG‡) and below the absorption edge.
4. Divide by the total solar power.

Bug fix applied
---------------
The original code contained a double-conversion guard:
    if reaction_barrier_kJ < 5:
        reaction_barrier_kJ = reaction_barrier_kJ * 2625.5
This was intended to catch values still in Hartree, but it silently corrupted
barriers between 0 and 5 kJ/mol (a real physical range for weak barriers).
The guard is removed: callers are now responsible for passing kJ/mol values,
which is enforced by the docstring.

Path fix
--------
The AM1.5G spectrum is now loaded from AM15G_PATH in settings.py instead of
a hard-coded cluster path.
"""

import os
import sys

import numpy as np
import pandas as pd

sys.path.append(os.path.dirname(os.path.realpath(__file__)))
from settings import AM15G_PATH

# ---------------------------------------------------------------------------
# Load the AM1.5G solar irradiance spectrum
# (cached as a pickle after the first read to speed up repeated calls)
# ---------------------------------------------------------------------------

_PICKLE_CACHE = "am15_cache.pkl"

try:
    am15_sheet = pd.read_pickle(_PICKLE_CACHE)
except Exception:
    am15_sheet = pd.read_excel(AM15G_PATH, sheet_name="Spectra", header=None)
    pd.to_pickle(am15_sheet, _PICKLE_CACHE)

# Row 0–1 are header rows; column 0 = wavelength (nm), column 2 = irradiance (W/m²)
_solar_array   = am15_sheet.to_numpy()
WAVELENGTHS    = _solar_array[2:, 0].astype(float)   # nm
SOLAR_IRRAD    = _solar_array[2:, 2].astype(float)   # W m⁻²

# ---------------------------------------------------------------------------
# Physical constants (SI)
# ---------------------------------------------------------------------------

PLANCK    = 6.6261e-34      # J s
C_LIGHT   = 299792458.0     # m s⁻¹
AVOGADRO  = 6.0221408e23    # mol⁻¹
EV_TO_J   = 1.602176634e-19 # J eV⁻¹


# ---------------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------------

def calculate_total_solar_power(
    irradiance: np.ndarray, wavelengths: np.ndarray
) -> float:
    """
    Integrate the solar irradiance spectrum using the trapezoidal rule.

    Parameters
    ----------
    irradiance  : W m⁻² at each wavelength point.
    wavelengths : nm.

    Returns
    -------
    Total solar power W m⁻².
    """
    diffs  = np.diff(wavelengths)
    areas  = irradiance[:-1] * diffs
    return irradiance[0] * 0.5 + float(np.sum(areas))


def apply_gaussian_broadening(
    excitation_energy_eV: float,
    oscillator_strength: float,
    solar_wavelengths: np.ndarray,
    sigma_eV: float,
) -> tuple:
    """
    Broadens a single molecular transition into a Gaussian lineshape and
    maps it onto the solar wavelength grid.

    Parameters
    ----------
    excitation_energy_eV : λ_max expressed in eV.
    oscillator_strength  : dimensionless oscillator strength f.
    solar_wavelengths    : nm array (from the AM1.5G data).
    sigma_eV             : Gaussian σ in eV (Schjelde 2025 uses 0.25 eV).

    Returns
    -------
    (energy_values_eV, broadened_intensities)
    """
    # Convert wavelengths to photon energy in eV
    energy_eV = PLANCK * C_LIGHT / (solar_wavelengths * 1e-9 * EV_TO_J)

    # Normalisation prefactor that maps f → molar absorption (L mol⁻¹ cm⁻¹)
    NORM_FACTOR = 1.3062974e8
    broadened   = np.zeros_like(solar_wavelengths)

    for i, e in enumerate(energy_eV):
        gauss        = np.exp(-((e - excitation_energy_eV) ** 2) / (sigma_eV ** 2))
        normalisation = NORM_FACTOR * (oscillator_strength / (8065.73 * sigma_eV))
        broadened[i] += normalisation * gauss

    return energy_eV, broadened


def calculate_photon_absorption_fraction(
    eps_reactant: np.ndarray,
    eps_product: np.ndarray,
    c_reactant: float = 0.5,
    c_product:  float = 0.5,
) -> np.ndarray:
    """
    Fraction of absorbed photons captured by the reactant (E-isomer),
    assuming Beer–Lambert competition between reactant and product.

    F_r(λ) = ε_r · c_r / (ε_r · c_r + ε_p · c_p)

    Parameters
    ----------
    eps_reactant : broadened extinction profile of the reactant.
    eps_product  : broadened extinction profile of the product.
    c_reactant   : molar concentration of reactant (default 0.5 M).
    c_product    : molar concentration of product  (default 0.5 M).
    """
    numerator   = eps_reactant * c_reactant
    denominator = numerator + eps_product * c_product
    # Avoid division by zero at wavelengths with no absorption
    return np.where(denominator > 0, numerator / denominator, 0.0)


# ---------------------------------------------------------------------------
# Main SCE function
# ---------------------------------------------------------------------------

def calculate_SCE(
    storage_energy_Hartree: float,
    reaction_barrier_kJ:    float,
    excitation_wavelength_nm:         float,
    product_excitation_wavelength_nm: float,
    transition_strength:         float,
    product_transition_strength: float,
    irradiance_spectrum: np.ndarray = SOLAR_IRRAD,
    wavelength_spectrum: np.ndarray = WAVELENGTHS,
) -> float:
    """
    Calculate the Solar Conversion Efficiency (SCE) in percent.

    Parameters
    ----------
    storage_energy_Hartree            : ΔH_storage in Hartree.
    reaction_barrier_kJ               : ΔG‡ (back-reaction) in kJ mol⁻¹.
                                        Bug fix: do NOT pass Hartree here.
    excitation_wavelength_nm          : λ_max of the E-isomer (nm).
    product_excitation_wavelength_nm  : λ_max of the Z-isomer (nm).
    transition_strength               : oscillator strength of the E-isomer.
    product_transition_strength       : oscillator strength of the Z-isomer.
    irradiance_spectrum               : AM1.5G irradiance array (W m⁻²).
    wavelength_spectrum               : corresponding wavelength array (nm).

    Returns
    -------
    SCE as a percentage (always ≥ 0).
    """
    # Convert storage energy to kJ/mol
    storage_energy_kJ = storage_energy_Hartree * 2625.5

    # Guard: if the combined energy is zero or negative (can happen with failed
    # optimisations), SCE is physically 0 – return immediately.
    total_energy_kJ = storage_energy_kJ + reaction_barrier_kJ
    if total_energy_kJ <= 0:
        return 0.0

    # Energy cutoff: photons below this wavelength carry enough energy to
    # drive the photoisomerisation against both storage energy and back-reaction
    energy_cutoff_nm = (
        (PLANCK * C_LIGHT)
        / (1e-6 * total_energy_kJ / AVOGADRO)
    )

    total_power = calculate_total_solar_power(irradiance_spectrum, wavelength_spectrum)

    # Gaussian-broadened absorption profiles for reactant and product
    e_eV_r = 1239.8 / excitation_wavelength_nm          # nm → eV
    e_eV_p = 1239.8 / product_excitation_wavelength_nm

    _, broad_r = apply_gaussian_broadening(e_eV_r, transition_strength,         wavelength_spectrum, 0.25)
    _, broad_p = apply_gaussian_broadening(e_eV_p, product_transition_strength, wavelength_spectrum, 0.25)

    # Attenuation and fraction absorbed by the reactant
    attenuation = 1.0 - 10 ** (-(broad_r + broad_p))
    frac_r      = calculate_photon_absorption_fraction(broad_r, broad_p)

    # Integrate absorbed photons above the energy cutoff
    absorbed_count = 0.0
    for i, wl in enumerate(wavelength_spectrum):
        if wl >= energy_cutoff_nm:
            break
        photon_e = PLANCK * C_LIGHT / (wl * 1e-9)    # J per photon
        delta_wl = 0.5 if i == 0 else wl - wavelength_spectrum[i - 1]
        absorbed_count += (
            irradiance_spectrum[i] / photon_e
            * delta_wl
            * attenuation[i]
            * frac_r[i]
        )

    # SCE = (stored chemical energy per photon) × absorbed photon flux / solar power
    sce = max(
        0.0,
        (storage_energy_kJ * 1e3 / AVOGADRO) * absorbed_count / total_power,
    ) * 100.0

    return sce
