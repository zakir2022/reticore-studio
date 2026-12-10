# Copyright (C) 2026 Zakir Ullah <https://github.com/zakir2022/reticore-studio>
# SPDX-License-Identifier: AGPL-3.0-or-later
# Licensed under the GNU AGPL with attribution terms (see NOTICE), or under
# a commercial licence from the author (see LICENSING.md).
"""Line shapes, unit conversions and intensity scales used by the figures.

All broadening is done with *area-normalised* line shapes, so a stick of
strength ``a`` keeps area ``a`` whatever the width. Widths are always given
as the full width at half maximum (FWHM), which is what the figures print.
"""

from __future__ import annotations

import math

import numpy as np

HC_EV_NM = 1239.841984          # h c in eV nm
EV_TO_CM1 = 8065.543937         # 1 eV in cm^-1
KB_EV = 8.617333262e-5          # Boltzmann constant, eV/K
HC_K_CM = 1.438776877           # h c / k_B in cm K (second radiation constant)

#: integral of the decadic molar absorption coefficient over wavenumber per unit
#: oscillator strength: f = 4.319e-9 mol L^-1 cm^2 x integral(eps dnu), so
#: integral(eps dnu) = f / 4.319e-9 = 2.315e8 f  L mol^-1 cm^-2.
EPS_PER_F = 1.0 / 4.319e-9

#: an IR intensity A in km/mol is the integrated *natural* absorption
#: coefficient; integral(eps_decadic dnu) [L mol^-1 cm^-2] = 100 A / ln 10.
EPS_PER_KM_MOL = 100.0 / math.log(10.0)


def gaussian(x: np.ndarray, x0: float, fwhm: float) -> np.ndarray:
    """Area-normalised Gaussian with full width at half maximum ``fwhm``."""
    s = fwhm / (2.0 * math.sqrt(2.0 * math.log(2.0)))
    return np.exp(-0.5 * ((x - x0) / s) ** 2) / (s * math.sqrt(2.0 * math.pi))


def lorentzian(x: np.ndarray, x0: float, fwhm: float) -> np.ndarray:
    """Area-normalised Lorentzian with full width at half maximum ``fwhm``."""
    g = fwhm / 2.0
    return (g / math.pi) / ((x - x0) ** 2 + g * g)


SHAPES = {"gaussian": gaussian, "lorentzian": lorentzian}


def broaden(
    grid: np.ndarray, centres, weights, fwhm: float, shape: str = "gaussian"
) -> np.ndarray:
    """Sum of area-normalised peaks on ``grid`` (same units as ``centres`` and ``fwhm``)."""
    if fwhm <= 0:
        raise ValueError("the broadening FWHM must be positive")
    try:
        f = SHAPES[shape]
    except KeyError:
        raise ValueError("line shape must be 'gaussian' or 'lorentzian'") from None
    grid = np.asarray(grid, float)
    y = np.zeros_like(grid)
    for c, w in zip(centres, weights):
        if w:
            y += w * f(grid, float(c), fwhm)
    return y


def ev_to_nm(e):
    return HC_EV_NM / np.asarray(e, float)


def nm_to_ev(nm):
    return HC_EV_NM / np.asarray(nm, float)


def uvvis(
    energies_ev, f_osc, grid_ev: np.ndarray, fwhm_ev: float = 0.3, shape: str = "gaussian"
) -> np.ndarray:
    """Molar absorption coefficient eps (L mol^-1 cm^-1) on an energy grid.

    Each transition contributes ``EPS_PER_F * f`` of area in wavenumber, with a
    line shape of FWHM ``fwhm_ev`` in energy. Broadening is done in energy (the
    physical axis); eps is an intensive quantity, so the same values are
    plotted against wavelength without a Jacobian.
    """
    g = broaden(grid_ev, energies_ev, f_osc, fwhm_ev, shape)  # per eV
    return EPS_PER_F * g / EV_TO_CM1  # per cm^-1


def ir(
    freqs_cm, intens_km_mol, grid_cm: np.ndarray, fwhm_cm: float = 10.0, shape: str = "lorentzian"
) -> np.ndarray:
    """Decadic molar absorption coefficient (L mol^-1 cm^-1) from IR intensities in km/mol."""
    return EPS_PER_KM_MOL * broaden(grid_cm, freqs_cm, intens_km_mol, fwhm_cm, shape)


def raman_intensity(freqs_cm, activities, laser_nm: float = 532.0, T: float = 298.15):
    """Relative Raman scattering cross-sections from Raman activities S_i (A^4/amu).

    I_i is proportional to (nu0 - nu_i)^4 S_i / (nu_i [1 - exp(-h c nu_i / k T)])
    (Polavarapu, J. Phys. Chem. 1990, 94, 8106), with nu0 the laser wavenumber.
    Returned normalised to the strongest band.
    """
    nu = np.asarray(freqs_cm, float)
    s = np.asarray(activities, float)
    nu0 = 1e7 / float(laser_nm)
    ok = nu > 1.0
    out = np.zeros_like(nu)
    out[ok] = (nu0 - nu[ok]) ** 4 * s[ok] / (nu[ok] * (1.0 - np.exp(-HC_K_CM * nu[ok] / float(T))))
    m = out.max() if out.size else 0.0
    return out / m if m > 0 else out


def fwhm_label(fwhm: float, unit: str, shape: str) -> str:
    return f"{shape.capitalize()}, FWHM = {fwhm:g} {unit}"
