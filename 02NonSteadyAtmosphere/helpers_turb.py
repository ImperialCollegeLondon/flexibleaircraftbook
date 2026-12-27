"""Shared turbulence fields helper functions for Chapter 2 notebooks.

This module provides functions to generate turbulent spectra in *Dynamics of
Flexible Aircraft* (Palacios & Cesnik, Cambridge University Press, 2023). It
depends on ``numpy`` and ``scipy``.

Input conventions
------------------
All functions are written in terms of wavenumber (kappa). For a vehicle moving at constant velocity V, these functions return the frequency spectrum with kappa=omega/V. The resulting PSD needs to be multiplied by 1/V to obtain the correct frequency-domain PSD of the turbulent velocity field. Example

    >>> import numpy as np
    >>> from helpers_turb import vonKarman_w
    >>> Vinf = 100.0
    >>> c = 1.0
    >>> kappa = np.linspace(0.01, 10, 100)
    >>> omega = kappa * Vinf
    >>> k = (omega * c) / (2 * Vinf)   # reduced frequency
    >>> lturb = 1.0
    >>> sigma_w = 0.1
    # PSD in wavenumber domain:
    >>> hatS_v = vonKarman_w(kappa, lturb, sigma_w)
    # PSD in frequency domain:
    >>> S_v = (1.0 / Vinf) * vonKarman_w(omega / Vinf, lturb, sigma_w)
    # PSD in reduced-frequency domain:
    >>> S_v_red = (2.0 / c) * vonKarman_w(k / (c / 2), lturb, sigma_w)


Inputs for all functions are:
----------------------------
    kappa : array_like
        Wavenumber array (rad/m).
    lturb : float
        Turbulence length scale.
    sigma_w : float, optional
        Turbulence intensity (default ``1.0``).

    Return
    -------
    S_v : ndarray
        Power Spectral Density of the background turbulent velocity field along the given direction.
"""

import numpy as np
from scipy import special      # Needed for Gamma function.

__all__ = [
    "vonKarman_w",
    "vonKarman_u",
    "Dryden_w",
    "Dryden_u",
]

_A_KARMAN = float(special.gamma(1.0 / 3.0) / (np.sqrt(np.pi) * special.gamma(5.0 / 6.0)))  # ~1.339


def vonKarman_w(kappa, lturb, sigma_w=1.0):
    """Evaluate the Power Spectral Density of von Karman turbulence for the
    transverse (vertical) direction.
    """
    kappa = np.asarray(kappa, dtype=float)
    ak2 = (_A_KARMAN * lturb * kappa) ** 2
    return (sigma_w ** 2) * (lturb / np.pi) * (
        (1.0 + (8.0 / 3.0) * ak2) / (1.0 + ak2) ** (11.0 / 6.0)
    )


def vonKarman_u(kappa, lturb, sigma_w=1.0):
    """Evaluate the Power Spectral Density of von Karman turbulence model for the
    longitudinal (horizontal) direction along the flow.
    """
    kappa = np.asarray(kappa, dtype=float)
    ak2 = (_A_KARMAN * lturb * kappa) ** 2
    return (sigma_w ** 2) * (2.0 * lturb / np.pi) * (
        1.0 / (1.0 + ak2) ** (5.0 / 6.0)
    )


def Dryden_w(kappa, lturb, sigma_w=1.0):
    """Evaluate the Power Spectral Density of Dryden turbulence model for the
    transverse (vertical) direction to the flow.
    """
    kappa = np.asarray(kappa, dtype=float)
    lk2 = (lturb * kappa) ** 2
    return (sigma_w ** 2) * (lturb / np.pi) * (
        (1.0 + 3.0 * lk2) / (1.0 + lk2) ** 2
    )


def Dryden_u(kappa, lturb, sigma_w=1.0):
    """Evaluate the Power Spectral Density of Dryden turbulence model for the
    longitudinal (horizontal) direction along the flow.
    """
    kappa = np.asarray(kappa, dtype=float)
    lk2 = (lturb * kappa) ** 2
    return (sigma_w ** 2) * (2.0 * lturb / np.pi) * (
        1.0 / (1.0 + lk2)
    )

#eof
