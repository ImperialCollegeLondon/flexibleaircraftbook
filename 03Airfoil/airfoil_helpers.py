"""Shared unsteady thin-airfoil helper functions for Chapter 3 notebooks.

This module provides Python translations of the reusable MATLAB routines in
``03Airfoil/`` from *Dynamics of Flexible Aircraft* (Palacios & Cesnik,
Cambridge University Press, 2023). It depends only on ``numpy`` and ``scipy``
(replacing MATLAB's proprietary ``fitmagfrd`` and symbolic pole/zero
conversion with constrained variable-projection fitting).

Non-dimensional conventions
---------------------------
All functions operate in reduced frequency and reduced time:

- Reduced frequency:  ``k = omega * c / (2 * V_inf)``  (with ``k >= 0``),
  where ``omega`` is angular frequency, ``c`` is chord, and ``V_inf`` is
  freestream airspeed.
- Reduced time:       ``s = 2 * V_inf * t / c``  (chord lengths of travel in
  semi-chords).
- Laplace variable:   ``p = i * k`` along the imaginary axis for harmonic
  motion (so a pole at ``p = -b_j`` with ``b_j > 0`` is asymptotically stable).

MATLAB-to-Python mapping
------------------------
- ``theodorsen.m``      -> :func:`theodorsen`
- ``sears.m``           -> :func:`sears`
- ``theodorsen_ajbj.m`` -> :func:`theodorsen_ajbj`
- ``sears_ajbj.m``      -> :func:`sears_ajbj`
- ``theodorsen_rfa.m``  -> :func:`theodorsen_rfa`
- ``sears_rfa.m``       -> :func:`sears_rfa`

Additional Python utilities:

- :func:`fit_jones_rfa`  : general Jones-form rational-function fitter
- :func:`eval_jones_rfa` : evaluate a fitted Jones-form RFA at frequencies ``k``
- :func:`jones_to_ss`    : convert ``(a, b)`` coefficients to ``scipy.signal.StateSpace``

Quick example
-------------
>>> import numpy as np
>>> from scipy import signal
>>> from airfoil_helpers import theodorsen, theodorsen_ajbj, theodorsen_rfa
>>> k = np.linspace(0.0, 2.0, 5)
>>> C_exact = theodorsen(k)             # Analytical Theodorsen values C(ik)
>>> a, b = theodorsen_ajbj(4)           # 4-state RFA coefficients (sum(a) = 0.5)
>>> sys_C = theodorsen_rfa(4)           # State-space model (feedthrough D = 0.5)
>>> s_vec, phi = signal.step(sys_C)     # Step response ~ Wagner function phi(s)
"""

import numpy as np
from scipy import optimize, signal, special

__all__ = [
    "theodorsen",
    "sears",
    "fit_jones_rfa",
    "theodorsen_ajbj",
    "sears_ajbj",
    "eval_jones_rfa",
    "jones_to_ss",
    "theodorsen_rfa",
    "sears_rfa",
]


def theodorsen(k):
    """Evaluate Theodorsen's lift deficiency function C(ik) analytically.

    Theodorsen's function captures the attenuation and phase lag of the
    circulatory lift on a thin flat plate undergoing harmonic pitch/plunge
    motion due to vorticity shed into the wake.

    Parameters
    ----------
    k : float or array_like
        Non-negative reduced frequency ``k = omega * c / (2 * V_inf)``.

    Returns
    -------
    complex or numpy.ndarray
        Complex value(s) of ``C(ik)``. Returns a Python/NumPy scalar if ``k``
        is scalar, otherwise a 1-D/N-D complex array matching ``k``.

    Notes
    -----
    For ``k > 0``, in terms of modified Bessel functions of the second kind:

    .. math::
        C(ik) = \\frac{K_1(ik)}{K_0(ik) + K_1(ik)}.

    Key asymptotic limits:

    - Steady limit (``k = 0``): ``C(0) = 1`` (full quasi-steady lift).
    - High-frequency limit (``k -> inf``): ``C(ik) -> 0.5`` (half the
      quasi-steady circulatory lift, zero phase lag).
    """
    # Convert input to at least a 1-D float array so scalar and array paths share code.
    k_arr = np.atleast_1d(np.asarray(k, dtype=float))
    if np.any(k_arr < 0):
        raise ValueError("Input reduced frequency k must be non-negative.")

    # Initialize with 1+0j so k == 0 automatically gets the exact steady limit C(0) = 1.
    out = np.ones_like(k_arr, dtype=complex)
    out[np.isnan(k_arr)] = np.nan
    m = k_arr > 0
    km = k_arr[m]

    # Evaluate K_0(ik) and K_1(ik) only at k > 0 (K_n has a singularity at 0).
    k0 = special.kv(0, 1j * km)
    k1 = special.kv(1, 1j * km)
    out[m] = k1 / (k0 + k1)

    # Preserve scalar return type when a scalar reduced frequency was passed in.
    return out[0] if np.ndim(k) == 0 else out


def sears(k):
    """Evaluate Sears's gust lift function S_0(ik) about the leading edge.

    Sears's function relates the amplitude and phase of a sinusoidal vertical
    gust passing the airfoil leading edge to the resulting unsteady lift on a
    rigid thin flat plate.

    Parameters
    ----------
    k : float or array_like
        Non-negative reduced frequency ``k = omega * c / (2 * V_inf)``.

    Returns
    -------
    complex or numpy.ndarray
        Complex value(s) of ``S_0(ik)`` referenced to the leading edge.
        Returns a scalar if ``k`` is scalar, otherwise a complex array.

    Notes
    -----
    For ``k > 0``, referenced to the leading edge (note the ``exp(-ik)`` shift
    relative to the mid-chord Sears function):

    .. math::
        S_0(ik) = \\frac{e^{-ik}}{ik \\left[K_0(ik) + K_1(ik)\\right]}.

    Key asymptotic limits:

    - Steady limit (``k = 0``): ``S_0(0) = 1``.
    - High-frequency limit (``k -> inf``): ``S_0(ik) -> 0``.
    """
    # Convert input to at least a 1-D float array so scalar and array paths share code.
    k_arr = np.atleast_1d(np.asarray(k, dtype=float))
    if np.any(k_arr < 0):
        raise ValueError("Input reduced frequency k must be non-negative.")

    # Initialize with 1+0j so k == 0 automatically gets the exact steady limit S_0(0) = 1.
    out = np.ones_like(k_arr, dtype=complex)
    out[np.isnan(k_arr)] = np.nan
    m = k_arr > 0
    km = k_arr[m]

    # Evaluate only for k > 0 to avoid division by zero and Bessel singularity at k = 0.
    k0 = special.kv(0, 1j * km)
    k1 = special.kv(1, 1j * km)
    out[m] = np.exp(-1j * km) / (1j * km * (k0 + k1))

    # Preserve scalar return type when a scalar reduced frequency was passed in.
    return out[0] if np.ndim(k) == 0 else out


def fit_jones_rfa(k, H, Na, sum_a=None, weights=None):
    """Fit a Jones-form rational-function approximation (RFA) to frequency data.

    Approximates a complex frequency-response function ``H(ik)`` by the
    rational sum of first-order aerodynamic lag terms (generalized Jones form):

    .. math::
        H(ik) \\approx 1 - \\sum_{j=1}^{N_a} \\frac{a_j (ik)}{b_j + ik}, \\qquad b_j > 0.

    Requiring ``b_j > 0`` places every pole at ``p = -b_j`` in the open
    left-half plane, guaranteeing an asymptotically stable state-space model.

    Parameters
    ----------
    k : array_like, shape (M,)
        Reduced frequencies where ``H`` is sampled.
    H : array_like, shape (M,)
        Complex target frequency-response values ``H(ik)``.
    Na : int
        Number of aerodynamic lag states (poles).
    sum_a : float or None, optional
        If provided, enforces the exact high-frequency constraint
        ``sum(a_j) = sum_a`` so ``H(ik) -> 1 - sum_a`` as ``k -> inf``:
        use ``0.5`` for Theodorsen (``C -> 0.5``) and ``1.0`` for Sears
        (``S_0 -> 0``). If ``None``, all ``a_j`` are unconstrained.
    weights : array_like, shape (M,) or None, optional
        Non-negative frequency weights applied to the squared error (larger
        weights tighten the fit in that frequency band). Defaults to uniform
        weights of 1.

    Returns
    -------
    a : numpy.ndarray, shape (Na,)
        Numerator lag weights ``a_j``, ordered to match ascending ``b_j``.
    b : numpy.ndarray, shape (Na,)
        Positive lag pole magnitudes ``b_j`` sorted in ascending order.

    Notes
    -----
    This replaces MATLAB's proprietary ``fitmagfrd`` + symbolic pole/zero
    conversion using **variable projection**:

    1. The poles are parameterized as ``b = exp(log_b)`` so they remain
       strictly positive during unconstrained-style optimization.
    2. For any trial vector of poles ``b``, the model is *linear* in ``a``.
       The inner helper ``solve_a(b)`` finds the optimal ``a`` analytically
       via weighted linear least squares (substituting out the last entry
       ``a[-1] = sum_a - sum(a[:-1])`` whenever ``sum_a`` is fixed).
    3. The outer ``scipy.optimize.least_squares`` call only searches over the
       ``Na`` log-poles ``log_b`` using the trust-region reflective solver.
    """
    if not isinstance(Na, (int, np.integer)) or Na < 1:
        raise ValueError("Na must be a positive integer.")

    k = np.asarray(k, dtype=float)
    H = np.asarray(H, dtype=complex)
    s = 1j * k

    # Use sqrt(weights) because least_squares minimizes the sum of squared residuals.
    sw = np.ones_like(k) if weights is None else np.sqrt(np.asarray(weights, dtype=float))

    # Rearrange H(ik) ~= 1 - sum a_j * s / (b_j + s) into target = sum a_j * s / (b_j + s).
    target = 1.0 - H

    def solve_a(Phi):
        if sum_a is None:
            # Stack real and imaginary parts to solve a real linear least-squares system.
            M = np.vstack([sw[:, None] * Phi.real, sw[:, None] * Phi.imag])
            rhs = np.concatenate([sw * target.real, sw * target.imag])
            a, *_ = np.linalg.lstsq(M, rhs, rcond=None)
            return a

        # Enforce sum(a_j) = sum_a by eliminating the last coefficient:
        #   a[-1] = sum_a - sum(a[:-1])
        #   Phi @ a = (Phi[:, :-1] - Phi[:, -1:]) @ a[:-1] + sum_a * Phi[:, -1]
        if Na == 1:
            return np.array([sum_a], dtype=float)
        Phi_red = Phi[:, :-1] - Phi[:, -1:]
        rhs_c = target - sum_a * Phi[:, -1]
        M = np.vstack([sw[:, None] * Phi_red.real, sw[:, None] * Phi_red.imag])
        rhs = np.concatenate([sw * rhs_c.real, sw * rhs_c.imag])
        a_red, *_ = np.linalg.lstsq(M, rhs, rcond=None)
        return np.append(a_red, sum_a - np.sum(a_red))

    def residual(log_b):
        # Exponentiate to enforce b_j > 0 (all poles strictly in the left-half plane).
        b = np.exp(log_b)
        Phi = s[:, None] / (b[None, :] + s[:, None])
        a = solve_a(Phi)
        err = (Phi @ a) - target
        return np.concatenate([sw * err.real, sw * err.imag])

    # Spread initial poles geometrically across typical wake/gust time scales.
    b0 = np.geomspace(0.02, 2.5 if Na <= 4 else 15.0, Na)
    res = optimize.least_squares(
        residual, np.log(b0), method="trf", bounds=(-8.0, 6.0), max_nfev=2000
    )

    # Recover optimal (a, b) and sort from slowest lag (smallest b) to fastest lag.
    b = np.exp(res.x)
    Phi = s[:, None] / (b[None, :] + s[:, None])
    a = solve_a(Phi)
    idx = np.argsort(b)
    return a[idx], b[idx]


def theodorsen_ajbj(Na):
    """Compute Jones-form RFA coefficients ``(a, b)`` for Theodorsen's C(ik).

    Parameters
    ----------
    Na : int
        Number of aerodynamic lag states (e.g. ``2`` or ``4``).

    Returns
    -------
    a : numpy.ndarray, shape (Na,)
        Lag weights satisfying ``sum(a) = 0.5`` exactly (matching ``C -> 0.5``
        as ``k -> inf``).
    b : numpy.ndarray, shape (Na,)
        Positive lag pole magnitudes sorted ascending.

    Notes
    -----
    Mirrors the frequency grid and weighting of ``03Airfoil/theodorsen_rfa.m``:
    samples ``k = 0:0.01:5`` plus an anchor point at ``k = 100``, and applies
    a ``100x`` weight for ``k < 1`` where incompressible thin-airfoil theory
    is most accurate and aeroelastic coupling is strongest.
    """
    deltak = 0.01
    k = np.concatenate([np.arange(0.0, 5.0 + 0.5 * deltak, deltak), [100.0]])
    w = np.ones_like(k)
    w[k < 1.0] = 100.0  # Prioritize accuracy in the low-reduced-frequency range.
    # Enforce sum(a) = 0.5 so the high-frequency asymptote 1 - sum(a) = 0.5 is exact.
    return fit_jones_rfa(k, theodorsen(k), Na, sum_a=0.5, weights=w)


def sears_ajbj(Na):
    """Compute Jones-form RFA coefficients ``(a, b)`` for Sears's S_0(ik).

    Parameters
    ----------
    Na : int
        Number of gust aerodynamic lag states (e.g. ``2``, ``4``, or ``5``).

    Returns
    -------
    a : numpy.ndarray, shape (Na,)
        Lag weights satisfying ``sum(a) = 1.0`` exactly (matching ``S_0 -> 0``
        as ``k -> inf``).
    b : numpy.ndarray, shape (Na,)
        Positive lag pole magnitudes sorted ascending.

    Notes
    -----
    Mirrors the frequency grid and weighting of ``03Airfoil/sears_rfa.m``:
    fine sampling on ``k in [0, 5)`` (step ``0.005``) plus coarser high-frequency
    tail ``k in [5, 50]`` (step ``0.1``) to capture the decay toward zero, with
    a ``100x`` weight for ``k < 1``.
    """
    deltak = 0.005
    k = np.concatenate([
        np.arange(0.0, 5.0, deltak),
        np.arange(5.0, 50.0 + 10.0 * deltak, deltak * 20.0),
    ])
    w = np.ones_like(k)
    w[k < 1.0] = 100.0  # Prioritize accuracy in the low-reduced-frequency range.
    # Enforce sum(a) = 1.0 so the high-frequency asymptote 1 - sum(a) = 0.0 is exact.
    return fit_jones_rfa(k, sears(k), Na, sum_a=1.0, weights=w)


def eval_jones_rfa(a, b, k):
    """Evaluate a Jones-form RFA on an array of reduced frequencies.

    Computes:

    .. math::
        H_{\\mathrm{RFA}}(ik) = 1 - \\sum_{j=1}^{N_a} \\frac{a_j (ik)}{b_j + ik}.

    Parameters
    ----------
    a : array_like, shape (Na,)
        Lag weights ``a_j``.
    b : array_like, shape (Na,)
        Positive lag pole magnitudes ``b_j``.
    k : float or array_like
        Reduced frequency value(s) at which to evaluate the RFA.

    Returns
    -------
    complex or numpy.ndarray
        Complex frequency-response value(s). Returns a scalar if ``k`` is
        scalar, otherwise a complex array matching the shape of ``k``.
    """
    a_arr = np.asarray(a, dtype=float).ravel()
    b_arr = np.asarray(b, dtype=float).ravel()
    if a_arr.shape != b_arr.shape:
        raise ValueError("a and b must have the same length.")
    k_arr = np.atleast_1d(np.asarray(k, dtype=float))
    s = 1j * k_arr
    shape_ab = (-1,) + (1,) * k_arr.ndim
    out = 1.0 - np.sum(
        a_arr.reshape(shape_ab) * s[None, ...] / (b_arr.reshape(shape_ab) + s[None, ...]),
        axis=0,
    )
    return out[0] if np.ndim(k) == 0 else out


def jones_to_ss(a, b, D_val=None):
    """Convert Jones-form RFA coefficients to a continuous-time state-space model.

    Uses the partial-fraction identity:

    .. math::
        1 - \\sum_{j=1}^{N_a} \\frac{a_j p}{b_j + p}
        = \\left(1 - \\sum_{j=1}^{N_a} a_j\\right)
          + \\sum_{j=1}^{N_a} \\frac{a_j b_j}{p + b_j}
        = D + C (p I - A)^{-1} B

    with diagonal state matrix ``A = diag(-b)``, input matrix ``B = ones(Na, 1)``,
    output matrix ``C = [a_1 b_1, ..., a_Na b_Na]``, and feedthrough ``D = D_val``
    (which equals ``1 - sum(a)`` when ``sum(a)`` is constrained).

    Parameters
    ----------
    a : array_like, shape (Na,)
        Lag weights ``a_j``.
    b : array_like, shape (Na,)
        Positive lag pole magnitudes ``b_j``.
    D_val : float or None, optional
        Direct feedthrough scalar ``D`` (use ``0.5`` for Theodorsen and ``0.0``
        for Sears). If ``None`` (default), uses ``1 - sum(a)``.

    Returns
    -------
    scipy.signal.StateSpace
        SISO continuous-time state-space system in reduced time ``s``, ready to
        pass directly into ``scipy.signal.step`` or ``scipy.signal.lsim``.
    """
    a = np.asarray(a, dtype=float).ravel()
    b = np.asarray(b, dtype=float).ravel()
    if a.shape != b.shape:
        raise ValueError("a and b must have the same length.")
    if D_val is None:
        D_val = float(1.0 - np.sum(a))
    Na = len(a)
    A = np.diag(-b)          # Decoupled first-order lag states: dx_j/ds = -b_j x_j + u
    B = np.ones((Na, 1))     # Unit input drives every lag state equally
    C = (a * b)[None, :]     # Weighted sum recovers sum_j (a_j * b_j) / (p + b_j)
    D = np.array([[D_val]])  # High-frequency feedthrough (0.5 for Theodorsen, 0 for Sears)
    return signal.StateSpace(A, B, C, D)


def theodorsen_rfa(Na):
    """Build a state-space RFA of order ``Na`` to Theodorsen's function C(ik).

    Convenience wrapper combining :func:`theodorsen_ajbj` and :func:`jones_to_ss`
    with feedthrough ``D = 0.5`` (matching ``C(ik) -> 0.5`` as ``k -> inf``).
    The returned system's step response approximates the Wagner function
    ``phi(s)``.

    Parameters
    ----------
    Na : int
        Number of aerodynamic lag states.

    Returns
    -------
    scipy.signal.StateSpace
        SISO continuous-time state-space model in reduced time ``s``, compatible
        with ``scipy.signal.step`` and ``scipy.signal.lsim``.
    """
    a, b = theodorsen_ajbj(Na)
    return jones_to_ss(a, b, D_val=0.5)


def sears_rfa(Na):
    """Build a state-space RFA of order ``Na`` to Sears's function S_0(ik).

    Convenience wrapper combining :func:`sears_ajbj` and :func:`jones_to_ss`
    with feedthrough ``D = 0.0`` (matching ``S_0(ik) -> 0`` as ``k -> inf``).
    The returned system's step response approximates the Küssner function
    ``psi(s)``.

    Parameters
    ----------
    Na : int
        Number of gust aerodynamic lag states.

    Returns
    -------
    scipy.signal.StateSpace
        SISO continuous-time state-space model in reduced time ``s``, compatible
        with ``scipy.signal.step`` and ``scipy.signal.lsim``.
    """
    a, b = sears_ajbj(Na)
    return jones_to_ss(a, b, D_val=0.0)
