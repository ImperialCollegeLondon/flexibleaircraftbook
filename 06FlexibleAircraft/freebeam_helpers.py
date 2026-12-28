"""Shared Euler-Bernoulli free-beam finite-element helpers for Chapter 6.

Provides Python translations of the reusable element and assembly routines in
``06FlexibleAircraft/freebeam/`` from *Dynamics of Flexible Aircraft*
(Palacios & Cesnik, Cambridge University Press, 2023). Uses exact closed-form
polynomial integrals for the Hermite element matrices instead of adaptive
numerical quadrature.

Contents
--------
- :func:`shape`, :func:`shapeder`, :func:`shapeder2` : Hermite shape functions
  and their first and second spatial derivatives (1-based ``n`` in 1..4).
- :func:`Kmat`, :func:`Mxx_e`, :func:`Mrx_e`, :func:`Mpx_e` : exact element
  stiffness and mass-coupling matrices.
- :func:`mod_setup` : assemble global free-free beam matrices and Cholesky
  factor of the constant mass matrix ``M0``.
"""

import numpy as np
from scipy import linalg

__all__ = [
    "shape",
    "shapeder",
    "shapeder2",
    "Kmat",
    "Mrx_e",
    "Mpx_e",
    "Mxx_e",
    "mod_setup",
]


def shape(x, L, n):
    """Euler-Bernoulli Hermite bending element shape function N_n(x) (1-based n in 1..4)."""
    x_arr = np.asarray(x, dtype=float)
    if np.any(x_arr < 0) or np.any(x_arr > L):
        raise ValueError("x out of bounds in shape()")
    if n == 1:
        return 1.0 - 3.0 * x_arr**2 / L**2 + 2.0 * x_arr**3 / L**3
    elif n == 2:
        return x_arr - 2.0 * x_arr**2 / L + x_arr**3 / L**2
    elif n == 3:
        return 3.0 * x_arr**2 / L**2 - 2.0 * x_arr**3 / L**3
    elif n == 4:
        return -x_arr**2 / L + x_arr**3 / L**2
    raise ValueError("n must be 1, 2, 3, or 4")


def shapeder(x, L, n):
    """First derivative of Hermite bending element shape function N_n'(x)."""
    x_arr = np.asarray(x, dtype=float)
    if np.any(x_arr < 0) or np.any(x_arr > L):
        raise ValueError("x out of bounds in shapeder()")
    if n == 1:
        return -6.0 * x_arr / L**2 + 6.0 * x_arr**2 / L**3
    elif n == 2:
        return 1.0 - 4.0 * x_arr / L + 3.0 * x_arr**2 / L**2
    elif n == 3:
        return 6.0 * x_arr / L**2 - 6.0 * x_arr**2 / L**3
    elif n == 4:
        return -2.0 * x_arr / L + 3.0 * x_arr**2 / L**2
    raise ValueError("n must be 1, 2, 3, or 4")


def shapeder2(x, L, n):
    """Second derivative of Hermite bending element shape function N_n''(x)."""
    x_arr = np.asarray(x, dtype=float)
    if np.any(x_arr < 0) or np.any(x_arr > L):
        raise ValueError("x out of bounds in shapeder2()")
    if n == 1:
        return -6.0 / L**2 + 12.0 * x_arr / L**3
    elif n == 2:
        return -4.0 / L + 6.0 * x_arr / L**2
    elif n == 3:
        return 6.0 / L**2 - 12.0 * x_arr / L**3
    elif n == 4:
        return -2.0 / L + 6.0 * x_arr / L**2
    raise ValueError("n must be 1, 2, 3, or 4")


def Kmat(EI, L):
    """Exact element material stiffness matrix for a bending element of length L."""
    return (EI / L**3) * np.array([
        [12.0, 6.0 * L, -12.0, 6.0 * L],
        [6.0 * L, 4.0 * L**2, -6.0 * L, 2.0 * L**2],
        [-12.0, -6.0 * L, 12.0, -6.0 * L],
        [6.0 * L, 2.0 * L**2, -6.0 * L, 4.0 * L**2],
    ])


def Mrx_e(rho, L):
    """Exact element translational-elastic coupling mass vector."""
    return rho * L * np.array([0.5, L / 12.0, 0.5, -L / 12.0])


def Mpx_e(rho, rBP_e, L):
    """Exact element rotational-elastic coupling mass vector."""
    r0 = rBP_e[0]
    dr = rBP_e[1] - rBP_e[0]
    return -rho * L * (
        r0 * np.array([0.5, L / 12.0, 0.5, -L / 12.0])
        + dr * np.array([3.0 / 20.0, L / 30.0, 7.0 / 20.0, -L / 20.0])
    )


def Mxx_e(rho, L):
    """Exact element consistent elastic mass matrix."""
    return (rho * L / 420.0) * np.array([
        [156.0, 22.0 * L, 54.0, -13.0 * L],
        [22.0 * L, 4.0 * L**2, 13.0 * L, -3.0 * L**2],
        [54.0, 13.0 * L, 156.0, -22.0 * L],
        [-13.0 * L, -3.0 * L**2, -22.0 * L, 4.0 * L**2],
    ])


def mod_setup(L, EI, rho_s, N):
    """Assemble global stiffness and mass matrices in quasi-coordinates."""
    rBP = np.linspace(0.0, L, N + 1)
    adofs = slice(2, 2 * (N + 1))  # Active DoFs after clamping root node
    le = L / N

    Kfull = np.zeros((2 * (N + 1), 2 * (N + 1)))
    Ke = Kmat(EI, le)
    for i in range(N):
        sl = slice(2 * i, 2 * (i + 2))
        Kfull[sl, sl] += Ke
    Kss = Kfull[adofs, adofs]
    K0 = np.zeros((2 * N + 3, 2 * N + 3))
    K0[3:, 3:] = Kss

    m = rho_s * L
    rcg = np.array([L / 2.0, 0.0])
    rcgcross = np.array([-rcg[1], rcg[0]])
    IB = (m / 3.0) * L**2

    Mrx_full = np.zeros((2, 2 * (N + 1)))
    Mpx_full = np.zeros((1, 2 * (N + 1)))
    Mxx_full = np.zeros((2 * (N + 1), 2 * (N + 1)))
    mrx_el = Mrx_e(rho_s, le)
    mxx_el = Mxx_e(rho_s, le)
    for i in range(N):
        sl = slice(2 * i, 2 * (i + 2))
        Mrx_full[1, sl] += mrx_el
        Mpx_full[0, sl] += Mpx_e(rho_s, rBP[i : i + 2], le)
        Mxx_full[sl, sl] += mxx_el

    Mrx = Mrx_full[:, adofs]
    Mpx = Mpx_full[:, adofs]
    Mxx = Mxx_full[adofs, adofs]

    M0 = np.block([
        [m * np.eye(2), -m * rcgcross[:, None], Mrx],
        [-m * rcgcross[None, :], np.array([[IB]]), Mpx],
        [Mrx.T, Mpx.T, Mxx],
    ])
    cho_M0 = linalg.cho_factor(M0)
    return {
        "rBP": rBP,
        "Kfull": Kfull,
        "Mxx_full": Mxx_full,
        "Kss": Kss,
        "K0": K0,
        "m": m,
        "rcgcross": rcgcross,
        "IB": IB,
        "Mrx": Mrx,
        "Mpx": Mpx,
        "Mxx": Mxx,
        "M0": M0,
        "cho_M0": cho_M0,
    }
