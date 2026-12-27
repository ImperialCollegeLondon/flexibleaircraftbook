"""Helper functions for the 2D unsteady aerodynamics examples of Chapter 7.

Supports Section 7.2 of *Dynamics of Flexible Aircraft* (Palacios & Cesnik,
CUP, 2023), https://doi.org/10.1017/9781108354868, and is used by
vortex_bode.ipynb, vortex_gust.ipynb and vortex_rom.ipynb.

Contents
    vortex_getsys            : state-space form of the discrete-vortex method.
    eval_dt_frf(_schur)      : frequency response of a discrete-time system.
    discrete_balred_matchdc  : balanced model reduction with matched DC gain.

Conventions
    Lengths are normalized by the chord, and time by the convective time scale (based on the semichord): s = V t/(c/2).
    The wake moves by one panel (1/Nb chords) per time step (ds = 2/Nb).
    Frequencies are reduced frequencies, k = omega (c/2)/V, so z = exp(i k ds).
"""
import warnings
import numpy as np
from scipy import linalg

def vortex_getsys(Nb, Nw, xa):
    """Discrete-time state-space matrices of the 2D discrete-vortex airfoil.

    Python version of vortex_getsys.m. The states are the circulations of all vortices: first the Nb bound ones, from leading to trailing edge, and then the Nw wake ones, from trailing-edge downstream.

    Inputs:
        Nb: number of panels on the airfoil.
        Nw: number of panels in the wake.
        xa: chordwise coordinates of the vortices relative to the reference
            point for moments, in chords. Only the first Nb values are used.

    Outputs (with N = Nb + Nw):
        A (N, N), B (N, Nb), C (2, N), D (2, Nb). State-space aero model.
        Inputs are the normalized upwash at the Nb collocation points. Outputs are the lift and moment coefficients (not divided by 2*pi).

    The upwash takes its value at the end of the time step, that is,
        x(n+1) = A x(n) + B w(n+1),    y(n+1) = C x(n) + D w(n+1).
    """

    # Dissipation factor in the last wake panel. The tabulated values were tunedfor the slowest eigenvalue, in continuous time, to be about -0.001. Other discretizations use the default and have different damping (e.g., -0.0049 for Nb=40, Nw=1200). This makes little difference to most results.
    epsilon = 2.5e-4
    if Nw == Nb * 30:
        if Nb == 100:
            epsilon = 0.2074e-4
        elif Nb == 20:
            epsilon = 1.0193e-4
        elif Nb == 8:
            epsilon = 2.5439e-4
    if Nb == 100:
        if Nw == Nb * 5:
            epsilon = 0.2224e-4
        elif Nw == Nb * 15:
            epsilon = 0.2100e-4
        elif Nw == Nb * 30:
            epsilon = 0.2074e-4
        elif Nw == Nb * 100:
            epsilon = 0.2122e-4
        elif Nw == Nb * 200:
            epsilon = 0.2426e-4
        else:
            epsilon = 0.2e-4

    # Discrete-time state-space equations are first written in descriptor form, i.e., E x(n+1) = F x(n) + G w(n+1), and then rewritten in the regular form x(n+1) = A x(n) + B w(n+1). To speed up the process, we don't the inversion of E directly (as it is done in the matlab version).
     
    # Non-penetration condition at the collocation points, Eq. (7.2):
    #   Kb Gamma_b(n+1) + Kw Gamma_w(n+1) = -w(n+1).
    # Vortices are at 1/4 and collocation points at 3/4 of each panel, so vortex k and point j are (k - j - 1/2)/Nb chords apart. Indices j (column vector) and k (row vector) start at 1, as in the book; only k - j matters.
    N = Nb + Nw
    j_idx = np.arange(1, Nb + 1)[:, None]
    k_idx = np.arange(1, N + 1)[None, :]
    K = Nb / (2.0 * np.pi * (k_idx - j_idx - 0.5))
    Kb, Kw = K[:, :Nb], K[:, Nb:]

    # The wake equations are already explicit, except for the first wake vortex, which depends on Gamma_b(n+1). They are written as
    #   Gamma_w(n+1) = P x(n) - e1 sum(Gamma_b(n+1)), e1 = [1, 0, ..., 0]^T,
    # where the rows of P are:
    #   First: Kutta-Joukowski condition, Eq. (7.2). The circulation shed into the first wake panel balances the change of total bound circulation.
    #   Others: wake convection, Eq. (7.4). Each vortex takes the previous value of its upstream neighbour. The last one also accumulates the vorticity that reaches it, and slowly dissipates it.
    # Substituting them above leaves a system with only the Nb bound vortices,
    #   (Kb - Kw e1 1^T) Gamma_b(n+1) = -Kw P x(n) - w(n+1).
    # P is sparse, so the product Kw P only needs a shift of the columns of Kw.
    KwP = np.zeros((Nb, N))
    KwP[:, :Nb] = Kw[:, :1]
    KwP[:, Nb:N - 1] = Kw[:, 1:]
    KwP[:, N - 1] = (1.0 - epsilon) * Kw[:, -1]
    lu = linalg.lu_factor(Kb - Kw[:, :1])

    # Rows 0 to Nb-1 of the state equation: bound vortices.
    A = np.zeros((N, N))
    B = np.zeros((N, Nb))
    A[:Nb, :] = -linalg.lu_solve(lu, KwP)
    B[:Nb, :] = -linalg.lu_solve(lu, np.eye(Nb))

    # Rows Nb to N-1: wake vortices. First P, and then the contribution of
    # Gamma_b(n+1) to the first wake vortex.
    idx = np.arange(Nb + 1, N)
    A[Nb, :Nb] = 1.0
    A[idx, idx - 1] = 1.0
    A[N - 1, N - 1] = 1.0 - epsilon
    A[Nb, :] -= np.sum(A[:Nb, :], axis=0)
    B[Nb, :] = -np.sum(B[:Nb, :], axis=0)

    # Output equations, y(n) = C x(n) + D u (n), where y includes lift and moment coefficients, Eqs. (7.6) and (7.7). A first-order forward Euler is used for Gamma'.
    C = np.zeros((2, N))
    Y = np.zeros((2, Nb))
    for jj in range(Nb):
        # Lift.
        C[0, jj] = 2.0 - 2.0 * (Nb - jj)
        Y[0, jj] = 2.0 * (Nb - jj)
        # Moment.
        beta = np.sum(xa[jj:Nb])
        C[1, jj] = -2.0 * xa[jj] + 2.0 * beta
        Y[1, jj] = -2.0 * beta

    # Substitute Gamma_b(n+1) using the state equation.
    C = C + Y @ A[:Nb, :]
    D = Y @ B[:Nb, :]
    return A, B, C, D


def eval_dt_frf(A, B, C, D, w, ds):
    """Frequency response of a discrete-time system, H = C (z I - A)^{-1} B + D.

    Inputs:
        A, B, C, D: state-space matrices.
        w: frequencies (scalar or 1D array), with z = exp(i w ds).
        ds: time step.
    Output:
        Complex array H of size (outputs, inputs, frequencies).

    If the Schur factorization of A is already known, use eval_dt_frf_schur.
    """
    T_s, Q_s = linalg.schur(A, output="complex")
    return eval_dt_frf_schur(T_s, Q_s, B, C, D, w, ds)


def eval_dt_frf_schur(T_schur, Q, B, C, D, w, ds):
    """Frequency response from the complex Schur factorization A = Q T Q^H.

    Since Q is unitary, H = (C Q) (z I - T)^{-1} (Q^H B) + D. T is upper
    triangular, so each frequency only needs a back substitution.

    Inputs:
        T_schur, Q: from scipy.linalg.schur(A, output="complex").
        Others, and output, as in eval_dt_frf.
    """
    w = np.atleast_1d(w)
    QtB = Q.conj().T @ B
    CQ = C @ Q
    H = np.zeros((C.shape[0], B.shape[1], len(w)), dtype=complex)

    # Only the diagonal of z I - T changes with frequency, so the matrix is stored
    # once (in Fortran order, to avoid copies in LAPACK) and updated in place.
    diag = np.arange(T_schur.shape[0])
    lam = np.diag(T_schur)
    zI_T = np.array(-T_schur, dtype=complex, order="F")
    for i, wi in enumerate(w):
        zI_T[diag, diag] = np.exp(1j * wi * ds) - lam
        X = linalg.solve_triangular(zI_T, QtB, lower=False, check_finite=False)
        H[:, :, i] = CQ @ X + D
    return H


def discrete_balred_matchdc(A, B, C, D, T_schur, Q, theta_max, orders, n_gl=12):
    """Square-root balanced truncation with matched DC gain.

    Replaces balreal + modred in Matlab. The Gramians are integrated in the
    frequency domain, over the discrete frequencies theta = w ds in
    [0, theta_max]. If theta_max = pi they approximate the standard Gramians;
    if theta_max < pi they are frequency-limited Gramians.

    Inputs:
        A, B, C, D: real state-space matrices of a stable discrete-time system.
        T_schur, Q: complex Schur factorization, A = Q T Q^H.
        theta_max: upper limit of the integrals, 0 < theta_max <= pi.
        orders: list with the orders of the reduced models.
        n_gl: number of Gauss-Legendre points per integration interval.
    Outputs:
        s: Hankel singular values, in descending order. The smallest ones are
           the most affected by the integration error (increase n_gl to check).
        roms: dictionary with the matrices (Ar, Br, Cr, Dr) for each order.

    Stability of the reduced models is not guaranteed, since the Gramians are
    approximate. A warning is given if an unstable model is obtained.
    """
    # Integration intervals. Their size grows by a factor of 4 from theta=0,
    # as the slowest wake dynamics needs a finer resolution at low frequencies.
    edges = [0.0]
    t = 1e-4 * theta_max
    while t < theta_max:
        edges.append(t)
        t *= 4.0
    edges.append(theta_max)

    # Map the Gauss-Legendre points and weights from [-1, 1] to each interval.
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_gl)
    thetas = np.concatenate([0.5 * (b - a) * gl_x + 0.5 * (b + a) for a, b in zip(edges[:-1], edges[1:])])
    weights = np.concatenate([0.5 * (b - a) * gl_w for a, b in zip(edges[:-1], edges[1:])])

    # Low-rank factors of the Gramians, Wc ~ Zc Zc^T and Wo ~ Zo Zo^T, with
    #   Wc = (1/pi) int_0^theta_max Re(Xf Xf^H) dtheta,  Xf = (z I - A)^{-1} B
    #   Wo = (1/pi) int_0^theta_max Re(Yf Yf^H) dtheta,  Yf = (z I - A)^{-H} C^T
    # As Re(X X^H) = Re(X) Re(X)^T + Im(X) Im(X)^T, storing the real and
    # imaginary parts as separate columns gives real factors.
    N = A.shape[0]
    QtB = Q.conj().T @ B
    QtCt = Q.conj().T @ C.T
    Zc_cols, Zo_cols = [], []

    # As in eval_dt_frf_schur, only the diagonal of z I - T is updated.
    diag = np.arange(N)
    lam = np.diag(T_schur)
    zI_T = np.array(-T_schur, dtype=complex, order="F")
    for th, w in zip(thetas, weights):
        zI_T[diag, diag] = np.exp(1j * th) - lam
        scale = np.sqrt(w / np.pi)
        Xf = Q @ linalg.solve_triangular(zI_T, QtB, lower=False, check_finite=False)
        Zc_cols.extend([scale * Xf.real, scale * Xf.imag])
        # trans="C" solves with the conjugate transpose, (z I - T)^H.
        Yf = Q @ linalg.solve_triangular(zI_T, QtCt, trans="C", lower=False, check_finite=False)
        Zo_cols.extend([scale * Yf.real, scale * Yf.imag])

    # The singular values of Zo^T Zc are the Hankel singular values.
    Zc = np.hstack(Zc_cols)
    Zo = np.hstack(Zo_cols)
    U, s, Vt = linalg.svd(Zo.T @ Zc, full_matrices=False)

    # The order is limited by the size of the system and, since the Gramian
    # factors are low rank, by the number of singular values available.
    orders = list(orders)
    r_max = min(N - 1, len(s))
    for r in orders:
        if not 1 <= r <= r_max:
            raise ValueError(f"Reduced order {r} must be between 1 and {r_max}.")

    roms = {}
    for r in orders:
        # Balancing transformation for the r states retained: x_r = Tr x and
        # x ~ Tr_pinv x_r, with Tr @ Tr_pinv = I.
        inv_sqrt_s = 1.0 / np.sqrt(s[:r])
        Tr = (inv_sqrt_s[:, None] * U[:, :r].T) @ Zo.T
        Tr_pinv = Zc @ (Vt[:r, :].T * inv_sqrt_s[None, :])

        # Complement bases via Householder QR (Tr @ V2 = 0, U2.T @ Tr_pinv = 0)
        # for the N-r states to be removed. This avoids balancing them, which
        # would be ill-conditioned due to their very small singular values.
        Q_tr, _ = linalg.qr(Tr.T, mode="full")
        V2 = Q_tr[:, r:]
        Q_tp, _ = linalg.qr(Tr_pinv, mode="full")
        U2 = Q_tp[:, r:]
        W2 = linalg.solve(U2.T @ V2, U2.T)  # Scaled such that W2 @ V2 = I.

        # System in the new coordinates: retained (1) and removed (2) states.
        A11, A12 = Tr @ A @ Tr_pinv, Tr @ A @ V2
        A21, A22 = W2 @ A @ Tr_pinv, W2 @ A @ V2
        B1, B2 = Tr @ B, W2 @ B
        C1, C2 = C @ Tr_pinv, C @ V2

        # Singular perturbation: instead of truncating x2, assume that it is in
        # equilibrium, x2(n+1) = x2(n), which gives
        #   x2 = (I - A22)^{-1} (A21 x1 + B2 u).
        # This is exact in steady state, so it preserves the DC gain.
        I_A22 = np.eye(N - r) - A22
        X_A = linalg.solve(I_A22, A21)
        X_B = linalg.solve(I_A22, B2)
        roms[r] = (A11 + A12 @ X_A, B1 + A12 @ X_B, C1 + C2 @ X_A, D + C2 @ X_B)

        rho = np.max(np.abs(linalg.eigvals(roms[r][0])))
        if rho >= 1.0:
            warnings.warn(f"Reduced model of order {r} is unstable (spectral radius {rho:.4f}). "
                          "Try a lower order or a larger n_gl.", stacklevel=2)
    return s, roms
# eof