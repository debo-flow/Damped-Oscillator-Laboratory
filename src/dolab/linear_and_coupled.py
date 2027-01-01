"""Linear damped/driven oscillator analytical & augmented-energy solvers, resonance curves, and coupled 2-DOF normal modes."""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh


def linear_analytical_solution(
    t: np.ndarray,
    m: float,
    c: float,
    k: float,
    x0: float,
    v0: float,
    F0: float = 0.0,
    omega_d: float = 1.0,
    phase: float = 0.0,
) -> dict[str, Any]:
    """Exact closed-form solution for m x'' + c x' + k x = F0 cos(omega_d t + phase).

    Handles all four homogeneous damping regimes (undamped, underdamped, critically damped,
    overdamped) plus exact undamped secular resonance (zeta = 0, omega_d = omega_0).
    """
    t = np.asarray(t, dtype=np.float64)
    if m <= 0.0 or k <= 0.0 or c < 0.0:
        raise ValueError("Physical parameters must satisfy m > 0, k > 0, c >= 0.")
    if t.ndim != 1 or t.size < 2:
        raise ValueError("Time vector t must be a 1D array with at least 2 points.")

    omega0 = float(np.sqrt(k / m))
    zeta = float(c / (2.0 * np.sqrt(k * m)))
    f0 = F0 / m
    tau = t - t[0]

    secular = bool(F0 != 0.0 and zeta < 1e-12 and abs(omega_d - omega0) < 1e-10 * omega0)
    if F0 == 0.0:
        xp = np.zeros_like(t)
        vp = np.zeros_like(t)
    elif secular:
        xp = (f0 / (2.0 * omega0)) * t * np.sin(omega0 * t + phase)
        vp = (f0 / (2.0 * omega0)) * (
            np.sin(omega0 * t + phase) + omega0 * t * np.cos(omega0 * t + phase)
        )
    else:
        denom = (omega0**2 - omega_d**2) + 1j * (2.0 * zeta * omega0 * omega_d)
        X_complex = (f0 * np.exp(1j * phase)) / denom
        exp_term = np.exp(1j * omega_d * t)
        xp = np.real(X_complex * exp_term)
        vp = np.real(1j * omega_d * X_complex * exp_term)

    xh0 = float(x0 - xp[0])
    vh0 = float(v0 - vp[0])

    if zeta < 1e-12:
        regime = "undamped"
        A = xh0
        B = vh0 / omega0
        xh = A * np.cos(omega0 * tau) + B * np.sin(omega0 * tau)
        vh = -A * omega0 * np.sin(omega0 * tau) + B * omega0 * np.cos(omega0 * tau)
    elif abs(zeta - 1.0) <= 1e-7:
        regime = "critically_damped"
        c1 = xh0
        c2 = vh0 + omega0 * xh0
        env = np.exp(-omega0 * tau)
        xh = (c1 + c2 * tau) * env
        vh = (c2 - omega0 * (c1 + c2 * tau)) * env
    elif zeta < 1.0:
        regime = "underdamped"
        wd = omega0 * np.sqrt(1.0 - zeta**2)
        alpha = zeta * omega0
        A = xh0
        B = (vh0 + alpha * xh0) / wd
        env = np.exp(-alpha * tau)
        cos_t = np.cos(wd * tau)
        sin_t = np.sin(wd * tau)
        xh = env * (A * cos_t + B * sin_t)
        vh = env * ((-alpha * A + wd * B) * cos_t + (-alpha * B - wd * A) * sin_t)
    else:
        regime = "overdamped"
        s = omega0 * np.sqrt(zeta**2 - 1.0)
        r1 = -zeta * omega0 + s
        r2 = -zeta * omega0 - s
        c1 = (vh0 - r2 * xh0) / (r1 - r2)
        c2 = xh0 - c1
        e1 = np.exp(r1 * tau)
        e2 = np.exp(r2 * tau)
        xh = c1 * e1 + c2 * e2
        vh = c1 * r1 * e1 + c2 * r2 * e2

    return {
        "t": t,
        "x": xh + xp,
        "v": vh + vp,
        "xh": xh,
        "xp": xp,
        "omega0": omega0,
        "zeta": zeta,
        "q_factor": float(1.0 / (2.0 * zeta)) if zeta > 1e-12 else float(np.inf),
        "regime": regime,
        "secular_resonance": secular,
    }


def solve_linear_exact_energy(
    t: np.ndarray,
    m: float,
    c: float,
    k: float,
    x0: float,
    v0: float,
    F0: float = 0.0,
    omega_d: float = 1.0,
    phase: float = 0.0,
    method: str = "DOP853",
) -> dict[str, Any]:
    """Solve linear oscillator with augmented work/dissipation states for machine-accurate energy balance.

    Integrates [x, v, W_drive, W_diss] jointly so E(t) - E(0) == W_drive(t) - W_diss(t) to ~1e-11.
    """
    t = np.asarray(t, dtype=np.float64)

    def rhs(ti: float, y: np.ndarray) -> list[float]:
        x, v = float(y[0]), float(y[1])
        force = F0 * np.cos(omega_d * ti + phase)
        acc = (force - c * v - k * x) / m
        return [v, acc, force * v, c * v * v]

    sol = solve_ivp(
        rhs,
        (float(t[0]), float(t[-1])),
        [float(x0), float(v0), 0.0, 0.0],
        t_eval=t,
        method=method,
        rtol=1e-12,
        atol=1e-14,
    )
    if not sol.success:
        raise RuntimeError(f"Linear ODE integration failed: {sol.message}")

    x, v, w_drive, w_diss = sol.y
    kinetic = 0.5 * m * v * v
    potential = 0.5 * k * x * x
    total_energy = kinetic + potential
    net_work = w_drive - w_diss
    balance_residual = (total_energy - total_energy[0]) - net_work

    return {
        "t": sol.t,
        "x": x,
        "v": v,
        "kinetic": kinetic,
        "potential": potential,
        "total_energy": total_energy,
        "work_drive": w_drive,
        "work_diss": w_diss,
        "net_work": net_work,
        "balance_residual": balance_residual,
        "max_balance_error": float(np.max(np.abs(balance_residual))),
        "nfev": int(sol.nfev),
    }


def compute_frequency_response(
    m: float,
    c: float,
    k: float,
    F0: float = 1.0,
    omega_min: float = 0.05,
    omega_max: float | None = None,
    n_points: int = 400,
) -> dict[str, Any]:
    """Exact steady-state amplitude gain |X(omega)| and phase lag phi(omega) for harmonic forcing."""
    omega0 = float(np.sqrt(k / m))
    zeta = float(c / (2.0 * np.sqrt(k * m)))
    w_max = float(omega_max if omega_max is not None else 3.0 * omega0)
    omegas = np.linspace(max(1e-4, omega_min), w_max, n_points)

    denom = (k - m * omegas**2) + 1j * (c * omegas)
    H = F0 / denom
    amplitude = np.abs(H)
    phase_deg = np.degrees(np.angle(H))

    if zeta < 1.0 / np.sqrt(2.0):
        omega_res = float(omega0 * np.sqrt(1.0 - 2.0 * zeta**2))
        peak_amp = float(F0 / (k * 2.0 * zeta * np.sqrt(1.0 - zeta**2))) if zeta > 1e-12 else float(np.inf)
    else:
        omega_res = 0.0
        peak_amp = float(F0 / k)

    return {
        "omega": omegas,
        "omega_ratio": omegas / omega0,
        "amplitude": amplitude,
        "phase_deg": phase_deg,
        "omega0": omega0,
        "zeta": zeta,
        "omega_resonance": omega_res,
        "peak_amplitude": peak_amp,
        "static_deflection": float(F0 / k),
        "q_factor": float(1.0 / (2.0 * zeta)) if zeta > 1e-12 else float(np.inf),
    }


def solve_coupled_2dof(
    t: np.ndarray,
    m1: float = 1.0,
    m2: float = 1.5,
    k1: float = 4.0,
    k2: float = 2.0,
    k3: float = 5.0,
    c1: float = 0.0,
    c2: float = 0.0,
    c3: float = 0.0,
    F1: float = 0.0,
    omega1: float = 1.8,
    F2: float = 0.0,
    omega2: float = 1.8,
    y0: tuple[float, float, float, float] = (1.0, 0.0, 0.0, 0.0),
) -> dict[str, Any]:
    """Simulate a 2-DOF coupled damped/driven oscillator and extract exact undamped normal modes."""
    if min(m1, m2) <= 0.0 or min(k1, k2, k3) < 0.0 or min(c1, c2, c3) < 0.0:
        raise ValueError("Require m1, m2 > 0 and k_i, c_i >= 0.")
    t = np.asarray(t, dtype=np.float64)

    M = np.diag([m1, m2]).astype(np.float64)
    K = np.array([[k1 + k2, -k2], [-k2, k2 + k3]], dtype=np.float64)
    evals, evecs = eigh(K, M)
    modal_omegas = np.sqrt(np.maximum(evals, 0.0))

    def rhs(ti: float, y: np.ndarray) -> list[float]:
        x1, x2, v1, v2 = float(y[0]), float(y[1]), float(y[2]), float(y[3])
        f1 = F1 * np.cos(omega1 * ti)
        f2 = F2 * np.cos(omega2 * ti)
        a1 = (f1 - c1 * v1 - c2 * (v1 - v2) - k1 * x1 - k2 * (x1 - x2)) / m1
        a2 = (f2 - c3 * v2 - c2 * (v2 - v1) - k3 * x2 - k2 * (x2 - x1)) / m2
        return [v1, v2, a1, a2]

    sol = solve_ivp(
        rhs,
        (float(t[0]), float(t[-1])),
        list(y0),
        t_eval=t,
        method="DOP853",
        rtol=1e-10,
        atol=1e-12,
    )
    if not sol.success:
        raise RuntimeError(f"Coupled 2-DOF integration failed: {sol.message}")

    X = sol.y[:2, :]
    V = sol.y[2:, :]

    Q = evecs.T @ M @ X
    dQ = evecs.T @ M @ V
    modal_energies = 0.5 * (dQ**2) + 0.5 * (evals[:, None] * (Q**2))

    E1 = 0.5 * m1 * V[0] ** 2 + 0.5 * k1 * X[0] ** 2
    E2 = 0.5 * m2 * V[1] ** 2 + 0.5 * k3 * X[1] ** 2
    E_coupling = 0.5 * k2 * (X[0] - X[1]) ** 2
    E_total = E1 + E2 + E_coupling

    return {
        "t": sol.t,
        "x1": X[0],
        "x2": X[1],
        "v1": V[0],
        "v2": V[1],
        "q1": Q[0],
        "q2": Q[1],
        "modal_omegas": modal_omegas,
        "mode_shapes": evecs,
        "m_ortho_error": float(np.max(np.abs(evecs.T @ M @ evecs - np.eye(2)))),
        "modal_k_error": float(np.max(np.abs(evecs.T @ K @ evecs - np.diag(evals)))),
        "modal_energies": modal_energies,
        "energy_mass1": E1,
        "energy_mass2": E2,
        "energy_coupling": E_coupling,
        "total_energy": E_total,
    }
