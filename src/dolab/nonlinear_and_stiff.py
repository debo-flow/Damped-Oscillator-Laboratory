"""Nonlinear oscillators (Duffing, auto-stiff Van der Pol, Helmholtz escape), saddle manifolds, and RK4 convergence verification."""

from __future__ import annotations

import time
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp


def duffing_rhs(
    t: float,
    y: np.ndarray | list[float],
    delta: float,
    alpha: float,
    beta: float,
    gamma: float,
    omega: float,
) -> list[float]:
    """Forced Duffing ODE: x'' + delta*x' + alpha*x + beta*x^3 = gamma*cos(omega*t)."""
    x, v = float(y[0]), float(y[1])
    return [v, gamma * np.cos(omega * t) - delta * v - alpha * x - beta * (x**3)]


def duffing_jac(
    t: float,
    y: np.ndarray | list[float],
    delta: float,
    alpha: float,
    beta: float,
    gamma: float,
    omega: float,
) -> np.ndarray:
    """Exact 2x2 analytic Jacobian of the Duffing vector field."""
    x = float(y[0])
    return np.array([[0.0, 1.0], [-(alpha + 3.0 * beta * x * x), -delta]], dtype=np.float64)


def duffing_equilibria(delta: float, alpha: float, beta: float) -> list[dict[str, Any]]:
    """Classify unforced Duffing equilibria and local Jacobian eigenvalues."""
    xs = [0.0]
    if beta != 0.0 and (-alpha / beta) > 0.0:
        r = float(np.sqrt(-alpha / beta))
        xs.extend([-r, r])
    xs.sort()

    records: list[dict[str, Any]] = []
    for x_eq in xs:
        J = duffing_jac(0.0, [x_eq, 0.0], delta, alpha, beta, 0.0, 1.0)
        eigs = np.linalg.eigvals(J)
        re = np.real(eigs)
        im = np.imag(eigs)
        if re[0] * re[1] < -1e-12:
            kind = "Saddle (unstable)"
        elif np.max(re) < -1e-12:
            kind = "Stable spiral" if np.max(np.abs(im)) > 1e-10 else "Stable node"
        elif np.min(re) > 1e-12:
            kind = "Unstable spiral" if np.max(np.abs(im)) > 1e-10 else "Unstable node"
        else:
            kind = "Center (neutral)"
        V_eq = 0.5 * alpha * x_eq**2 + 0.25 * beta * x_eq**4
        records.append(
            {
                "x_eq": x_eq,
                "v_eq": 0.0,
                "potential_V": float(V_eq),
                "eig_1": complex(eigs[0]),
                "eig_2": complex(eigs[1]),
                "classification": kind,
            }
        )
    return records


def solve_duffing(
    t: np.ndarray,
    delta: float = 0.3,
    alpha: float = -1.0,
    beta: float = 1.0,
    gamma: float = 0.5,
    omega: float = 1.2,
    y0: tuple[float, float] = (0.1, 0.0),
    method: str = "DOP853",
) -> dict[str, Any]:
    """Integrate the forced Duffing oscillator and compute mechanical potential/total energy."""
    t = np.asarray(t, dtype=np.float64)
    sol = solve_ivp(
        duffing_rhs,
        (float(t[0]), float(t[-1])),
        list(y0),
        args=(delta, alpha, beta, gamma, omega),
        t_eval=t,
        method=method,
        rtol=1e-9,
        atol=1e-11,
    )
    if not sol.success:
        raise RuntimeError(f"Duffing integration failed: {sol.message}")
    x, v = sol.y
    potential = 0.5 * alpha * x**2 + 0.25 * beta * x**4
    kinetic = 0.5 * v**2
    return {
        "t": sol.t,
        "x": x,
        "v": v,
        "potential": potential,
        "kinetic": kinetic,
        "energy": kinetic + potential,
        "nfev": int(sol.nfev),
    }


def duffing_saddle_manifolds(
    delta: float = 0.25,
    alpha: float = -1.0,
    beta: float = 1.0,
    t_forward: float = 25.0,
    t_backward: float = 12.0,
    r_max: float = 2.4,
    eps: float = 1e-4,
) -> dict[str, Any]:
    """Trace unstable (W^u) and stable (W^s) manifolds from the origin saddle of double-well Duffing."""
    if alpha >= 0.0 or beta <= 0.0:
        raise ValueError("Double-well saddle at x=0 requires alpha < 0 and beta > 0.")

    J0 = duffing_jac(0.0, [0.0, 0.0], delta, alpha, beta, 0.0, 1.0)
    evals, evecs = np.linalg.eig(J0)
    idx_u = int(np.argmax(np.real(evals)))
    idx_s = int(np.argmin(np.real(evals)))
    vu = np.real(evecs[:, idx_u])
    vu /= np.linalg.norm(vu)
    vs = np.real(evecs[:, idx_s])
    vs /= np.linalg.norm(vs)

    def rhs(ti: float, y: np.ndarray) -> list[float]:
        return duffing_rhs(ti, y, delta, alpha, beta, 0.0, 1.0)

    def radius_event(ti: float, y: np.ndarray) -> float:
        return r_max**2 - (float(y[0]) ** 2 + float(y[1]) ** 2)

    radius_event.terminal = True  # type: ignore[attr-defined]
    radius_event.direction = -1  # type: ignore[attr-defined]

    branches: dict[str, dict[str, np.ndarray]] = {}
    for sign, tag in ((1.0, "plus"), (-1.0, "minus")):
        su = solve_ivp(rhs, (0.0, t_forward), sign * eps * vu, method="DOP853", rtol=1e-10, atol=1e-12)
        ss = solve_ivp(
            rhs,
            (0.0, -t_backward),
            sign * eps * vs,
            method="DOP853",
            rtol=1e-10,
            atol=1e-12,
            events=radius_event,
        )
        branches[f"wu_{tag}"] = {"x": su.y[0], "v": su.y[1], "t": su.t}
        branches[f"ws_{tag}"] = {"x": ss.y[0], "v": ss.y[1], "t": ss.t}

    xu, vu_arr = branches["wu_plus"]["x"], branches["wu_plus"]["v"]
    E_wu = 0.5 * vu_arr**2 + 0.5 * alpha * xu**2 + 0.25 * beta * xu**4
    return {
        "lambda_u": float(np.real(evals[idx_u])),
        "lambda_s": float(np.real(evals[idx_s])),
        "branches": branches,
        "wu_plus_energy_monotone": bool(np.all(np.diff(E_wu) <= 1e-9)),
        "wu_plus_energy_end": float(E_wu[-1]),
    }


def vdp_rhs(
    t: float, y: np.ndarray | list[float], mu: float, A: float = 0.0, omega: float = 1.0
) -> list[float]:
    """Autonomous or harmonically driven Van der Pol oscillator: x'' - mu*(1 - x^2)*x' + x = A*cos(omega*t)."""
    x, v = float(y[0]), float(y[1])
    return [v, mu * (1.0 - x * x) * v - x + A * np.cos(omega * t)]


def vdp_jac(
    t: float, y: np.ndarray | list[float], mu: float, A: float = 0.0, omega: float = 1.0
) -> np.ndarray:
    """Exact 2x2 analytic Jacobian for stiff implicit Van der Pol integration."""
    x, v = float(y[0]), float(y[1])
    return np.array([[0.0, 1.0], [-2.0 * mu * x * v - 1.0, mu * (1.0 - x * x)]], dtype=np.float64)


def solve_vdp(
    t_end: float = 60.0,
    mu: float = 1.0,
    A: float = 0.0,
    omega: float = 1.0,
    y0: tuple[float, float] = (2.0, 0.0),
    solver: str = "auto",
    n_eval: int = 2000,
    rtol: float = 1e-6,
    atol: float = 1e-9,
) -> dict[str, Any]:
    """Integrate Van der Pol with automatic stiffness routing (Radau + analytic Jacobian for |mu| >= 25)."""
    chosen = ("Radau" if abs(mu) >= 25.0 else "RK45") if solver == "auto" else solver
    t_eval = np.linspace(0.0, t_end, n_eval)

    kwargs: dict[str, Any] = {
        "args": (mu, A, omega),
        "t_eval": t_eval,
        "method": chosen,
        "rtol": rtol,
        "atol": atol,
    }
    if chosen in ("Radau", "BDF"):
        kwargs["jac"] = vdp_jac

    t0 = time.perf_counter()
    sol = solve_ivp(vdp_rhs, (0.0, t_end), list(y0), **kwargs)
    elapsed_ms = (time.perf_counter() - t0) * 1000.0
    if not sol.success:
        raise RuntimeError(f"Van der Pol integration failed ({chosen}): {sol.message}")

    return {
        "t": sol.t,
        "x": sol.y[0],
        "v": sol.y[1],
        "solver_used": chosen,
        "nfev": int(sol.nfev),
        "njev": int(getattr(sol, "njev", 0)),
        "runtime_ms": float(elapsed_ms),
    }


def helmholtz_escape_ensemble(
    beta: float = 0.10,
    F: float = 0.11,
    omega: float = 0.85,
    n_ensemble: int = 400,
    t_end: float = 120.0,
    escape_x: float = 2.0,
    seed: int = 42,
) -> dict[str, Any]:
    """Vectorized ensemble escape-time & survival-fraction analysis for the Helmholtz oscillator.

    ODE: x'' + beta*x' + x - x^2 = F*cos(omega*t), potential barrier at x = 1 (V = 1/6).
    """
    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)
    x0 = rng.uniform(-0.4, 0.7, n_ensemble)
    v0 = rng.uniform(-0.4, 0.4, n_ensemble)
    clamp_x = escape_x + 0.5

    def rhs_batch(t: float, Y: np.ndarray) -> np.ndarray:
        x = Y[:n_ensemble]
        v = Y[n_ensemble:]
        alive = x < clamp_x
        acc = np.where(alive, F * np.cos(omega * t) - beta * v - x + x * x, 0.0)
        vel = np.where(alive, v, 0.0)
        return np.concatenate([vel, acc])

    t_grid = np.linspace(0.0, t_end, 601)
    sol = solve_ivp(
        rhs_batch,
        (0.0, t_end),
        np.concatenate([x0, v0]),
        t_eval=t_grid,
        method="RK45",
        rtol=1e-5,
        atol=1e-7,
    )
    if not sol.success:
        raise RuntimeError(f"Helmholtz ensemble integration failed: {sol.message}")

    X = sol.y[:n_ensemble, :]
    escaped_mat = X >= escape_x
    ever_escaped = np.any(escaped_mat, axis=1)
    first_idx = np.argmax(escaped_mat, axis=1)
    esc_times = t_grid[first_idx[ever_escaped]]

    survival_fraction = np.mean(~np.maximum.accumulate(escaped_mat, axis=1), axis=0)

    valid = (survival_fraction > 0.05) & (survival_fraction < 0.85) & (t_grid > 5.0)
    if np.sum(valid) >= 5:
        slope, _ = np.polyfit(t_grid[valid], np.log(survival_fraction[valid]), 1)
        escape_rate = float(-slope)
    else:
        escape_rate = float(np.nan)

    return {
        "t_grid": t_grid,
        "survival_fraction": survival_fraction,
        "escape_times": esc_times,
        "escaped_count": int(np.sum(ever_escaped)),
        "total_count": int(n_ensemble),
        "escaped_pct": float(100.0 * np.mean(ever_escaped)),
        "mean_escape_time": float(np.mean(esc_times)) if esc_times.size else float(np.nan),
        "median_escape_time": float(np.median(esc_times)) if esc_times.size else float(np.nan),
        "escape_rate_kappa": escape_rate,
        "x0": x0,
        "v0": v0,
        "ever_escaped": ever_escaped,
        "runtime_ms": float((time.perf_counter() - t0) * 1000.0),
    }


def rk4_convergence_benchmark(
    dts: tuple[float, ...] = (0.1, 0.05, 0.025, 0.0125),
    t_end: float = 10.0,
    omega0: float = 2.0,
) -> dict[str, Any]:
    """Verify O(dt^4) classical RK4 convergence on exact harmonic oscillator x'' + omega0^2 x = 0."""
    errors: list[float] = []
    exact = float(np.cos(omega0 * t_end))
    w2 = omega0 * omega0

    for dt in dts:
        n_steps = int(round(t_end / dt))
        h = t_end / n_steps
        x, v = 1.0, 0.0
        for _ in range(n_steps):
            k1x, k1v = v, -w2 * x
            k2x, k2v = v + 0.5 * h * k1v, -w2 * (x + 0.5 * h * k1x)
            k3x, k3v = v + 0.5 * h * k2v, -w2 * (x + 0.5 * h * k2x)
            k4x, k4v = v + h * k3v, -w2 * (x + h * k3x)
            x += (h / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
            v += (h / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
        errors.append(abs(x - exact))

    orders = [
        float(np.log(errors[i] / errors[i + 1]) / np.log(dts[i] / dts[i + 1]))
        for i in range(len(dts) - 1)
    ]
    return {"dts": list(dts), "errors": errors, "observed_orders": orders, "theoretical_order": 4.0}
