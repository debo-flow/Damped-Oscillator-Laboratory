"""Chaos diagnostics (Benettin-Wolf QR Lyapunov, Kaplan-Yorke, 0-1 test, Grassberger-Procaccia D2) and vectorized global dynamics."""

from __future__ import annotations

import time
from typing import Any, Callable

import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial.distance import pdist, squareform

from dolab.nonlinear_and_stiff import duffing_rhs


def kaplan_yorke_dimension(exponents: list[float] | np.ndarray) -> float:
    """Compute Kaplan-Yorke fractal dimension from sorted descending Lyapunov exponents."""
    exps = np.sort(np.asarray(exponents, dtype=np.float64))[::-1]
    if exps.size == 0 or exps[0] <= 0.0:
        return 0.0
    cumsum = np.cumsum(exps)
    nonneg = np.where(cumsum >= 0.0)[0]
    j = int(nonneg[-1])
    if j == exps.size - 1:
        return float(exps.size)
    return float((j + 1) + cumsum[j] / abs(exps[j + 1]))


def lyapunov_spectrum_2d(
    rhs: Callable[..., list[float]],
    jac: Callable[..., np.ndarray],
    y0: tuple[float, float],
    params: tuple[Any, ...],
    dt_qr: float = 0.5,
    n_transient: int = 80,
    n_steps: int = 400,
    method: str = "DOP853",
    expected_trace: float | None = None,
) -> dict[str, Any]:
    """Benettin-Wolf variational QR algorithm for the exact 2D Lyapunov spectrum.

    Integrates [x, v, Phi_00, Phi_01, Phi_10, Phi_11] with periodic sign-normalized QR
    orthogonalization and tracks time convergence plus Liouville trace consistency.
    """
    t_trans = n_transient * dt_qr
    if t_trans > 0.0:
        sol0 = solve_ivp(
            lambda t, y: rhs(t, y, *params),
            (0.0, t_trans),
            list(y0),
            method=method,
            rtol=1e-9,
            atol=1e-11,
        )
        y = sol0.y[:, -1].copy()
        t_cur = t_trans
    else:
        y = np.asarray(y0, dtype=np.float64)
        t_cur = 0.0

    Q = np.eye(2, dtype=np.float64)
    lyap_sum = np.zeros(2, dtype=np.float64)
    t_hist = np.empty(n_steps, dtype=np.float64)
    l_hist = np.empty((n_steps, 2), dtype=np.float64)

    def aug_rhs(t: float, z: np.ndarray) -> list[float]:
        st = z[:2]
        Phi = z[2:].reshape(2, 2)
        f = rhs(t, st, *params)
        J = jac(t, st, *params)
        dPhi = J @ Phi
        return [f[0], f[1], dPhi[0, 0], dPhi[0, 1], dPhi[1, 0], dPhi[1, 1]]

    for k in range(n_steps):
        z0 = np.concatenate([y, Q.ravel()])
        sol = solve_ivp(aug_rhs, (t_cur, t_cur + dt_qr), z0, method=method, rtol=1e-8, atol=1e-10)
        z_end = sol.y[:, -1]
        y = z_end[:2]
        Phi_end = z_end[2:].reshape(2, 2)
        Q, R = np.linalg.qr(Phi_end)
        signs = np.sign(np.diag(R))
        signs[signs == 0.0] = 1.0
        Q = Q * signs
        diag_R = np.maximum(np.abs(np.diag(R)), 1e-300)
        lyap_sum += np.log(diag_R)
        t_cur += dt_qr
        elapsed = (k + 1) * dt_qr
        t_hist[k] = elapsed
        l_hist[k] = lyap_sum / elapsed

    exponents = np.sort(lyap_sum / (n_steps * dt_qr))[::-1]
    trace_sum = float(np.sum(exponents))
    trace_err = float(abs(trace_sum - expected_trace)) if expected_trace is not None else float(np.nan)

    return {
        "exponents": exponents,
        "lambda_1": float(exponents[0]),
        "lambda_2": float(exponents[1]),
        "sum_exponents": trace_sum,
        "expected_trace": expected_trace,
        "liouville_error": trace_err,
        "d_ky_flow": kaplan_yorke_dimension([exponents[0], 0.0, exponents[1]]),
        "d_ky_map": kaplan_yorke_dimension([exponents[0], exponents[1]]),
        "t_history": t_hist,
        "lambda_history": l_hist,
    }


def sample_stroboscopic_duffing(
    delta: float = 0.3,
    alpha: float = -1.0,
    beta: float = 1.0,
    gamma: float = 0.50,
    omega: float = 1.2,
    y0: tuple[float, float] = (0.1, 0.0),
    n_trans: int = 80,
    n_points: int = 1000,
) -> tuple[np.ndarray, np.ndarray]:
    """Sample stroboscopic Poincare section (x(nT), v(nT)) of the forced Duffing oscillator."""
    T = 2.0 * np.pi / omega
    t_eval = np.arange(n_trans, n_trans + n_points, dtype=np.float64) * T
    sol = solve_ivp(
        duffing_rhs,
        (0.0, float(t_eval[-1])),
        list(y0),
        args=(delta, alpha, beta, gamma, omega),
        t_eval=t_eval,
        method="DOP853",
        rtol=1e-9,
        atol=1e-11,
    )
    if not sol.success:
        raise RuntimeError(f"Poincare sampling failed: {sol.message}")
    return sol.y[0], sol.y[1]


def zero_one_chaos_test(phi: np.ndarray, seed: int = 42, n_c: int = 60) -> dict[str, Any]:
    """Gottwald-Melbourne 0-1 test for chaos with period-1 variance guard and translation variables."""
    arr = np.asarray(phi, dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    N = arr.size
    if N < 50:
        raise ValueError("0-1 chaos test requires at least 50 finite samples.")

    scale = max(1.0, float(np.mean(np.abs(arr))))
    if float(np.std(arr)) < 1e-6 * scale:
        return {
            "K": 0.0,
            "iqr": (0.0, 0.0),
            "Kc": np.zeros(n_c, dtype=np.float64),
            "p_sample": np.zeros(N, dtype=np.float64),
            "q_sample": np.zeros(N, dtype=np.float64),
            "verdict": "Regular (fixed-point / period-1)",
        }

    phi_norm = (arr - np.mean(arr)) / np.std(arr)
    n_cut = max(10, min(N // 10, 200))
    rng = np.random.default_rng(seed)
    c_vals = rng.uniform(np.pi / 5.0, 4.0 * np.pi / 5.0, size=n_c)
    n_idx = np.arange(1, N + 1, dtype=np.float64)
    n_lags = np.arange(1, n_cut + 1, dtype=np.float64)
    e_phi = float(np.mean(phi_norm))

    kc_list: list[float] = []
    pq_store: list[tuple[np.ndarray, np.ndarray]] = []
    for c in c_vals:
        p = np.cumsum(phi_norm * np.cos(n_idx * c))
        q = np.cumsum(phi_norm * np.sin(n_idx * c))
        M = np.empty(n_cut, dtype=np.float64)
        for lag in range(1, n_cut + 1):
            dp = p[lag:] - p[:-lag]
            dq = q[lag:] - q[:-lag]
            M[lag - 1] = np.mean(dp * dp + dq * dq)
        v_osc = (e_phi**2) * (1.0 - np.cos(n_lags * c)) / (1.0 - np.cos(c))
        D = M - v_osc
        corr = float(np.corrcoef(n_lags, D)[0, 1])
        if np.isfinite(corr):
            kc_list.append(corr)
            pq_store.append((p, q))

    if not kc_list:
        return {
            "K": 0.0,
            "iqr": (0.0, 0.0),
            "Kc": np.zeros(0, dtype=np.float64),
            "p_sample": np.zeros(N, dtype=np.float64),
            "q_sample": np.zeros(N, dtype=np.float64),
            "verdict": "Indeterminate (degenerate variance)",
        }

    kc_arr = np.asarray(kc_list, dtype=np.float64)
    k_med = float(np.median(kc_arr))
    med_idx = int(np.argmin(np.abs(kc_arr - k_med)))
    p_rep, q_rep = pq_store[med_idx]
    q25, q75 = float(np.percentile(kc_arr, 25)), float(np.percentile(kc_arr, 75))
    verdict = "Chaotic" if k_med > 0.6 else ("Regular" if k_med < 0.25 else "Transitional / Weak Chaos")

    return {
        "K": k_med,
        "iqr": (q25, q75),
        "Kc": kc_arr,
        "p_sample": p_rep,
        "q_sample": q_rep,
        "verdict": verdict,
    }


def correlation_dimension_2d(
    x: np.ndarray, v: np.ndarray, theiler: int = 10, max_points: int = 2000
) -> dict[str, Any]:
    """Grassberger-Procaccia correlation dimension D2 (with Theiler window) and Takens MLE."""
    pts = np.column_stack([np.asarray(x, dtype=np.float64), np.asarray(v, dtype=np.float64)])
    if pts.shape[0] > max_points:
        idx = np.linspace(0, pts.shape[0] - 1, max_points, dtype=int)
        pts = pts[idx]
    std = np.std(pts, axis=0)
    if np.any(std < 1e-10):
        return {
            "d2_gp": 0.0,
            "d2_takens": 0.0,
            "radii": np.array([]),
            "correlation_sum": np.array([]),
        }

    pts = (pts - np.mean(pts, axis=0)) / std
    N = pts.shape[0]
    dist_mat = squareform(pdist(pts, metric="euclidean"))
    i_idx, j_idx = np.triu_indices(N, k=theiler + 1)
    d = dist_mat[i_idx, j_idx]
    d = d[d > 1e-12]
    if d.size < 100:
        return {"d2_gp": 0.0, "d2_takens": 0.0, "radii": np.array([]), "correlation_sum": np.array([])}

    r_lo = float(np.percentile(d, 0.5))
    r_hi = float(np.percentile(d, 15.0))
    radii = np.geomspace(max(r_lo, 1e-6), max(r_hi, r_lo * 2.0), 20)
    c_sum = np.array([float(np.mean(d < r)) for r in radii], dtype=np.float64)
    mask = c_sum > 0.0
    if int(np.sum(mask)) < 2:
        return {"d2_gp": 0.0, "d2_takens": 0.0, "radii": np.array([]), "correlation_sum": np.array([])}

    slope, intercept = np.polyfit(np.log(radii[mask]), np.log(c_sum[mask]), 1)

    r_max = float(np.percentile(d, 10.0))
    d_small = d[d < r_max]
    d_takens = float(-1.0 / np.mean(np.log(d_small / r_max))) if d_small.size > 10 else float(np.nan)

    return {
        "d2_gp": float(slope),
        "d2_takens": d_takens,
        "intercept": float(intercept),
        "radii": radii[mask],
        "correlation_sum": c_sum[mask],
    }


def _rk4_duffing_vec_step(
    t: float,
    x: np.ndarray,
    v: np.ndarray,
    dt: float,
    delta: float,
    alpha: float,
    beta: float,
    gamma: np.ndarray,
    omega: float,
) -> tuple[np.ndarray, np.ndarray]:
    c0 = np.cos(omega * t)
    ch = np.cos(omega * (t + 0.5 * dt))
    c1 = np.cos(omega * (t + dt))

    k1x = v
    k1v = gamma * c0 - delta * v - alpha * x - beta * (x * x * x)
    x2 = x + 0.5 * dt * k1x
    v2 = v + 0.5 * dt * k1v
    k2x = v2
    k2v = gamma * ch - delta * v2 - alpha * x2 - beta * (x2 * x2 * x2)
    x3 = x + 0.5 * dt * k2x
    v3 = v + 0.5 * dt * k2v
    k3x = v3
    k3v = gamma * ch - delta * v3 - alpha * x3 - beta * (x3 * x3 * x3)
    x4 = x + dt * k3x
    v4 = v + dt * k3v
    k4x = v4
    k4v = gamma * c1 - delta * v4 - alpha * x4 - beta * (x4 * x4 * x4)

    return (
        x + (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x),
        v + (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v),
    )


def fast_bifurcation_sweep(
    gamma_min: float = 0.15,
    gamma_max: float = 0.55,
    n_gamma: int = 200,
    delta: float = 0.3,
    alpha: float = -1.0,
    beta: float = 1.0,
    omega: float = 1.2,
    x0: float = 0.5,
    v0: float = 0.0,
    n_trans: int = 80,
    n_keep: int = 24,
    steps_per_period: int = 60,
) -> dict[str, Any]:
    """Ultra-fast vectorized RK4 stroboscopic bifurcation diagram (~390 ms for 200 gammas)."""
    t0 = time.perf_counter()
    gammas = np.linspace(gamma_min, gamma_max, n_gamma, dtype=np.float64)
    T = 2.0 * np.pi / omega
    dt = T / steps_per_period
    x = np.full_like(gammas, x0)
    v = np.full_like(gammas, v0)
    t = 0.0

    for _ in range(n_trans * steps_per_period):
        x, v = _rk4_duffing_vec_step(t, x, v, dt, delta, alpha, beta, gammas, omega)
        t += dt

    xs_out = np.empty((n_keep, n_gamma), dtype=np.float64)
    vs_out = np.empty((n_keep, n_gamma), dtype=np.float64)
    for k in range(n_keep):
        for _ in range(steps_per_period):
            x, v = _rk4_duffing_vec_step(t, x, v, dt, delta, alpha, beta, gammas, omega)
            t += dt
        xs_out[k] = x
        vs_out[k] = v

    periods: list[int] = []
    for j in range(n_gamma):
        uniq: list[float] = []
        for val in xs_out[:, j]:
            if all(abs(float(val) - u) > 1.5e-2 for u in uniq):
                uniq.append(float(val))
        periods.append(len(uniq))

    chaotic_idx = [i for i, p in enumerate(periods) if p >= max(10, n_keep // 2)]
    first_chaos = float(gammas[chaotic_idx[0]]) if chaotic_idx else None
    periodic_windows = [
        {"gamma": float(gammas[i]), "period": int(periods[i])}
        for i in range(n_gamma)
        if first_chaos is not None and gammas[i] > first_chaos and periods[i] <= 6
    ]

    return {
        "gammas": gammas,
        "xs": xs_out,
        "vs": vs_out,
        "periods": np.asarray(periods, dtype=int),
        "first_chaotic_gamma": first_chaos,
        "periodic_windows": periodic_windows,
        "runtime_ms": float((time.perf_counter() - t0) * 1000.0),
    }


def _single_continuation(
    gammas: np.ndarray,
    delta: float,
    alpha: float,
    beta: float,
    omega: float,
    x0: float,
    v0: float,
    n_trans: int,
    n_keep: int,
    steps_per_period: int,
) -> np.ndarray:
    T = 2.0 * np.pi / omega
    dt = T / steps_per_period
    idx = np.arange(steps_per_period, dtype=np.float64)
    cos_0 = np.cos(omega * idx * dt)
    cos_h = np.cos(omega * (idx + 0.5) * dt)
    cos_1 = np.cos(omega * (idx + 1.0) * dt)

    x, v = float(x0), float(v0)
    out = np.empty((gammas.size, n_keep), dtype=np.float64)
    for gi, g_val in enumerate(gammas):
        g = float(g_val)
        for _ in range(n_trans):
            for s in range(steps_per_period):
                c0, ch, c1 = float(cos_0[s]), float(cos_h[s]), float(cos_1[s])
                k1x = v
                k1v = g * c0 - delta * v - alpha * x - beta * x * x * x
                x2 = x + 0.5 * dt * k1x
                v2 = v + 0.5 * dt * k1v
                k2x = v2
                k2v = g * ch - delta * v2 - alpha * x2 - beta * x2 * x2 * x2
                x3 = x + 0.5 * dt * k2x
                v3 = v + 0.5 * dt * k2v
                k3x = v3
                k3v = g * ch - delta * v3 - alpha * x3 - beta * x3 * x3 * x3
                x4 = x + dt * k3x
                v4 = v + dt * k3v
                k4x = v4
                k4v = g * c1 - delta * v4 - alpha * x4 - beta * x4 * x4 * x4
                x += (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
                v += (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
        for k in range(n_keep):
            for s in range(steps_per_period):
                c0, ch, c1 = float(cos_0[s]), float(cos_h[s]), float(cos_1[s])
                k1x = v
                k1v = g * c0 - delta * v - alpha * x - beta * x * x * x
                x2 = x + 0.5 * dt * k1x
                v2 = v + 0.5 * dt * k1v
                k2x = v2
                k2v = g * ch - delta * v2 - alpha * x2 - beta * x2 * x2 * x2
                x3 = x + 0.5 * dt * k2x
                v3 = v + 0.5 * dt * k2v
                k3x = v3
                k3v = g * ch - delta * v3 - alpha * x3 - beta * x3 * x3 * x3
                x4 = x + dt * k3x
                v4 = v + dt * k3v
                k4x = v4
                k4v = g * c1 - delta * v4 - alpha * x4 - beta * x4 * x4 * x4
                x += (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
                v += (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
            out[gi, k] = x
    return out


def fast_continuation_sweep(
    gamma_min: float = 0.18,
    gamma_max: float = 0.52,
    n_gamma: int = 80,
    delta: float = 0.3,
    alpha: float = -1.0,
    beta: float = 1.0,
    omega: float = 1.2,
    x0: float = 0.5,
    v0: float = 0.0,
    n_trans: int = 50,
    n_keep: int = 18,
    steps_per_period: int = 60,
) -> dict[str, Any]:
    """Forward and backward branch-tracking continuation to detect multistability and hysteresis."""
    t0 = time.perf_counter()
    gammas = np.linspace(gamma_min, gamma_max, n_gamma, dtype=np.float64)
    fwd = _single_continuation(gammas, delta, alpha, beta, omega, x0, v0, n_trans, n_keep, steps_per_period)
    bwd = _single_continuation(
        gammas[::-1], delta, alpha, beta, omega, x0, v0, n_trans, n_keep, steps_per_period
    )[::-1]
    hyst_diff = np.abs(np.mean(fwd, axis=1) - np.mean(bwd, axis=1))
    return {
        "gammas": gammas,
        "forward_x": fwd,
        "backward_x": bwd,
        "max_hysteresis": float(np.max(hyst_diff)),
        "runtime_ms": float((time.perf_counter() - t0) * 1000.0),
    }


def compute_basin_of_attraction(
    delta: float = 0.3,
    alpha: float = -1.0,
    beta: float = 1.0,
    gamma: float = 0.25,
    omega: float = 1.2,
    grid_n: int = 40,
    x_lim: float = 2.0,
    v_lim: float = 2.0,
    t_end: float = 35.0,
) -> dict[str, Any]:
    """Vectorized 2D Basin of Attraction classifier for double-well Duffing (~198 ms for 40x40)."""
    t0 = time.perf_counter()
    xs = np.linspace(-x_lim, x_lim, grid_n)
    vs = np.linspace(-v_lim, v_lim, grid_n)
    XX, VV = np.meshgrid(xs, vs)
    N = XX.size

    def rhs_batch(t: float, Y: np.ndarray) -> np.ndarray:
        x = Y[:N]
        v = Y[N:]
        acc = gamma * np.cos(omega * t) - delta * v - alpha * x - beta * (x * x * x)
        return np.concatenate([v, acc])

    sol = solve_ivp(
        rhs_batch,
        (0.0, t_end),
        np.concatenate([XX.ravel(), VV.ravel()]),
        method="RK45",
        rtol=1e-5,
        atol=1e-7,
    )
    x_final = sol.y[:N, -1].reshape(XX.shape)
    basin_sign = np.where(x_final >= 0.0, 1, -1)
    return {
        "x_axis": xs,
        "v_axis": vs,
        "x_final": x_final,
        "basin_sign": basin_sign,
        "left_fraction": float(np.mean(x_final < 0.0)),
        "right_fraction": float(np.mean(x_final >= 0.0)),
        "runtime_ms": float((time.perf_counter() - t0) * 1000.0),
    }


def compute_ftle_chaos_map(
    delta: float = 0.3,
    alpha: float = -1.0,
    beta: float = 1.0,
    gamma_min: float = 0.20,
    gamma_max: float = 0.55,
    omega_min: float = 0.90,
    omega_max: float = 1.40,
    grid_n: int = 12,
    t_burn: float = 40.0,
    dt_renorm: float = 2.0,
    n_renorm: int = 25,
) -> dict[str, Any]:
    """Vectorized 2-parameter (gamma, omega) finite-time largest Lyapunov exponent map (~221 ms for 12x12)."""
    t0 = time.perf_counter()
    g_axis = np.linspace(gamma_min, gamma_max, grid_n)
    w_axis = np.linspace(omega_min, omega_max, grid_n)
    GG, WW = np.meshgrid(g_axis, w_axis)
    gg = GG.ravel()
    ww = WW.ravel()
    M = gg.size
    eps = 1e-6

    def rhs_single(t: float, Y: np.ndarray) -> np.ndarray:
        x, v = Y[:M], Y[M:]
        return np.concatenate([v, gg * np.cos(ww * t) - delta * v - alpha * x - beta * (x * x * x)])

    def rhs_pair(t: float, Y: np.ndarray) -> np.ndarray:
        x1, v1 = Y[:M], Y[M : 2 * M]
        x2, v2 = Y[2 * M : 3 * M], Y[3 * M :]
        a1 = gg * np.cos(ww * t) - delta * v1 - alpha * x1 - beta * (x1 * x1 * x1)
        a2 = gg * np.cos(ww * t) - delta * v2 - alpha * x2 - beta * (x2 * x2 * x2)
        return np.concatenate([v1, a1, v2, a2])

    y_init = np.zeros(2 * M, dtype=np.float64)
    y_init[:M] = 0.1
    sol_b = solve_ivp(rhs_single, (0.0, t_burn), y_init, method="RK45", rtol=1e-5, atol=1e-7)
    x_b = sol_b.y[:M, -1].copy()
    v_b = sol_b.y[M:, -1].copy()
    dx = np.full(M, eps, dtype=np.float64)
    dv = np.zeros(M, dtype=np.float64)
    ftle_acc = np.zeros(M, dtype=np.float64)

    t_cur = t_burn
    for _ in range(n_renorm):
        s = solve_ivp(
            rhs_pair,
            (t_cur, t_cur + dt_renorm),
            np.concatenate([x_b, v_b, x_b + dx, v_b + dv]),
            method="RK45",
            rtol=1e-5,
            atol=1e-7,
        )
        Y1 = s.y[:, -1]
        x_b, v_b = Y1[:M], Y1[M : 2 * M]
        dx_n = Y1[2 * M : 3 * M] - x_b
        dv_n = Y1[3 * M :] - v_b
        dist = np.maximum(np.hypot(dx_n, dv_n), 1e-300)
        ftle_acc += np.log(dist / eps)
        dx = dx_n * (eps / dist)
        dv = dv_n * (eps / dist)
        t_cur += dt_renorm

    ftle_grid = (ftle_acc / (n_renorm * dt_renorm)).reshape(GG.shape)
    return {
        "gamma_axis": g_axis,
        "omega_axis": w_axis,
        "ftle_grid": ftle_grid,
        "chaotic_fraction": float(np.mean(ftle_grid > 0.02)),
        "runtime_ms": float((time.perf_counter() - t0) * 1000.0),
    }
