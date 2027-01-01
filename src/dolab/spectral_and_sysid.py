"""Spectral analysis (Hann FFT + Parseval Welch PSD) and System Identification (NLS, normalized STLSQ SINDy, Delay-DMD)."""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.optimize import least_squares
from scipy.signal import savgol_filter, welch, windows


def compute_spectrum(t: np.ndarray, signal: np.ndarray) -> dict[str, Any]:
    """Compute coherent-gain-calibrated single-sided Hann FFT and Parseval-verified Welch PSD."""
    t = np.asarray(t, dtype=np.float64)
    y = np.asarray(signal, dtype=np.float64)
    if t.size < 16 or t.size != y.size:
        raise ValueError("Require aligned time and signal arrays with at least 16 samples.")

    dt = float(np.mean(np.diff(t)))
    fs = 1.0 / dt
    y0 = y - np.mean(y)
    N = y0.size

    win = windows.hann(N, sym=False)
    coherent_gain = float(np.mean(win))
    fft_vals = np.fft.rfft(y0 * win)
    freqs_fft = np.fft.rfftfreq(N, d=dt)
    amplitude = (2.0 / (N * coherent_gain)) * np.abs(fft_vals)
    amplitude[0] *= 0.5

    nperseg = min(1024, max(64, N // 4))
    freqs_psd, psd = welch(y0, fs=fs, window="hann", nperseg=nperseg, scaling="density")
    var_time = float(np.var(y0))
    var_psd = float(trapezoid(psd, freqs_psd))
    parseval_rel_err = float(abs(var_time - var_psd) / max(var_time, 1e-15))

    dom_idx = int(np.argmax(amplitude[1:]) + 1) if amplitude.size > 1 else 0
    return {
        "fs": fs,
        "freqs_fft": freqs_fft,
        "amplitude": amplitude,
        "freqs_psd": freqs_psd,
        "psd": psd,
        "dominant_freq_hz": float(freqs_fft[dom_idx]),
        "dominant_amplitude": float(amplitude[dom_idx]),
        "var_time": var_time,
        "var_psd": var_psd,
        "parseval_rel_error": parseval_rel_err,
    }


def estimate_linear_parameters(
    t: np.ndarray,
    x_obs: np.ndarray,
    m_fixed: float = 1.0,
    initial_guess: tuple[float, float, float, float] | None = None,
) -> dict[str, Any]:
    """Nonlinear least-squares estimation of (c, k, x0, v0) with asymptotic 95% confidence intervals."""
    t = np.asarray(t, dtype=np.float64)
    x_obs = np.asarray(x_obs, dtype=np.float64)
    if initial_guess is None:
        dt = float(np.mean(np.diff(t)))
        v0_g = float((x_obs[1] - x_obs[0]) / dt)
        initial_guess = (0.4, 3.0, float(x_obs[0]), v0_g)

    def residuals(params: np.ndarray) -> np.ndarray:
        c_est, k_est, x0_est, v0_est = [float(p) for p in params]
        sol = solve_ivp(
            lambda ti, y: [y[1], (-c_est * y[1] - k_est * y[0]) / m_fixed],
            (float(t[0]), float(t[-1])),
            [x0_est, v0_est],
            t_eval=t,
            method="RK45",
            rtol=1e-7,
            atol=1e-9,
        )
        if not sol.success or sol.y.shape[1] != t.size:
            return np.full_like(x_obs, 1e3)
        return sol.y[0] - x_obs

    res = least_squares(
        residuals,
        x0=list(initial_guess),
        bounds=([0.0, 1e-3, -50.0, -200.0], [100.0, 500.0, 50.0, 200.0]),
    )
    J = res.jac
    dof = max(1, x_obs.size - res.x.size)
    s2 = float(np.sum(res.fun**2) / dof)
    cov = s2 * np.linalg.pinv(J.T @ J)
    se = np.sqrt(np.maximum(np.diag(cov), 0.0))
    ci95 = 1.96 * se

    x_fit = x_obs + res.fun
    ss_res = float(np.sum(res.fun**2))
    ss_tot = float(np.sum((x_obs - np.mean(x_obs)) ** 2))
    r2 = float(1.0 - ss_res / max(ss_tot, 1e-15))

    return {
        "c": float(res.x[0]),
        "k": float(res.x[1]),
        "x0": float(res.x[2]),
        "v0": float(res.x[3]),
        "ci95_c": float(ci95[0]),
        "ci95_k": float(ci95[1]),
        "rmse": float(np.sqrt(np.mean(res.fun**2))),
        "r2": r2,
        "x_fit": x_fit,
        "success": bool(res.success),
    }


def discover_sindy_model(
    t: np.ndarray,
    x_obs: np.ndarray,
    omega_drive: float | None = 1.2,
    threshold: float = 0.08,
    savgol_window: int = 31,
    savgol_poly: int = 3,
    n_iter: int = 10,
) -> dict[str, Any]:
    """Savitzky-Golay + column-normalized STLSQ SINDy equation discovery for second-order oscillators."""
    t = np.asarray(t, dtype=np.float64)
    x_obs = np.asarray(x_obs, dtype=np.float64)
    if x_obs.size < 40 or t.size != x_obs.size:
        raise ValueError("SINDy requires aligned time and signal arrays with at least 40 samples.")
    dt = float(np.mean(np.diff(t)))

    min_win = savgol_poly + (2 if savgol_poly % 2 == 1 else 1)
    max_win = max(min_win, ((x_obs.size // 3) - 1) | 1)
    win = max(min_win, min(int(savgol_window), max_win))
    if win % 2 == 0:
        win = win + 1 if win + 1 <= max_win else max(min_win, win - 1)

    x_sm = savgol_filter(x_obs, win, savgol_poly)
    v_sm = savgol_filter(x_obs, win, savgol_poly, deriv=1, delta=dt)
    a_sm = savgol_filter(x_obs, win, savgol_poly, deriv=2, delta=dt)

    sl = slice(win, -win)
    xt, vt, at, tt = x_sm[sl], v_sm[sl], a_sm[sl], t[sl]

    names = ["1", "x", "v", "x^2", "x*v", "v^2", "x^3", "x^2*v", "v^3"]
    cols = [
        np.ones_like(xt),
        xt,
        vt,
        xt**2,
        xt * vt,
        vt**2,
        xt**3,
        (xt**2) * vt,
        vt**3,
    ]
    if omega_drive is not None and omega_drive > 0.0:
        names.extend(["cos(wt)", "sin(wt)"])
        cols.extend([np.cos(omega_drive * tt), np.sin(omega_drive * tt)])

    Theta = np.column_stack(cols)
    cond_raw = float(np.linalg.cond(Theta))
    col_norms = np.maximum(np.linalg.norm(Theta, axis=0), 1e-12)
    Theta_n = Theta / col_norms
    cond_norm = float(np.linalg.cond(Theta_n))

    xi_n, _, _, _ = np.linalg.lstsq(Theta_n, at, rcond=None)
    xi = xi_n / col_norms
    for _ in range(n_iter):
        small = np.abs(xi) < threshold
        xi[small] = 0.0
        big = ~small
        if not np.any(big):
            break
        xi_sub_n, _, _, _ = np.linalg.lstsq(Theta_n[:, big], at, rcond=None)
        xi[big] = xi_sub_n / col_norms[big]

    a_pred = Theta @ xi
    ss_res = float(np.sum((at - a_pred) ** 2))
    ss_tot = float(np.sum((at - np.mean(at)) ** 2))
    r2 = float(1.0 - ss_res / max(ss_tot, 1e-15))

    terms = {name: float(val) for name, val in zip(names, xi) if abs(val) > 0.0}
    eqn_parts = [f"{val:+.4f}*{name}" for name, val in terms.items()]
    equation_str = "x'' = " + (" ".join(eqn_parts) if eqn_parts else "0")

    return {
        "terms": terms,
        "all_coefficients": dict(zip(names, [float(v) for v in xi])),
        "equation": equation_str,
        "r2": r2,
        "cond_raw": cond_raw,
        "cond_norm": cond_norm,
        "t_trimmed": tt,
        "a_true_est": at,
        "a_pred": a_pred,
    }


def delay_dmd(
    t: np.ndarray, x: np.ndarray, delay_rows: int = 20, rank: int = 2
) -> dict[str, Any]:
    """Hankel delay-coordinate Exact Dynamic Mode Decomposition for continuous-time eigenvalue recovery."""
    t = np.asarray(t, dtype=np.float64)
    x = np.asarray(x, dtype=np.float64)
    dt = float(np.mean(np.diff(t)))
    L = min(max(4, delay_rows), x.size // 3)
    M = x.size - L
    H = np.vstack([x[i : i + M] for i in range(L)])

    X1, X2 = H[:, :-1], H[:, 1:]
    U, S, Vt = np.linalg.svd(X1, full_matrices=False)
    r = min(rank, S.size)
    Ur, Sr, Vtr = U[:, :r], S[:r], Vt[:r, :]

    A_tilde = (Ur.T @ X2 @ Vtr.T) / Sr[None, :]
    eigs_disc, W = np.linalg.eig(A_tilde)
    eigs_cont = np.log(eigs_disc) / dt

    modes = (X2 @ Vtr.T / Sr[None, :]) @ W
    b, _, _, _ = np.linalg.lstsq(modes, H[:, 0], rcond=None)
    t_rel = t[:M] - t[0]
    time_dynamics = np.exp(np.outer(eigs_cont, t_rel)) * b[:, None]
    x_recon = np.real((modes @ time_dynamics)[0, :])
    rel_err = float(np.linalg.norm(x[:M] - x_recon) / max(np.linalg.norm(x[:M]), 1e-15))

    return {
        "eigs_discrete": eigs_disc,
        "eigs_continuous": eigs_cont,
        "singular_values": S,
        "t_recon": t[:M],
        "x_recon": x_recon,
        "reconstruction_rel_error": rel_err,
    }
