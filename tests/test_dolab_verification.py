"""Cross-OS Pytest verification suite covering physics invariants, 20 repaired schemas, and the standalone cross-OS web app."""

from __future__ import annotations

import json
import urllib.request
from pathlib import Path

import numpy as np
import pytest

from dolab import (
    CANONICAL_EXPERIMENTS,
    ExperimentConfig,
    compute_basin_of_attraction,
    compute_ftle_chaos_map,
    compute_spectrum,
    correlation_dimension_2d,
    delay_dmd,
    discover_sindy_model,
    duffing_jac,
    duffing_rhs,
    duffing_saddle_manifolds,
    estimate_linear_parameters,
    fast_bifurcation_sweep,
    helmholtz_escape_ensemble,
    linear_analytical_solution,
    load_experiment_catalog,
    lyapunov_spectrum_2d,
    rk4_convergence_benchmark,
    sample_stroboscopic_duffing,
    solve_coupled_2dof,
    solve_duffing,
    solve_linear_exact_energy,
    solve_vdp,
    zero_one_chaos_test,
)
from dolab._launcher import start_server


@pytest.mark.parametrize(
    "params",
    [
        dict(m=1.0, c=0.0, k=4.0, x0=1.2, v0=-0.5, F0=0.0, omega_d=2.0),
        dict(m=1.5, c=0.4, k=6.0, x0=1.0, v0=0.2, F0=1.2, omega_d=1.8),
        dict(m=1.0, c=4.0, k=4.0, x0=1.0, v0=2.0, F0=0.8, omega_d=1.5),
        dict(m=1.0, c=6.0, k=4.0, x0=1.0, v0=-1.0, F0=1.0, omega_d=1.2),
        dict(m=1.0, c=0.0, k=4.0, x0=0.5, v0=-0.3, F0=1.0, omega_d=2.0),
    ],
    ids=["undamped", "underdamped", "critically_damped", "overdamped", "secular_resonance"],
)
def test_linear_analytical_and_exact_energy_balance(params: dict) -> None:
    t = np.linspace(0.0, 20.0, 2001)
    ana = linear_analytical_solution(t, **params)
    num = solve_linear_exact_energy(t, **params)
    assert np.max(np.abs(ana["x"] - num["x"])) < 1e-9
    assert np.max(np.abs(ana["v"] - num["v"])) < 1e-9
    e_scale = max(1.0, float(np.max(num["total_energy"])))
    assert num["max_balance_error"] < 1e-9 * e_scale


def test_coupled_2dof_normal_modes_and_conservation() -> None:
    t = np.linspace(0.0, 20.0, 1001)
    res = solve_coupled_2dof(t, m1=1.0, m2=1.5, k1=4.0, k2=2.0, k3=5.0)
    assert res["m_ortho_error"] < 1e-14
    assert res["modal_k_error"] < 1e-14
    assert np.max(np.abs(res["total_energy"] - res["total_energy"][0])) < 1e-8


def test_vdp_automatic_stiffness_routing() -> None:
    r_nonstiff = solve_vdp(t_end=20.0, mu=1.0, solver="auto")
    r_stiff = solve_vdp(t_end=250.0, mu=100.0, solver="auto")
    assert r_nonstiff["solver_used"] == "RK45"
    assert r_stiff["solver_used"] == "Radau"
    assert r_stiff["nfev"] < 15000


def test_duffing_lyapunov_liouville_invariant_and_chaos_separation() -> None:
    T = 2.0 * np.pi / 1.2
    l_per = lyapunov_spectrum_2d(
        duffing_rhs,
        duffing_jac,
        (0.1, 0.0),
        (0.3, -1.0, 1.0, 0.20, 1.2),
        dt_qr=T / 4.0,
        n_transient=50,
        n_steps=200,
        expected_trace=-0.3,
    )
    l_cha = lyapunov_spectrum_2d(
        duffing_rhs,
        duffing_jac,
        (0.1, 0.0),
        (0.3, -1.0, 1.0, 0.50, 1.2),
        dt_qr=T / 4.0,
        n_transient=60,
        n_steps=350,
        expected_trace=-0.3,
    )
    assert l_per["liouville_error"] < 1e-4
    assert l_per["lambda_1"] < 0.0
    assert l_cha["liouville_error"] < 1e-4
    assert l_cha["lambda_1"] > 0.08
    assert 2.15 < l_cha["d_ky_flow"] < 2.40


def test_zero_one_chaos_test_and_correlation_dimension() -> None:
    xp_per, _ = sample_stroboscopic_duffing(gamma=0.20, n_trans=60, n_points=300)
    xp_cha, vp_cha = sample_stroboscopic_duffing(gamma=0.50, n_trans=60, n_points=800)
    k_per = zero_one_chaos_test(xp_per)
    k_cha = zero_one_chaos_test(xp_cha)
    assert k_per["K"] < 0.1
    assert k_cha["K"] > 0.9
    d2 = correlation_dimension_2d(xp_cha, vp_cha, theiler=10)
    assert 0.7 < d2["d2_gp"] < 1.35


def test_manifolds_bifurcation_basin_ftle_and_escape() -> None:
    mf = duffing_saddle_manifolds(delta=0.25)
    assert mf["lambda_u"] > 0.0 and mf["lambda_s"] < 0.0
    assert mf["wu_plus_energy_monotone"]

    bif = fast_bifurcation_sweep(0.18, 0.52, n_gamma=60, n_trans=40, n_keep=16)
    assert bif["first_chaotic_gamma"] is not None

    basin = compute_basin_of_attraction(grid_n=12, t_end=25.0)
    assert basin["basin_sign"].shape == (12, 12)

    ftle = compute_ftle_chaos_map(grid_n=6, t_burn=20.0, n_renorm=10)
    assert ftle["ftle_grid"].shape == (6, 6)

    esc = helmholtz_escape_ensemble(n_ensemble=80, t_end=80.0)
    assert esc["escaped_count"] > 20


def test_spectral_parseval_and_system_identification() -> None:
    fs = 200.0
    t = np.arange(0.0, 20.0, 1.0 / fs)
    sig = 2.0 * np.cos(2.0 * np.pi * 3.5 * t) + 0.75 * np.cos(2.0 * np.pi * 9.25 * t)
    spec = compute_spectrum(t, sig)
    assert spec["dominant_freq_hz"] == pytest.approx(3.5, abs=0.05)
    assert spec["dominant_amplitude"] == pytest.approx(2.0, abs=0.02)
    assert spec["parseval_rel_error"] < 1e-3

    rng = np.random.default_rng(7)
    t_id = np.linspace(0.0, 15.0, 751)
    sol = solve_linear_exact_energy(t_id, 1.0, 0.35, 4.0, 1.2, -0.4)
    x_obs = sol["x"] + rng.normal(0.0, 0.02, size=t_id.size)
    nls = estimate_linear_parameters(t_id, x_obs)
    assert nls["c"] == pytest.approx(0.35, abs=0.02)
    assert nls["k"] == pytest.approx(4.0, abs=0.05)

    dmd = delay_dmd(t_id, sol["x"], delay_rows=20, rank=2)
    reals = np.real(dmd["eigs_continuous"])
    imags = np.abs(np.imag(dmd["eigs_continuous"]))
    assert np.allclose(reals, -0.175, atol=1e-4)
    assert np.allclose(imags, np.sqrt(4.0 - 0.175**2), atol=1e-4)

    t_s = np.arange(0.0, 40.0, 0.01)
    sol_d = solve_duffing(t_s, 0.3, -1.0, 1.0, 0.5, 1.2, y0=(0.5, 0.2))
    x_d_noisy = sol_d["x"] + rng.normal(0.0, 0.005, size=t_s.size)
    sindy = discover_sindy_model(t_s, x_d_noisy, omega_drive=1.2, threshold=0.08)
    assert set(sindy["terms"].keys()) == {"x", "v", "x^3", "cos(wt)"}
    assert sindy["terms"]["x"] == pytest.approx(1.0, abs=0.03)
    assert sindy["terms"]["v"] == pytest.approx(-0.3, abs=0.03)
    assert sindy["terms"]["x^3"] == pytest.approx(-1.0, abs=0.03)
    assert sindy["terms"]["cos(wt)"] == pytest.approx(0.5, abs=0.03)


def test_rk4_fourth_order_convergence() -> None:
    conv = rk4_convergence_benchmark()
    assert all(3.85 < order < 4.10 for order in conv["observed_orders"])


def test_all_20_canonical_experiment_schemas_valid_and_ascii_clean() -> None:
    exp_dir = Path(__file__).resolve().parents[1] / "experiments"
    disk_files = sorted(p.name for p in exp_dir.glob("*.json"))
    assert len(CANONICAL_EXPERIMENTS) == 20
    assert len(disk_files) == 20
    loaded = load_experiment_catalog(exp_dir)
    assert len(loaded) == 20
    for fname, cfg in loaded.items():
        assert "\u200b" not in fname
        assert fname.endswith(".json")
        reparsed = ExperimentConfig.model_validate_json(cfg.model_dump_json())
        assert reparsed.name == cfg.name


def test_cross_os_web_server_and_pwa_assets() -> None:
    server, url = start_server(host="127.0.0.1", port=0)
    try:
        with urllib.request.urlopen(f"{url}/api/health", timeout=5) as resp:
            assert resp.status == 200
            health = json.loads(resp.read().decode("utf-8"))
            assert health["status"] == "ok"

        with urllib.request.urlopen(f"{url}/api/experiments", timeout=5) as resp:
            assert resp.status == 200
            exps = json.loads(resp.read().decode("utf-8"))
            assert len(exps) == 20

        for asset in ("/", "/styles.css", "/physics.js", "/app.js", "/experiments_data.js", "/manifest.json", "/sw.js", "/icon.svg"):
            with urllib.request.urlopen(f"{url}{asset}", timeout=5) as resp:
                assert resp.status == 200
                assert len(resp.read()) > 100
    finally:
        server.shutdown()
