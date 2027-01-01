"""Damped-Oscillator-Laboratory (dolab) — Verified Computational Physics Engine."""

from dolab.chaos_and_global import (
    compute_basin_of_attraction,
    compute_ftle_chaos_map,
    correlation_dimension_2d,
    fast_bifurcation_sweep,
    fast_continuation_sweep,
    kaplan_yorke_dimension,
    lyapunov_spectrum_2d,
    sample_stroboscopic_duffing,
    zero_one_chaos_test,
)
from dolab.linear_and_coupled import (
    compute_frequency_response,
    linear_analytical_solution,
    solve_coupled_2dof,
    solve_linear_exact_energy,
)
from dolab.nonlinear_and_stiff import (
    duffing_equilibria,
    duffing_jac,
    duffing_rhs,
    duffing_saddle_manifolds,
    helmholtz_escape_ensemble,
    rk4_convergence_benchmark,
    solve_duffing,
    solve_vdp,
    vdp_jac,
    vdp_rhs,
)
from dolab.schemas import CANONICAL_EXPERIMENTS, ExperimentConfig, load_experiment_catalog
from dolab.spectral_and_sysid import (
    compute_spectrum,
    delay_dmd,
    discover_sindy_model,
    estimate_linear_parameters,
)

__version__ = "2.0.0"

__all__ = [
    "CANONICAL_EXPERIMENTS",
    "ExperimentConfig",
    "load_experiment_catalog",
    "linear_analytical_solution",
    "solve_linear_exact_energy",
    "compute_frequency_response",
    "solve_coupled_2dof",
    "duffing_rhs",
    "duffing_jac",
    "duffing_equilibria",
    "solve_duffing",
    "duffing_saddle_manifolds",
    "vdp_rhs",
    "vdp_jac",
    "solve_vdp",
    "helmholtz_escape_ensemble",
    "rk4_convergence_benchmark",
    "lyapunov_spectrum_2d",
    "kaplan_yorke_dimension",
    "sample_stroboscopic_duffing",
    "zero_one_chaos_test",
    "correlation_dimension_2d",
    "fast_bifurcation_sweep",
    "fast_continuation_sweep",
    "compute_basin_of_attraction",
    "compute_ftle_chaos_map",
    "compute_spectrum",
    "estimate_linear_parameters",
    "discover_sindy_model",
    "delay_dmd",
]
