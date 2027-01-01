// Auto-generated from the 20 Pydantic-validated JSON files in experiments/
window.DOLAB_EXPERIMENTS = {
  "advanced_chaos_map.json": {
    "name": "Advanced 2-Parameter FTLE Chaos Map",
    "category": "chaos",
    "description": "[REPAIRED from 1-byte defect] Two-parameter (gamma, omega) finite-time Lyapunov map for double-well Duffing.",
    "model": "duffing",
    "analysis": "ftle_map",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "gamma_min": 0.2,
      "gamma_max": 0.55,
      "omega_min": 0.9,
      "omega_max": 1.4,
      "grid_n": 14
    },
    "initial_state": [
      0.1,
      0.0
    ],
    "t_end": 90.0,
    "solver": "auto",
    "seed": 42
  },
  "attractor_dimension.json": {
    "name": "Strange Attractor Dimension Benchmark",
    "category": "chaos",
    "description": "Kaplan-Yorke, Grassberger-Procaccia D2, and Takens MLE dimensions on chaotic Holmes Duffing.",
    "model": "duffing",
    "analysis": "dimension",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "gamma": 0.5,
      "omega": 1.2,
      "n_poincare": 1200,
      "theiler": 10
    },
    "initial_state": [
      0.1,
      0.0
    ],
    "t_end": 400.0,
    "solver": "auto",
    "seed": 42
  },
  "bifurcation_scan.json": {
    "name": "Holmes Duffing Period-Doubling Bifurcation Scan",
    "category": "bifurcation",
    "description": "Vectorized RK4 stroboscopic bifurcation diagram across forcing amplitude gamma.",
    "model": "duffing",
    "analysis": "bifurcation",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "omega": 1.2,
      "gamma_min": 0.15,
      "gamma_max": 0.55,
      "n_gamma": 200,
      "n_trans": 80,
      "n_keep": 24
    },
    "initial_state": [
      0.5,
      0.0
    ],
    "t_end": 100.0,
    "solver": "auto",
    "seed": 42
  },
  "chaotic_saddle.json": {
    "name": "Chaotic Saddle & Unstable Invariant Set",
    "category": "escape",
    "description": "[REPAIRED from 1-byte defect] Ensemble survival distribution probing the chaotic saddle in a driven Helmholtz well.",
    "model": "helmholtz",
    "analysis": "escape",
    "parameters": {
      "beta": 0.1,
      "F": 0.11,
      "omega": 0.85,
      "n_ensemble": 400,
      "escape_x": 2.0
    },
    "initial_state": [
      0.0,
      0.0
    ],
    "t_end": 120.0,
    "solver": "auto",
    "seed": 42
  },
  "complex_case.json": {
    "name": "Strongly Chaotic Double-Well Duffing",
    "category": "chaos",
    "description": "Full Lyapunov spectrum, 0-1 test, and Poincare section in the chaotic regime (gamma=0.50).",
    "model": "duffing",
    "analysis": "lyapunov",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "gamma": 0.5,
      "omega": 1.2
    },
    "initial_state": [
      0.1,
      0.0
    ],
    "t_end": 300.0,
    "solver": "auto",
    "seed": 42
  },
  "convergence_study.json": {
    "name": "Fourth-Order RK4 Convergence Study",
    "category": "validation",
    "description": "Step-halving convergence verification against exact undamped harmonic oscillator solution.",
    "model": "linear",
    "analysis": "convergence",
    "parameters": {
      "m": 1.0,
      "c": 0.0,
      "k": 4.0,
      "dts": [
        0.1,
        0.05,
        0.025,
        0.0125
      ]
    },
    "initial_state": [
      1.0,
      0.0
    ],
    "t_end": 10.0,
    "solver": "auto",
    "seed": 42
  },
  "crisis_analysis.json": {
    "name": "Interior Crisis & Attractor Widening Scan",
    "category": "bifurcation",
    "description": "Forward and backward continuation across chaotic attractor-widening crisis threshold.",
    "model": "duffing",
    "analysis": "crisis",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "omega": 1.2,
      "gamma_min": 0.25,
      "gamma_max": 0.55,
      "n_gamma": 120
    },
    "initial_state": [
      0.5,
      0.0
    ],
    "t_end": 120.0,
    "solver": "auto",
    "seed": 42
  },
  "escape_dynamics.json": {
    "name": "Helmholtz Potential Escape Dynamics",
    "category": "escape",
    "description": "[REPAIRED from 1-byte defect] Barrier-crossing escape statistics over Thompson-Stewart cubic potential.",
    "model": "helmholtz",
    "analysis": "escape",
    "parameters": {
      "beta": 0.1,
      "F": 0.125,
      "omega": 0.85,
      "n_ensemble": 400,
      "escape_x": 2.0
    },
    "initial_state": [
      0.0,
      0.0
    ],
    "t_end": 100.0,
    "solver": "auto",
    "seed": 42
  },
  "global_phase_space.json": {
    "name": "Global Phase Space & Basins of Attraction",
    "category": "global",
    "description": "Vectorized 40x40 initial-condition grid classifying left-well vs. right-well asymptotic basins.",
    "model": "duffing",
    "analysis": "basin",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "gamma": 0.25,
      "omega": 1.2,
      "grid_n": 40,
      "x_lim": 2.0,
      "v_lim": 2.0
    },
    "initial_state": [
      0.0,
      0.0
    ],
    "t_end": 35.0,
    "solver": "auto",
    "seed": 42
  },
  "intermittency.json": {
    "name": "Intermittency Near Tangent Bifurcation",
    "category": "chaos",
    "description": "Long-trajectory stroboscopic analysis probing intermittent laminar/chaotic switching near gamma=0.385.",
    "model": "duffing",
    "analysis": "intermittency",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "gamma": 0.385,
      "omega": 1.2
    },
    "initial_state": [
      0.1,
      0.0
    ],
    "t_end": 300.0,
    "solver": "auto",
    "seed": 42
  },
  "lyapunov_scan.json": {
    "name": "1D Lyapunov Spectrum Scan vs. Forcing",
    "category": "chaos",
    "description": "Tracks largest Lyapunov exponent across forcing amplitude gamma to pinpoint onset of chaos.",
    "model": "duffing",
    "analysis": "lyapunov_scan",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "omega": 1.2,
      "gamma_min": 0.18,
      "gamma_max": 0.52,
      "n_gamma": 25
    },
    "initial_state": [
      0.1,
      0.0
    ],
    "t_end": 150.0,
    "solver": "auto",
    "seed": 42
  },
  "lyapunov_validation.json": {
    "name": "Liouville Trace Invariant Lyapunov Validation",
    "category": "validation",
    "description": "Verifies Benettin-Wolf QR exponent sum equals -delta to high precision.",
    "model": "duffing",
    "analysis": "lyapunov",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "gamma": 0.5,
      "omega": 1.2
    },
    "initial_state": [
      0.1,
      0.0
    ],
    "t_end": 250.0,
    "solver": "auto",
    "seed": 42
  },
  "manifold_duffing.json": {
    "name": "Unforced Double-Well Saddle Manifolds",
    "category": "global",
    "description": "Computes unstable (W^u) and stable (W^s) separatrix branches from the origin saddle equilibrium.",
    "model": "duffing",
    "analysis": "manifold",
    "parameters": {
      "delta": 0.25,
      "alpha": -1.0,
      "beta": 1.0,
      "gamma": 0.0,
      "omega": 1.0,
      "r_max": 2.4
    },
    "initial_state": [
      0.0,
      0.0
    ],
    "t_end": 25.0,
    "solver": "auto",
    "seed": 42
  },
  "multistability.json": {
    "name": "Forward/Backward Hysteresis & Multistability",
    "category": "bifurcation",
    "description": "Bidirectional continuation sweep exposing coexisting attractors and hysteresis jump.",
    "model": "duffing",
    "analysis": "continuation",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "omega": 1.2,
      "gamma_min": 0.18,
      "gamma_max": 0.52,
      "n_gamma": 100
    },
    "initial_state": [
      0.5,
      0.0
    ],
    "t_end": 100.0,
    "solver": "auto",
    "seed": 42
  },
  "period_doubling_case.json": {
    "name": "Period-2 Subharmonic Orbit",
    "category": "duffing",
    "description": "Holmes Duffing after first period-doubling bifurcation (gamma=0.28).",
    "model": "duffing",
    "analysis": "lyapunov",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "gamma": 0.28,
      "omega": 1.2
    },
    "initial_state": [
      0.1,
      0.0
    ],
    "t_end": 200.0,
    "solver": "auto",
    "seed": 42
  },
  "periodic_case.json": {
    "name": "Period-1 Forced Duffing Orbit",
    "category": "duffing",
    "description": "Regular period-1 orbit confined to a single potential well (gamma=0.20, K=0.0).",
    "model": "duffing",
    "analysis": "lyapunov",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "gamma": 0.2,
      "omega": 1.2
    },
    "initial_state": [
      0.1,
      0.0
    ],
    "t_end": 200.0,
    "solver": "auto",
    "seed": 42
  },
  "periodic_windows.json": {
    "name": "Periodic Windows Embedded in Chaos",
    "category": "bifurcation",
    "description": "[REPAIRED from 1-byte defect] High-resolution scan isolating period-5 and period-4 windows inside chaos (gamma in [0.32, 0.44]).",
    "model": "duffing",
    "analysis": "periodic_windows",
    "parameters": {
      "delta": 0.3,
      "alpha": -1.0,
      "beta": 1.0,
      "omega": 1.2,
      "gamma_min": 0.32,
      "gamma_max": 0.44,
      "n_gamma": 160,
      "n_trans": 80,
      "n_keep": 28
    },
    "initial_state": [
      0.5,
      0.0
    ],
    "t_end": 120.0,
    "solver": "auto",
    "seed": 42
  },
  "solver_sensitivity_case.json": {
    "name": "Stiff Van der Pol Solver Sensitivity Benchmark",
    "category": "validation",
    "description": "Compares explicit RK45 vs. implicit Radau with analytic Jacobian on stiff relaxation oscillations (mu=100).",
    "model": "van_der_pol",
    "analysis": "solver_sensitivity",
    "parameters": {
      "mu": 100.0,
      "A": 0.0,
      "omega": 1.0
    },
    "initial_state": [
      2.0,
      0.0
    ],
    "t_end": 250.0,
    "solver": "auto",
    "seed": 42
  },
  "system_id_linear.json": {
    "name": "Linear Oscillator Parameter & DMD Identification",
    "category": "sysid",
    "description": "Noisy damped linear oscillator benchmark for NLS parameter estimation, SINDy, and delay-coordinate DMD.",
    "model": "linear",
    "analysis": "sysid_linear",
    "parameters": {
      "m": 1.0,
      "c": 0.35,
      "k": 4.0,
      "noise_std": 0.02
    },
    "initial_state": [
      1.2,
      -0.4
    ],
    "t_end": 15.0,
    "solver": "auto",
    "seed": 42
  },
  "transient_chaos.json": {
    "name": "Transient Chaos Lifetime Statistics",
    "category": "escape",
    "description": "Exponential survival decay rate and escape-time distribution in a leaky Helmholtz potential.",
    "model": "helmholtz",
    "analysis": "escape",
    "parameters": {
      "beta": 0.1,
      "F": 0.115,
      "omega": 0.85,
      "n_ensemble": 400,
      "escape_x": 2.0
    },
    "initial_state": [
      0.0,
      0.0
    ],
    "t_end": 120.0,
    "solver": "auto",
    "seed": 42
  }
};
