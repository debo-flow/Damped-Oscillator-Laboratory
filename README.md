# Damped-Oscillator-Laboratory

**A Computational Physics, Nonlinear Dynamics, Quantitative Chaos, Global Phase-Space Geometry, and Data-Driven System Identification Engine in Python**

[![Language: Python 3.8+](https://img.shields.io/badge/Python-3.8%2B-3776AB.svg?logo=python&logoColor=white)](https://www.python.org/)
[![Scientific Stack: NumPy | SciPy | Matplotlib](https://img.shields.io/badge/Stack-NumPy%20%7C%20SciPy%20%7C%20Matplotlib-013243.svg)](https://scipy.org/)
[![Testing: pytest | unittest](https://img.shields.io/badge/Tests-pytest%20%7C%20unittest-2ea44f.svg)](https://docs.pytest.org/)
[![Architecture: Milestones 1--20](https://img.shields.io/badge/Milestones-1%E2%80%9320%20Integrated-blueviolet.svg)](#5-milestone-120-development-history)
[![Release: v20.0.0](https://img.shields.io/badge/Release-v20.0.0-informational.svg)](https://github.com/debo-flow/Damped-Oscillator-Laboratory/releases)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

---

## Table of Contents

1. [Project Overview and Scientific Introduction](#1-project-overview-and-scientific-introduction)
2. [Key Features Summary](#2-key-features-summary)
3. [Mathematical Foundation and Physics Models](#3-mathematical-foundation-and-physics-models)
4. [Complete Feature Catalogue (Categories A–S)](#4-complete-feature-catalogue-categories-as)
5. [Milestone 1–20 Development History](#5-milestone-120-development-history)
6. [Numerical Methods and Adaptive ODE Solvers](#6-numerical-methods-and-adaptive-ode-solvers)
7. [Nonlinear Dynamics, Chaos, and Global Phase-Space Geometry](#7-nonlinear-dynamics-chaos-and-global-phase-space-geometry)
8. [Data-Driven System Identification and Reduced-Order Modeling](#8-data-driven-system-identification-and-reduced-order-modeling)
9. [Scientific Validation Methodology](#9-scientific-validation-methodology)
10. [Performance, Benchmarking, and Resource Safeguards](#10-performance-benchmarking-and-resource-safeguards)
11. [Project Architecture and Repository Structure](#11-project-architecture-and-repository-structure)
12. [Installation and Execution Instructions](#12-installation-and-execution-instructions)
13. [Complete Application User Guide](#13-complete-application-user-guide)
14. [Scientific Visualization and Screenshots](#14-scientific-visualization-and-screenshots)
15. [Data Export and Reproducibility](#15-data-export-and-reproducibility)
16. [Testing and Quality Assurance](#16-testing-and-quality-assurance)
17. [Technology Stack](#17-technology-stack)
18. [Limitations and Scientific Considerations](#18-limitations-and-scientific-considerations)
19. [Project Roadmap](#19-project-roadmap)
20. [Contributing Guidelines](#20-contributing-guidelines)
21. [License, Citation, and Acknowledgements](#21-license-citation-and-acknowledgements)
22. [Frequently Asked Questions (FAQ)](#22-frequently-asked-questions-faq)

---

## 1. Project Overview and Scientific Introduction

### What is a Damped Oscillator?
A damped oscillator is a dynamical system in which an inertial mass or state variable displaced from equilibrium experiences both a restoring force and a dissipative (frictional or resistive) force. While the restoring force drives the system toward equilibrium and promotes oscillation, the dissipative mechanism extracts mechanical energy from the state, governing whether perturbations decay monotonically, oscillate with decaying amplitude, or—when paired with external driving or nonlinear feedback—settle into sustained periodic or chaotic attractors.

### Importance in Classical Mechanics and Real-World Applications
In classical mechanics and applied physics, the damped harmonic oscillator is the canonical local approximation for any system near a non-degenerate stable equilibrium. Beyond linear mechanics, extensions incorporating nonlinear restoring forces or state-dependent damping model a vast spectrum of physical phenomena:
* **Structural & Mechanical Engineering:** Seismic isolation, aeroelastic flutter, suspension damping, and nonlinear beam buckling (Duffing hardening/softening regimes).
* **Electrodynamics & RF Circuits:** RLC tank circuits, triode/tunnel-diode self-sustained oscillators, and phase-locked loops (Van der Pol relaxation regimes).
* **Acoustics, Optics & MEMS:** Driven micro-cantilever resonators, hysteresis jumps in optical cavities, and normal-mode energy transfer in coupled waveguides.
* **Biophysics & Neuroscience:** Pacemaker rhythm generation and action-potential firing approximations derived from relaxation oscillators.

### Motivation and Computational Physics Objectives
Basic oscillator calculators evaluate closed-form algebraic formulas for linear textbook cases. However, as soon as cubic stiffness ($\alpha x^3$), position-dependent damping ($-\mu(1-x^2)\dot{x}$), and periodic forcing ($F_0\cos(\omega t)$) are introduced, closed-form analytical solutions cease to exist. Studying these systems requires a rigorous **computational physics laboratory** capable of:
1. Integrating stiff and non-stiff differential equations with controlled local truncation error.
2. Distinguishing transient motion from long-time asymptotic attractors.
3. Tracking equilibria and periodic orbits across parameter space to locate stability transitions (bifurcations).
4. Quantifying sensitive dependence on initial conditions (Lyapunov exponents) and strange-attractor fractal geometry ($D_{KY}, D_{\text{box}}, D_2$).
5. Propagating global stable and unstable invariant manifolds ($W^s, W^u$) around hyperbolic saddles.
6. Recovering unknown parameters and sparse governing differential equations directly from noisy time-series observations.

### Epistemological Framework: Five Distinct Operational Domains
`Damped-Oscillator-Laboratory` is architected around strict scientific transparency. It explicitly separates five operational domains so users never confuse a numerical artifact with a mathematical theorem:

| Domain | Role in the Laboratory | Epistemological Status |
| :--- | :--- | :--- |
| **1. Analytical Physics** | Closed-form solutions for free/forced linear damped oscillators and harmonic limits ($\mu=0, \alpha=0$). | Exact mathematical truth within linear model assumptions; used as the ground-truth benchmark for numerical solvers. |
| **2. Numerical Simulation** | Discrete time-stepping integration (`RK45`, `DOP853`, `BDF`, `Radau`, `RK23`, `LSODA`) of initial value problems. | Approximate trajectories subject to step-size adaptation, floating-point roundoff, and tolerance bounds (`rtol`, `atol`). |
| **3. Nonlinear Dynamics** | Stroboscopic Poincaré maps, Floquet multipliers, continuation branches, invariant manifolds, and crisis/intermittency detectors. | Empirical geometric and topological diagnostics identifying **candidate** bifurcations, homoclinic returns, and attractors. |
| **4. Computational Experimentation** | Parameter sweeps, basin-of-attraction grid sampling, initial-condition sensitivity studies, and data-driven SINDy/DMD discovery. | Reproducible numerical experiments controlled via JSON presets, deterministic seeds, and environment provenance manifests. |
| **5. Scientific Validation** | Analytical RMSE checks, tolerance-refinement convergence, work-energy balance residuals, and analytical Jacobian/Lyapunov tests. | Quantitative verification that numerical implementations obey known physical conservation and stability laws. |

### Intended Audience
* **Physics & Engineering Students:** Exploring damping regimes, resonance, normal modes, phase portraits, and the transition from periodicity to chaos.
* **Computational Physicists & Applied Mathematicians:** Investigating Benettin vs. QR Lyapunov spectra, Floquet stability, invariant manifold propagation, and SINDy/DMD system identification.
* **Scientific Software Engineers:** Studying modular Python simulation architecture, automated mathematical regression testing, and reproducible numerical workflows.

---

## 2. Key Features Summary

* **Linear, Coupled & Driven Physics Engine:** Simulates underdamped, critically damped, and overdamped regimes, sinusoidal forcing, frequency-response resonance curves, FFT/PSD spectra, and multi-degree-of-freedom (MDOF) normal modes.
* **Nonlinear Duffing & Van der Pol Laboratories:** Models hardening/softening/double-well Duffing potentials ($\alpha x^3$) and autonomous/forced Van der Pol oscillators ($-\mu(1-x^2)\dot{x}$) across near-sinusoidal and stiff relaxation regimes.
* **Stroboscopic Poincaré & Recurrence Diagnostics:** Cubic-spline stroboscopic phase-space interpolation at multiples of the driving period $T_{\text{drive}} = 2\pi/\omega$, automated Euclidean cluster periodicity classification, and binary recurrence matrices.
* **Quantitative Chaos & Full Lyapunov Spectrum:** Implements both Benettin's continuous renormalization for the Largest Lyapunov Exponent ($\lambda_{\max}$) and full variational tangent-space integration ($\dot{V} = JV$) with QR decomposition to extract ordered spectra ($\lambda_1 \ge \dots \ge \lambda_n$) and the Kaplan–Yorke dimension ($D_{KY}$).
* **Attractor Geometry & Fractal Scaling:** Computes phase-space bounding boxes, centroids, Box-Counting dimension ($D_{\text{box}}$), and Grassberger–Procaccia Correlation dimension ($D_2$) with automated $R^2 > 0.95$ quality guards and $O(N^2)$ downsampling safeguards.
* **Continuation, Bifurcations & Basins of Attraction:** Tracks equilibrium branches via `fsolve` and adaptive $\Delta p$ stepping, computes Monodromy matrices and Floquet multipliers ($\rho_i$), flags Saddle-Node, Hopf, Period-Doubling, and Torus candidates, and maps 2D basins of attraction.
* **Global Invariant Manifolds & Separatrices:** Classifies hyperbolic equilibria, integrates local stable ($E^s$) and unstable ($E^u$) eigenvectors backward and forward in time to approximate $W^s$ and $W^u$, computes arc length and planar curvature, and flags homoclinic return candidates.
* **Crises, Intermittency & Multi-Diagnostic Classification:** Segments laminar and burst phases, fits power-law scaling $\langle L \rangle \sim |\mu - \mu_c|^{-\gamma}$, fits chaotic-saddle exponential survival laws $P(\tau > t) \approx e^{-\kappa t}$, detects interior/boundary crises, and synthesizes evidence via `ChaosClassifier`.
* **Data-Driven System Identification (SINDy, DMD, EDMD, POD):** Recovers physical parameters with Fisher Information Matrix ($H \approx J^T J$) conditioning diagnostics, discovers sparse governing ODEs via Sequential Thresholded Least Squares (STLSQ), extracts Exact DMD and dictionary-lifted Koopman EDMD modes, and builds Proper Orthogonal Decomposition (POD) reduced-order models.
* **High-Performance Validation & Unified CLI:** Provides solver routing (`NumericalBackend`), memory-safe sample truncation (`max_samples`), `ProcessPoolExecutor` parallel sweeps, `@time_it` / `@profile_it` decorators, tolerance-convergence studies, and a master CLI orchestrator (`src/laboratory.py`).

---

## 3. Mathematical Foundation and Physics Models

### A. Simple Harmonic Oscillator (Undamped, Unforced Limit)
$$\quad m\ddot{x} + kx = 0$$
* **Variables & Parameters:**
  * $x(t) \in \mathbb{R}$: Oscillator displacement from equilibrium $[\text{m}]$.
  * $\dot{x}(t) = v(t) \in \mathbb{R}$: Oscillator velocity $[\text{m/s}]$.
  * $\ddot{x}(t) \in \mathbb{R}$: Oscillator acceleration $[\text{m/s}^2]$.
  * $m > 0$: Inertial mass $[\text{kg}]$.
  * $k > 0$: Linear Hookean restoring stiffness $[\text{N/m}]$.
* **Natural Angular Frequency:**
  $$\omega_0 = \sqrt{\frac{k}{m}} \quad [\text{rad/s}]$$
* **Physical Meaning & Phase Space:** With zero dissipation, mechanical energy $E = \frac{1}{2}mv^2 + \frac{1}{2}kx^2$ is strictly conserved ($\dot{E} = 0$). Given initial state $(x_0, v_0)$, the analytical solution is $x(t) = x_0\cos(\omega_0 t) + \frac{v_0}{\omega_0}\sin(\omega_0 t)$, tracing closed elliptical orbits around the neutral center $(0,0)$ in $(x, v)$ phase space.
* **Assumptions & Limitations:** Assumes a massless, ideally linear spring and zero friction. Valid only for small displacements where higher-order Taylor terms of the potential $U(x)$ are negligible.

### B. Linear Viscously Damped Harmonic Oscillator
$$m\ddot{x} + c\dot{x} + kx = 0 \quad \Longleftrightarrow \quad \ddot{x} + 2\zeta\omega_0\dot{x} + \omega_0^2 x = 0$$
* **Variables & Parameters:**
  * $c \ge 0$ (denoted $b$ in select nonlinear modules): Linear viscous damping coefficient $[\text{N}\cdot\text{s/m}]$.
  * $\zeta$: Dimensionless **damping ratio**:
    $$\zeta = \frac{c}{2\sqrt{mk}} = \frac{\gamma}{\omega_0}, \quad \text{where } \gamma = \frac{c}{2m}$$
* **Characteristic Eigenvalues:** Substituting $x(t) = e^{\lambda t}$ yields $\lambda_{1,2} = -\zeta\omega_0 \pm \omega_0\sqrt{\zeta^2 - 1}$, defining three dynamical regimes:
  1. **Underdamped Motion ($0 < \zeta < 1$):**
     * Eigenvalues are complex conjugates $\lambda_{1,2} = -\zeta\omega_0 \pm i\omega_d$ with **damped angular frequency**:
       $$\omega_d = \omega_0\sqrt{1 - \zeta^2}$$
     * Solution: $x(t) = e^{-\zeta\omega_0 t}\left(A\cos(\omega_d t) + B\sin(\omega_d t)\right)$.
     * Phase-Space & Stability: The equilibrium $(0,0)$ is an asymptotically **stable focus (spiral sink)**. Trajectories cross $x=0$ infinitely many times with quasi-period $T_d = 2\pi/\omega_d$ while decaying within the exponential envelope $\pm R_0 e^{-\zeta\omega_0 t}$.
  2. **Critically Damped Motion ($\zeta = 1$):**
     * Repeated real negative eigenvalue $\lambda_1 = \lambda_2 = -\omega_0$.
     * Solution: $x(t) = (C_1 + C_2 t)e^{-\omega_0 t}$.
     * Physical Meaning: Represents the sharp boundary between oscillatory and non-oscillatory decay, returning the state to equilibrium fastest without overshoot.
  3. **Overdamped Motion ($\zeta > 1$):**
     * Two distinct real negative eigenvalues $\lambda_\pm = -\omega_0\left(\zeta \pm \sqrt{\zeta^2 - 1}\right) < 0$.
     * Solution: $x(t) = C_1 e^{\lambda_+ t} + C_2 e^{\lambda_- t}$.
     * Phase-Space & Stability: The equilibrium $(0,0)$ is a **stable node**. Trajectories approach $(0,0)$ tangentially to the slow eigendirection $\lambda_+$ without oscillating.

### C. Energy Dissipation and Forced Linear Response
For a sinusoidally forced linear oscillator:
$$m\ddot{x} + c\dot{x} + kx = F_0\cos(\omega t + \phi)$$
* **Variables:** $F_0$ is the driving force amplitude $[\text{N}]$, $\omega$ is the driving angular frequency $[\text{rad/s}]$, and $\phi$ is the initial driving phase $[\text{rad}]$.
* **Work-Energy Law:** The instantaneous mechanical energy $E(t) = \frac{1}{2}mv^2 + \frac{1}{2}kx^2$ evolves according to:
  $$\frac{dE}{dt} = -c v^2 + F(t)v \implies E(t) - E(0) = -\int_0^t c\,v(\tau)^2\,d\tau + \int_0^t F(\tau)v(\tau)\,d\tau$$
  In the unforced case ($F_0 = 0$), $\dot{E}(t) = -c v^2 \le 0$ serves as a Lyapunov function proving global asymptotic stability of $(0,0)$ for any $c > 0, k > 0$.

### D. Coupled Multi-Degree-of-Freedom (MDOF) Oscillators
$$\mathbf{M}\ddot{\mathbf{x}} + \mathbf{C}\dot{\mathbf{x}} + \mathbf{K}\mathbf{x} = \mathbf{F}(t)$$
* **Variables:** $\mathbf{x}(t) \in \mathbb{R}^N$ is the displacement vector of $N$ coupled masses; $\mathbf{M}, \mathbf{C}, \mathbf{K} \in \mathbb{R}^{N\times N}$ are the mass, damping, and stiffness matrices.
* **Normal Modes:** For conservative free vibrations ($\mathbf{C}=\mathbf{0}, \mathbf{F}=\mathbf{0}$), synchronous harmonic solutions $\mathbf{x}(t) = \mathbf{u}e^{i\omega t}$ satisfy the generalized eigenvalue problem $(\mathbf{K} - \omega^2\mathbf{M})\mathbf{u} = \mathbf{0}$, yielding $N$ orthogonal normal modes and natural frequencies. Superposition of closely spaced modes produces periodic energy exchange (**beating**) between masses.

### E. Duffing Nonlinear Oscillator
$$m\ddot{x} + b\dot{x} + kx + \alpha x^3 = F_0\cos(\omega t) \quad \Longleftrightarrow \quad \begin{cases} \dot{x} = v \\ \dot{v} = \frac{1}{m}\left(-bv - kx - \alpha x^3 + F_0\cos(\omega t)\right) \end{cases}$$
* **Variables & Parameters:**
  * $b \ge 0$: Viscous damping coefficient.
  * $k \in \mathbb{R}$: Linear stiffness coefficient (positive for single-well, negative for double-well).
  * $\alpha \in \mathbb{R}$: Cubic nonlinear stiffness coefficient.
* **Equilibria & Potential Landscape:** The conservative restoring force derives from the quartic potential $U(x) = \frac{1}{2}kx^2 + \frac{1}{4}\alpha x^4$:
  * **Hardening ($\alpha > 0, k > 0$)** & **Softening ($\alpha < 0, k > 0$):** Nonlinearity bends the resonance curve, creating a frequency interval where two stable periodic orbits and one unstable periodic orbit coexist (hysteresis and jump phenomena). For $\alpha < 0$, trajectories exceeding the potential barrier $|x| > \sqrt{-k/\alpha}$ diverge to infinity.
  * **Double-Well Potential ($k < 0, \alpha > 0$):** Unforced equilibria satisfy $kx + \alpha x^3 = 0$, yielding a hyperbolic saddle at $(0,0)$ with Jacobian eigenvalues $\lambda = \frac{-b \pm \sqrt{b^2 - 4mk}}{2m}$ ($\lambda_1 > 0 > \lambda_2$) and two stable sinks at $(\pm\sqrt{-k/\alpha}, 0)$.

### F. Van der Pol Nonlinear Oscillator
$$\ddot{x} - \mu(1 - x^2)\dot{x} + x = F_0\cos(\omega t) \quad \Longleftrightarrow \quad \begin{cases} \dot{x} = v \\ \dot{v} = \mu(1 - x^2)v - x + F_0\cos(\omega t) \end{cases}$$
* **Variables & Parameters:**
  * $x, v$: Dimensionless state displacement and velocity.
  * $\mu \ge 0$: Dimensionless nonlinear damping control parameter.
* **Physical Mechanism (Self-Sustained Oscillations):**
  * Near the origin ($|x| \ll 1$), linearization yields $\ddot{x} - \mu\dot{x} + x = 0$ with eigenvalues $\lambda = \frac{\mu \pm \sqrt{\mu^2 - 4}}{2}$. For $\mu > 0$, $\text{Re}(\lambda) > 0$, so $(0,0)$ is an unstable focus ($0 < \mu < 2$) or unstable node ($\mu \ge 2$).
  * For $|x| > 1$, the nonlinear damping term $-\mu(1-x^2)\dot{x}$ becomes dissipative. By the Liénard theorem, the unforced system ($F_0=0, \mu>0$) possesses a unique, stable **limit cycle** in phase space.
* **Energy-Like Reference Diagnostic:**
  $$E_{\text{ref}}(t) = \frac{1}{2}v^2 + \frac{1}{2}x^2 \implies \frac{dE_{\text{ref}}}{dt} = v\dot{v} + x\dot{x} = \mu(1 - x^2)v^2 \quad (\text{for } F_0 = 0)$$
  *Note:* $E_{\text{ref}}$ is an energy-like diagnostic rather than conserved mechanical energy. Over one converged period $T$ of the limit cycle, energy growth inside $|x|<1$ balances dissipation outside $|x|>1$: $\frac{1}{T}\int_0^T \dot{E}_{\text{ref}}\,dt = 0$.

---

## 4. Complete Feature Catalogue (Categories A–S)

| Category | Module(s) | Purpose & Mathematical Foundation | Inputs $\to$ Outputs | Known Limitations |
| :--- | :--- | :--- | :--- | :--- |
| **A. Oscillator Modeling** | `damped_oscillator.py`, `coupled_oscillators.py`, `nonlinear_oscillators.py`, `van_der_pol.py`, `forcing.py` | Encapsulates state-space ODEs $\dot{\mathbf{y}} = f(t, \mathbf{y})$ for linear damped, sinusoidally forced, coupled MDOF, Duffing, and Van der Pol oscillators. | Physical parameters $(m, c/b, k, \alpha, \mu, F_0, \omega)$, initial state $(x_0, v_0)$, duration $\to$ State time series $(t, x, v)$. | `VanDerPolOscillator` raises `ValueError` if $\mu < 0$ or `duration <= 0`. |
| **B. Analytical Solutions** | `analytical_solution.py`, `damping_analysis.py` | Evaluates exact closed-form exponential/trigonometric solutions for linear oscillators across $\zeta < 1$, $\zeta = 1$, and $\zeta > 1$. | $(m, c, k, x_0, v_0, t) \to$ Exact analytical displacement $x_{\text{exact}}(t)$ and velocity $v_{\text{exact}}(t)$. | Valid strictly for linear equations ($\alpha = 0, \mu = 0$). |
| **C. Numerical Simulation** | `numerical_backend.py` | Standardized wrapper `NumericalBackend.robust_solve_ivp` around SciPy's `solve_ivp` with memory-safe array slicing and exception handling. | `fun, t_span, y0, method, rtol, atol, max_samples, t_eval` $\to$ Dict with `t, y, nfev, njev, nlu, success`. | Downsamples `t_eval` with a `UserWarning` if `len(t_eval) > max_samples`. |
| **D. Adaptive ODE Solvers** | `numerical_backend.py` | Advisory solver selector `recommend_solver(is_stiff, high_precision)` supporting `RK45`, `RK23`, `DOP853`, `Radau`, `BDF`, and `LSODA`. | Boolean flags `is_stiff`, `high_precision` $\to$ Solver string (`'RK45'`, `'DOP853'`, `'BDF'`, `'Radau'`). | Advisory only unless passed into `robust_solve_ivp`. |
| **E. Interactive & Scientific Visualization** | `phase_space.py`, `van_der_pol.py`, `chaos_analysis.py`, `bifurcation_analysis.py`, `global_phase_space.py` | Generates multi-panel Matplotlib figures for waveforms, phase space, Poincaré sections, bifurcations, manifolds, and convergence. | Simulation result dictionaries $\to$ Rendered Matplotlib figures (`plt.show()`). | 2D static/windowed Matplotlib figures; no browser GUI or 3D plots. |
| **F. Phase-Space Analysis** | `phase_space.py`, `van_der_pol.py` | Maps trajectories in $(x, v)$ coordinates, overlays multi-IC convergence onto limit cycles, and shades $\dot{E}_{\text{ref}} \gtrless 0$ regions. | Time series $(x(t), v(t))$ $\to$ Phase portraits and limit-cycle metrics (`max_amp`, `rms_amp`, `cycle_avg_dE_dt`). | Assumes 2D planar state projection $(x, v)$. |
| **G. Nonlinear Dynamics** | `nonlinear_oscillators.py`, `van_der_pol.py`, `spectral_analysis.py` | Analyzes frequency-response hysteresis jumps, harmonic generation via FFT/PSD, and peak/autocorrelation period estimation. | Time series $(t, x)$ $\to$ `peak_period`, `autocorr_period`, `autocorr_array`, harmonic spectra. | `find_peaks` period estimation returns `np.nan` if $< 2$ peaks exist. |
| **H. Bifurcation Analysis & Continuation** | `equilibrium_analysis.py`, `periodic_orbit_analysis.py`, `continuation.py`, `bifurcation_analysis.py` | Root-finding $f(\mathbf{x}^*, p)=0$ via `fsolve`, adaptive $\Delta p$ continuation, Monodromy matrix $\Phi(T_{\text{drive}})$ Floquet multipliers $\rho_i$, and Feigenbaum ratio $\delta_n$. | ODE function, parameter range, initial guess $\to$ Stability-labeled branch lists and bifurcation event candidates. | Natural parameter continuation stops if step size collapses below `dp_min`. |
| **I. Chaos Diagnostics** | `chaos_analysis.py`, `chaos_classification.py`, `transient_chaos.py`, `intermittency_analysis.py`, `crisis_analysis.py` | Stroboscopic cubic-spline Poincaré sections, cluster periodicity detection, recurrence matrices, escape rate $\kappa$, laminar scaling $\gamma$, crisis detection, and `ChaosEvidence`. | Post-transient $(t, x, v, \omega_{\text{drive}})$ or diagnostic dict $\to$ `ChaosEvidence` classification dataclass. | Candidate classifications depend on numerical tolerances (`tol=1e-2`). |
| **J. Lyapunov Exponents & Spectrum** | `lyapunov_analysis.py` | Central finite-difference Jacobian $J$, Benettin renormalization for $\lambda_{\max}$, and QR tangent-space integration $\dot{V}=JV$ for $\lambda_1 \ge \dots \ge \lambda_n$ and $D_{KY}$. | ODE function, `y0`, `t_max`, `tau_r`, `delta0`, `transient_time` $\to$ Running/final exponents, $\|Q^TQ-I\|$, $D_{KY}$. | Requires `variation < 0.05` over final $10\%$ of steps to flag `converged=True`. |
| **K. Invariant Manifolds** | `invariant_sets.py`, `manifold_analysis.py`, `global_phase_space.py` | Classifies hyperbolic equilibria and integrates normalized eigenvectors $\mathbf{x}^* \pm \epsilon\mathbf{v}_{s,u}$ backward ($W^s$) and forward ($W^u$) in time, computing arc length $s_k$ and curvature $\kappa$. | Equilibrium $\mathbf{x}^*$, eigenvector, `params`, `direction`, `epsilon`, `duration` $\to$ Two-sided branch trajectories. | Backward integration of $W^s$ can diverge over long times due to positive backward eigenvalues. |
| **L. Separatrix & Basin Analysis** | `separatrix_analysis.py`, `branch_tracking.py` | Detects homoclinic return candidates ($\|\mathbf{x}(t)-\mathbf{x}^*\| < \epsilon$ after excursion), manifold intersections (`cdist`), and 2D initial-condition basin grids (`BasinMapper`). | Manifold trajectories or 2D $(x_0, v_0)$ grid $\to$ Homoclinic flags, minimum distances, `basin_map` array. | Pairwise intersection checks subsample trajectories to $1,000$ points for memory safety. |
| **M. Numerical Convergence** | `convergence_analysis.py` | Executes systematic tolerance-refinement studies (`rtol = atol` across orders of magnitude) against an ultra-tight reference trajectory ($\text{tol}_{\text{ref}} = 0.1\times\text{tol}_{\min}$). | ODE function, `t_span`, `y0`, `tolerances` list $\to$ Dict of RMSE, `nfev`, and log-log convergence plot. | Reference solution uses numerical integration when an analytical solution is unavailable. |
| **N. Cross-Solver & Energy Validation** | `numerical_validation.py`, `validation.py` | Computes `max_abs_error`, `rmse`, `mae`, safe `max_rel_error`, `final_state_error`, and cumulative trapezoidal work-energy balance residuals. | $(y_{\text{num}}, y_{\text{exact}})$ or $(t, x, v, m, k, c)$ $\to$ Error dictionary and energy residual arrays. | Trapezoidal quadrature introduces $O(\Delta t^2)$ discretization error on coarse time grids. |
| **O. Performance Benchmarking** | `performance_benchmark.py` | Parallelizes independent parameter sweeps across CPU processes via `concurrent.futures.ProcessPoolExecutor` while preserving deterministic index ordering. | `sim_func`, `param_list`, `max_workers` $\to$ Ordered results list, `runtime_seconds`, `workers_used`. | Target `sim_func` must be picklable at the top module level for multiprocessing. |
| **P. Profiling** | `profiling_tools.py` | Provides `@time_it` (wall-clock `time.perf_counter`) and `@profile_it` (`cProfile` cumulative top-10 bottleneck table) function decorators. | Any Python function $\to$ Console timing/profile printout and original function return value. | Console output only; does not automatically write profile tables to disk. |
| **Q. Reproducible Experiments** | `reproducibility.py`, `laboratory.py`, `experiments/*.json` | Centralizes JSON preset execution, enforces `np.random.seed`, and records Python, OS, and NumPy versions with UTC timestamps. | `experiment_name`, `config` dict $\to$ `results/reproducibility_manifest.json`. | Floating-point results across different CPU BLAS implementations may vary at $O(10^{-15})$. |
| **R. Data-Driven System ID & ROM** | `data_preprocessing.py`, `parameter_estimation.py`, `model_discovery.py`, `dynamic_mode_decomposition.py`, `reduced_order_model.py`, `system_identification.py` | Bounded least-squares parameter estimation with Fisher conditioning, SINDy STLSQ sparse equation discovery, Exact DMD, Koopman EDMD, and SVD-based POD reduction. | Time-series snapshots $(t, X, Y)$ $\to$ Estimated parameters, symbolic equations, DMD/EDMD modes, POD basis. | Finite-difference derivatives (`np.gradient`) degrade SINDy accuracy under high noise (low SNR). |
| **S. Scientific Reporting & Data Export** | `van_der_pol.py`, `chaos_analysis.py`, `advanced_chaos.py`, `system_identification.py`, `reproducibility.py` | Exports simulation time series and Poincaré sections to CSV and exports structured diagnostic, System ID, and provenance reports to JSON. | Results dicts $\to$ CSV and JSON files in `results/`. | Directories are created on demand via `os.makedirs(..., exist_ok=True)`. |

---

## 5. Milestone 1–20 Development History

> **Verification Note on Historical Records:** Milestones 1–9 represent the foundational linear, forced, spectral, and coupled oscillator modules constructed prior to the nonlinear expansion. Because individual release notes for Milestones 1–9 were consolidated into the core module inventory (`damped_oscillator.py` through `coupled_oscillators.py`), they are documented below by their verified module scope alongside the exact titles and implementations of Milestones 10–20.

| Milestone | Exact Milestone Title / Verified Scope | Main Objective | Implemented Functionality | Scientific Contribution |
| :--- | :--- | :--- | :--- | :--- |
| **1–9** | **Foundational Linear, Spectral, Resonance & Coupled Oscillators Suite** | Build the core linear ODE solvers, closed-form analytical solutions, energy dissipation trackers, FFT/PSD analyzers, and MDOF normal-mode solvers. | `damped_oscillator.py`, `analytical_solution.py`, `damping_analysis.py`, `validation.py`, `phase_space.py`, `energy_analysis.py`, `forcing.py`, `resonance_analysis.py`, `spectral_analysis.py`, `coupled_oscillators.py`, and 9 unit test files. | Established verified analytical baselines ($\zeta < 1, \zeta = 1, \zeta > 1$), Bode resonance sweeps, spectral leakage windowing, and generalized eigenvalue normal modes. |
| **10** | **Duffing Nonlinear Oscillator & Hysteresis Laboratory** | Extend the linear engine to cubic restoring forces ($kx + \alpha x^3$) and frequency-response multistability. | `nonlinear_oscillators.py` (`DuffingOscillator`), forward/backward frequency continuation sweeps, harmonic distortion spectra, `test_nonlinear_oscillators.py`. | Demonstrated backbone curve bending (hardening $\alpha>0$, softening $\alpha<0$), bistable amplitude jumps, and odd-harmonic generation. |
| **11** | **Van der Pol Oscillator & Self-Sustained Oscillations Laboratory** | Model position-dependent nonlinear damping ($-\mu(1-x^2)\dot{x}$), autonomous limit cycles, and stiff relaxation oscillations. | `van_der_pol.py` (`VanDerPolOscillator`, `estimate_periodicity`, `extract_limit_cycle_metrics`), `BDF`/`RK45` regime sweeps, CSV export, `test_van_der_pol.py`. | Proved convergence from multiple initial conditions onto a single isolated limit cycle and verified cycle-averaged energy-like balance $\langle \dot{E}_{\text{ref}} \rangle \approx 0$. |
| **12** | **Chaos Fundamentals & Poincaré Analysis Laboratory** | Establish stroboscopic phase-space sampling, periodicity clustering, and finite-time sensitive dependence diagnostics. | `chaos_analysis.py` (`ChaosAnalyzer`, cubic-spline `poincare_section`, `detect_periodicity`, `recurrence_matrix`, `sensitive_dependence_diagnostic`, `parameter_sweep_bifurcation`), 4 JSON presets, `test_chaos_analysis.py`. | Separated continuous trajectories from discrete stroboscopic maps at $T_{\text{drive}} = 2\pi/\omega$ and enforced conservative candidate labels over visual guesswork. |
| **13** | **Lyapunov Exponents & Quantitative Chaos Analysis Laboratory** | Quantify exponential trajectory divergence via continuous Benettin perturbation renormalization and finite-difference Jacobians. | `lyapunov_analysis.py` (`LyapunovAnalyzer`, `numerical_jacobian`, `calculate_largest_lyapunov`, `run_1d_lyapunov_scan`), 2 JSON presets, `test_lyapunov_analysis.py`. | Provided quantitative evidence of sensitive dependence ($\lambda_{\max} > 0$) with explicit tail-variation convergence checks and negative/zero sanity validations. |
| **14** | **Full Lyapunov Spectrum, Kaplan–Yorke Dimension & Advanced Attractor Geometry Laboratory** | Extract the complete $n$-dimensional Lyapunov spectrum via QR tangent-space integration and estimate fractal attractor dimensions. | Extended `lyapunov_analysis.py` (`_tangent_ode`, `calculate_full_spectrum`, `kaplan_yorke_dimension`), created `attractor_analysis.py` (`AttractorAnalyzer`, `box_counting_dimension`, `correlation_dimension`), `test_attractor_analysis.py`. | Connected phase-space volume contraction ($\sum \lambda_i < 0$) and QR orthogonality ($\|Q^TQ-I\| < 10^{-10}$) to non-integer strange-attractor dimensions ($D_{KY}, D_{\text{box}}, D_2$). |
| **15** | **Advanced Bifurcation Analysis, Continuation & Global Dynamical-Structure Mapping** | Track equilibrium and periodic-orbit branches across parameters, compute Floquet multipliers, and map basins of attraction. | `equilibrium_analysis.py`, `periodic_orbit_analysis.py`, `continuation.py`, `branch_tracking.py` (`BasinMapper`), `bifurcation_analysis.py`, 2 JSON presets, `test_bifurcation_analysis.py`. | Automated candidate detection for Saddle-Node ($\text{Re}(\mu)\to 0$), Hopf ($\text{Im}(\mu)\neq 0$), Period-Doubling ($\rho\to -1$), and Torus ($|\rho|\to 1$) bifurcations alongside 2D multistable basin maps. |
| **16** | **Global Phase-Space Structure, Invariant Manifolds & Separatrix Analysis** | Propagate local stable/unstable eigenvectors into global nonlinear invariant manifolds ($W^s, W^u$) and detect homoclinic return candidates. | `invariant_sets.py`, `manifold_analysis.py`, `separatrix_analysis.py`, `global_phase_space.py`, 2 JSON presets, and 3 test files (`test_invariant_sets.py`, `test_manifold_analysis.py`, `test_separatrix_analysis.py`). | Mapped global phase-space transport barriers, saddle separatrices, arc-length parameterizations, planar curvature $\kappa$, and homoclinic return candidates. |
| **17** | **Advanced Chaos, Crisis & Intermittency Analysis** | Analyze transient chaos, chaotic saddles, laminar/burst intermittency scaling, and interior/boundary attractor crises. | `chaos_classification.py` (`ChaosEvidence`), `transient_chaos.py`, `intermittency_analysis.py`, `crisis_analysis.py`, `advanced_chaos.py`, 3 JSON presets, and 3 test files. | Unified independent diagnostics into `ChaosClassifier` and quantified chaotic-saddle escape rates ($\kappa$) and intermittent laminar power laws ($\gamma$). |
| **18** | **Data-Driven System Identification, Parameter Estimation & Reduced-Order Modeling** | Recover unknown physical parameters, sparse governing ODEs, Koopman/DMD modes, and low-rank POD bases from trajectory data. | `data_preprocessing.py`, `parameter_estimation.py`, `model_discovery.py`, `dynamic_mode_decomposition.py`, `reduced_order_model.py`, `system_identification.py`, `system_id_linear.json`, `test_system_identification.py`. | Bridged forward simulation with inverse modeling via Fisher identifiability conditioning, SINDy STLSQ equation discovery, Exact DMD/EDMD, and SVD-based POD reduction. |
| **19** | **High-Performance Numerical Simulation & Scientific Validation** | Standardize solver selection, enforce memory bounds, parallelize parameter sweeps, and automate convergence and work-energy validation. | `numerical_backend.py`, `numerical_validation.py`, `convergence_analysis.py`, `performance_benchmark.py`, `profiling_tools.py`, `reproducibility.py`, `docs/milestone19_audit.md`, `docs/performance_and_validation.md`, `test_numerical_backend.py`. | Eliminated OOM risks via `max_samples` truncation, parallelized parameter sweeps via `ProcessPoolExecutor`, and verified trapezoidal energy-balance residuals. |
| **20** | **Complete Laboratory Integration, Research Validation & Release Readiness** | Unify all 19 milestones under a master CLI orchestrator, verify end-to-end cross-module pipelines, and finalize documentation. | `laboratory.py`, `test_milestone20_integration.py`, `docs/milestone20_audit_and_validation.md`, MIT `LICENSE`, and comprehensive repository documentation. | Verified end-to-end data flow from `NumericalBackend` $\to$ `ChaosClassifier` $\to$ `SparseEquationDiscoverer` and established full release readiness. |

---

## 6. Numerical Methods and Adaptive ODE Solvers

### State-Space Formulation and Adaptive Stepping
Every second-order oscillator in the laboratory is cast into an autonomous or non-autonomous first-order system $\dot{\mathbf{y}} = \mathbf{f}(t, \mathbf{y})$. During adaptive integration in `scipy.integrate.solve_ivp` (wrapped by `NumericalBackend.robust_solve_ivp` in `src/numerical_backend.py`), the solver controls step size $h$ at each step so that the estimated local error $e_i$ in component $y_i$ satisfies:

$$|e_i| \le \text{atol} + \text{rtol} \times |y_i|$$

* **`rtol` (Relative Tolerance):** Controls the number of correct significant digits when $|y_i|$ is large (default `1e-6` in `NumericalBackend`, tightened to `1e-8` or `1e-9` in chaos and Lyapunov modules).
* **`atol` (Absolute Tolerance):** Controls the absolute error floor when $y_i$ crosses zero (default `1e-8`).

### Supported Solvers and Selection Criteria
`NumericalBackend.SUPPORTED_SOLVERS` exposes six integrators, and `NumericalBackend.recommend_solver(is_stiff, high_precision)` provides automated routing:

1. **`RK45` (Dormand–Prince 5(4)):** Default explicit Runge–Kutta solver (`is_stiff=False, high_precision=False`). Ideal for linear damped oscillators, coupled normal modes, and non-stiff Duffing trajectories.
2. **`DOP853` (Explicit 8th-Order Dormand–Prince):** Recommended when `is_stiff=False, high_precision=True`. Provides minimal phase drift for long-time Poincaré sections, sensitive dependence pairs, and tight reference trajectories.
3. **`RK23` (Bogacki–Shampine 3(2)):** Lower-order explicit Runge–Kutta method suitable for rapid, coarse-tolerance exploratory sweeps.
4. **`BDF` (Backward Differentiation Formula, Orders 1–5):** Recommended when `is_stiff=True, high_precision=False`. Essential for large-$\mu$ Van der Pol relaxation oscillations ($\mu \ge 5$), where rapid boundary-layer jumps cause explicit solvers (`RK45`) to suffer catastrophic step-size collapse.
5. **`Radau` (Implicit Radau IIA Order 5):** Recommended when `is_stiff=True, high_precision=True`. A-stable and L-stable implicit Runge–Kutta solver for stiff, high-accuracy cross-solver validation.
6. **`LSODA` (Adams / BDF Automatic Stiffness Switching):** Dynamically switches between non-stiff Adams-Bashforth-Moulton and stiff BDF methods along trajectories with intermittent stiffness.

---

## 7. Nonlinear Dynamics, Chaos, and Global Phase-Space Geometry

### Phase Portraits, Fixed Points, and Local Stability
In `EquilibriumAnalyzer` (`src/equilibrium_analysis.py`), fixed points $\mathbf{x}^*$ satisfying $\mathbf{f}(0, \mathbf{x}^*, p) = \mathbf{0}$ are located via Powell's hybrid root-finder (`scipy.optimize.fsolve`). Using the central finite-difference Jacobian $J(\mathbf{x}^*)$, stability is classified from the maximum real part of the eigenvalues $\mu_i \in \sigma(J)$:
* `stable` if $\max_i \text{Re}(\mu_i) < -10^{-5}$.
* `unstable` if $\max_i \text{Re}(\mu_i) > 10^{-5}$.
* `marginal` if $|\max_i \text{Re}(\mu_i)| \le 10^{-5}$.
* `InvariantSetAnalyzer` (`src/invariant_sets.py`) further partitions the eigenbasis into the stable subspace $E^s = \text{span}\{\mathbf{v}_i : \text{Re}(\mu_i) < -10^{-5}\}$, unstable subspace $E^u = \text{span}\{\mathbf{v}_i : \text{Re}(\mu_i) > 10^{-5}\}$, and center subspace $E^c$, flagging the equilibrium as `hyperbolic` if and only if $\dim(E^c) = 0$.

### Stroboscopic Poincaré Sections and Bifurcation Diagrams
For periodically forced oscillators with driving angular frequency $\omega_{\text{drive}}$, the continuous non-autonomous flow in $(x, v, t)$ reduces to a discrete 2D stroboscopic return map $P: \Sigma \to \Sigma$ by sampling at exact integer multiples of the driving period $T_{\text{drive}} = 2\pi/\omega_{\text{drive}}$:

$$t_n = \lceil t_{\text{min}} / T_{\text{drive}} \rceil T_{\text{drive}} + n\frac{T_{\text{drive}}}{k} + \phi_{\text{offset}}$$

Rather than snapping to the nearest discrete solver grid point—which introduces $O(\Delta t)$ phase jitter—`ChaosAnalyzer.poincare_section` (`src/chaos_analysis.py`) constructs cubic spline interpolants $x_{\text{interp}}(t), v_{\text{interp}}(t)$ over the continuous post-transient trajectory. Sweeping a control parameter (e.g., $F_0$) and plotting asymptotic Poincaré displacements $x_n$ produces Poincaré-based bifurcation diagrams showing period-doubling cascades and periodic windows.

### Quantitative Lyapunov Exponents and Attractor Dimensions
* **Benettin Largest Lyapunov Exponent ($\lambda_{\max}$):** Evolves a reference state $\mathbf{y}_{\text{ref}}$ and a perturbed state $\mathbf{y}_{\text{pert}}(t_0) = \mathbf{y}_{\text{ref}}(t_0) + \delta_0 \frac{\boldsymbol{\eta}}{\|\boldsymbol{\eta}\|}$. Every $\tau_r$ seconds, the separation $d_i = \|\mathbf{y}_{\text{pert}} - \mathbf{y}_{\text{ref}}\|$ is logged (clamped below at $10^{-15}$ to prevent $\ln(0)$ collapse), the logarithmic stretching rate $\ln(d_i/\delta_0)$ is accumulated into $S_N$, and the perturbation vector is rescaled to magnitude $\delta_0$ along the current separation direction.
* **Full Spectrum via Variational Equations & QR Decomposition:** `LyapunovAnalyzer.calculate_full_spectrum` (`src/lyapunov_analysis.py`) integrates the $n + n^2$ dimensional system:
  $$\dot{\mathbf{x}} = \mathbf{f}(t, \mathbf{x}), \qquad \dot{V} = J(t, \mathbf{x})V, \qquad V(t_0) = I_n$$
  At each interval $\tau_r$, QR decomposition $V = QR$ extracts an orthonormal basis $Q$ and an upper-triangular stretching matrix $R$ (with sign correction enforcing $R_{ii} > 0$). Accumulating $\ln R_{ii}$ yields the full spectrum $\lambda_1 \ge \lambda_2 \ge \dots \ge \lambda_n$, from which the **Kaplan–Yorke Dimension** $D_{KY}$ and positive Lyapunov sum $\sum_{\lambda_i > 0} \lambda_i$ are derived.
* **Box-Counting ($D_{\text{box}}$) and Correlation Dimension ($D_2$):** `AttractorAnalyzer` (`src/attractor_analysis.py`) discretizes post-transient states into $\epsilon$-hypercubes (`np.floor(traj / eps)`) and counts unique occupied boxes $N(\epsilon)$ across $15$ logarithmic scales, fitting $\ln N(\epsilon)$ vs. $\ln(1/\epsilon)$. For $D_2$, it evaluates the Grassberger–Procaccia correlation integral:
  $$C(r) = \frac{2}{N(N-1)}\sum_{1 \le i < j \le N} \Theta\left(r - \|\mathbf{x}_i - \mathbf{x}_j\|\right)$$
  and fits the slope of $\ln C(r)$ vs. $\ln r$ over the middle $60\%$ of logarithmic scales. Both methods return `np.nan` if the linear regression coefficient of determination falls below $R^2 = 0.95$.

### Global Invariant Manifolds, Crises, and Intermittency
* **Global Manifolds ($W^s, W^u$) and Separatrices:** `ManifoldPropagator` (`src/manifold_analysis.py`) offsets initial conditions by $\pm \epsilon \mathbf{v}_{s,u}$ ($\epsilon = 10^{-4}$) along the linear stable/unstable eigenvectors of a saddle $\mathbf{x}^*$ and integrates forward in time ($t \in [0, T]$) for $W^u$ and backward in time ($t \in [0, -T]$) for $W^s$. It computes cumulative Euclidean arc length $s_k = \sum_{i=1}^k \|\mathbf{x}_i - \mathbf{x}_{i-1}\|$ and planar curvature $\kappa = |\dot{x}\ddot{y} - \dot{y}\ddot{x}| / (\dot{x}^2 + \dot{y}^2)^{3/2}$. `SeparatrixAnalyzer` checks whether $W^u$ leaves the neighborhood ($\|\mathbf{x} - \mathbf{x}^*\| > \text{excursion\_min}$) and subsequently approaches within $\epsilon$ of $\mathbf{x}^*$ to flag a `homoclinic_candidate`.
* **Transient Chaos, Intermittency & Crises:**
  * `TransientChaosAnalyzer` (`src/transient_chaos.py`) measures escape times $\tau$ beyond a state-norm threshold, constructs the empirical survival function $P(\tau > t)$, and fits $\ln P(\tau > t) = -\kappa t + C$ to extract the escape rate $\kappa$ of a chaotic saddle candidate.
  * `IntermittencyAnalyzer` (`src/intermittency_analysis.py`) slides a variance window across $x(t)$ to partition low-variance laminar episodes from high-variance chaotic bursts, fitting the mean laminar length scaling $\ln\langle L \rangle = -\gamma \ln|\mu - \mu_c| + C$.
  * `CrisisAnalyzer` (`src/crisis_analysis.py`) detects sudden variance jumps ($V_i / V_{i-1} > \text{expansion\_threshold}$) as `interior_crisis_candidate` and sudden transitions from bounded chaos ($\kappa_{i-1} = 0$) to escaping transient chaos ($\kappa_i > 0$) as `boundary_crisis_candidate`.

---

## 8. Data-Driven System Identification and Reduced-Order Modeling

### 1. Preprocessing and Noise Injection (`src/data_preprocessing.py`)
`DataPreprocessor` prepares synthetic or observed trajectories for inverse modeling:
* **SNR Gaussian Noise:** Given target Signal-to-Noise Ratio $\text{SNR}_{\text{dB}}$, computes signal power $P_s = \langle x^2 \rangle$, derives noise variance $\sigma_n^2 = P_s / 10^{\text{SNR}_{\text{dB}}/10}$, and adds $\mathcal{N}(0, \sigma_n^2)$ noise.
* **Numerical Differentiation:** Computes $\dot{\mathbf{x}}$ via second-order central finite differences (`np.gradient(x, dt)`).
* **Sequential Train/Validation Splitting:** Partitions $(t, \mathbf{x})$ chronologically at `train_ratio=0.8` without leaking future validation samples into training fits.

### 2. Bounded Parameter Estimation & Identifiability (`src/parameter_estimation.py`)
`ParameterEstimator` takes a user-defined residual function $\mathbf{r}(\mathbf{p}, t, \mathbf{x}_{\text{obs}})$ and minimizes $\frac{1}{2}\|\mathbf{r}(\mathbf{p})\|_2^2$ subject to box constraints $\mathbf{p}_{\min} \le \mathbf{p} \le \mathbf{p}_{\max}$ via `scipy.optimize.least_squares`. Using the optimal Jacobian $J = \partial \mathbf{r} / \partial \mathbf{p}$, it approximates the **Fisher Information Matrix** $H = J^T J$ and covariance matrix:

$$\text{Cov}(\mathbf{p}) \approx \frac{\|\mathbf{r}(\mathbf{p}^*)\|_2^2}{M - P} (J^T J)^{-1}$$

Standard errors are extracted as $\sigma_{p_i} = \sqrt{\text{Cov}_{ii}}$, and the condition number $\kappa(H) = \text{cond}(J^T J)$ classifies parameter identifiability into `identifiable_candidate` ($\kappa \le 10^4$), `weakly_identifiable` ($10^4 < \kappa \le 10^8$), or `poorly_identifiable` ($\kappa > 10^8$).

### 3. Sparse Identification of Nonlinear Dynamics — SINDy (`src/model_discovery.py`)
`SparseEquationDiscoverer` constructs an augmented feature library matrix $\Theta(\mathbf{X})$ containing constant (`1`), linear ($x_i$), quadratic ($x_i x_j$), cubic ($x_i^3$), and optional trigonometric ($\sin(x_i)$) columns. To solve $\dot{\mathbf{X}} = \Theta(\mathbf{X})\Xi$ without overfitting noise, it executes **Sequential Thresholded Least Squares (STLSQ)** for `max_iter=10` iterations:
1. Compute initial least-squares coefficients $\Xi = \Theta^+ \dot{\mathbf{X}}$.
2. Zero out all entries with $|\Xi_{ij}| < \text{threshold}$.
3. Re-solve least squares for each state derivative column $j$ restricted strictly to the surviving active support $| \Xi_{ij} | \ge \text{threshold}$.
4. Format the surviving nonzero terms into human-readable symbolic ODE strings (`dx_0/dt = ...`).

### 4. Dynamic Mode Decomposition — Exact DMD & Koopman EDMD (`src/dynamic_mode_decomposition.py`)
Given time-shifted snapshot matrices $X = [\mathbf{x}_1, \dots, \mathbf{x}_{m-1}]$ and $Y = [\mathbf{x}_2, \dots, \mathbf{x}_m]$:
* **Exact SVD-Based DMD (`compute_dmd`):** Computes the rank-$r$ truncated SVD $X = U \Sigma V^T$, projects the state-transition operator onto the POD subspace $\tilde{A} = U^T Y V \Sigma^{-1}$, solves the low-dimensional eigenproblem $\tilde{A}W = W\Lambda$, and reconstructs the exact high-dimensional DMD modes $\Phi = Y V \Sigma^{-1} W$ and initial amplitudes $\mathbf{b} = \Phi^+ \mathbf{x}_1$.
* **Extended DMD (`compute_edmd`):** Lifts snapshots through a user-supplied nonlinear observable dictionary $\Psi(\cdot)$ to form $\Psi_X, \Psi_Y$ and computes the finite-dimensional Koopman operator approximation $K = \Psi_Y \Psi_X^+$ alongside its eigenvalues and eigenvectors.

### 5. Proper Orthogonal Decomposition — POD (`src/reduced_order_model.py`)
`PODAnalyzer` computes the singular value decomposition $X = U \Sigma V^T$ of high-dimensional trajectory snapshots, truncates to the leading $r$ spatial modes $U_r = U[:, :r]$, projects the dynamics into reduced modal coordinates $\mathbf{Z} = U_r^T X$, reconstructs $\hat{X} = U_r \mathbf{Z}$, and reports both the retained kinetic/variance energy fraction $\sum_{i=1}^r \sigma_i^2 / \sum_{j=1}^n \sigma_j^2$ and the relative Frobenius reconstruction error $\|X - \hat{X}\|_F / \|X\|_F$.

---

## 9. Scientific Validation Methodology

The laboratory enforces five quantitative validation checks across `src/numerical_validation.py`, `src/convergence_analysis.py`, and `tests/`:

1. **Analytical Solution Benchmarking:**
   * In `test_numerical_backend.py`, `NumericalBackend.robust_solve_ivp` integrates the undamped harmonic oscillator $\ddot{x} + x = 0$ ($x_0=1, v_0=0$) over $t \in [0, 10]$ with `RK45` and verifies $\text{RMSE}(x_{\text{num}}, \cos t) < 10^{-4}$.
   * In `test_van_der_pol.py`, setting $\mu = 0$ in `VanDerPolOscillator` with `rtol = atol = 1e-9` verifies pointwise agreement with $\cos(t)$ to $5$ decimal places (`assert_array_almost_equal(..., decimal=5)`).
2. **Thermodynamic Work-Energy Balance Verification:**
   * `NumericalValidator.validate_energy_balance` computes $E(t) = \frac{1}{2}mv^2 + \frac{1}{2}kx^2$ and integrates dissipated power $W_{\text{diss}}(t) = \int_0^t (-c v(\tau)^2)\,d\tau$ using `scipy.integrate.cumulative_trapezoid`.
   * The residual $R(t) = E(t) - (E(0) + W_{\text{diss}}(t))$ is checked across the entire trajectory to ensure $\max_t |R(t)|$ remains small (`< 0.05` on coarse grids, approaching zero as $\Delta t \to 0$).
3. **Lyapunov & Tangent-Space Mathematical Identities:**
   * `test_lyapunov_analysis.py` validates `numerical_jacobian` against exact analytical partial derivatives of $\mathbf{f}(x,y) = [x^2 y, 3y]^T$ at $(2,4)$ (`rtol=1e-4`), verifies Benettin LLE convergence to $-0.50 \pm 0.01$ on $\dot{x} = -0.5x$ and $|\lambda_{\max}| < 10^{-2}$ on $\ddot{x} + x = 0$, and confirms that QR tangent-space integration recovers the exact spectrum $[-0.2, -0.5]$ on $\dot{\mathbf{x}} = [-0.5x_1, -0.2x_2]^T$ while maintaining orthogonality error $\|Q^TQ - I\|_F < 10^{-10}$.
4. **Tolerance-Refinement Convergence Studies:**
   * `ConvergenceAnalyzer.run_tolerance_study` (`src/convergence_analysis.py`) integrates a system across a decreasing tolerance ladder (e.g., $[10^{-3}, 10^{-4}, 10^{-5}, 10^{-6}, 10^{-7}, 10^{-8}]$) and measures RMSE against a reference run at $0.1 \times \text{tol}_{\min}$, plotting RMSE vs. tolerance on inverted log-log axes.
5. **End-to-End Cross-Module Pipeline Regression:**
   * `test_milestone20_integration.py` executes a full three-stage pipeline: integrating $\ddot{x} + 0.5\dot{x} + x = 0$ via `NumericalBackend` $\to$ classifying its regime as `fixed_point_or_stable_sink` via `ChaosClassifier` $\to$ recovering the governing linear stiffness (`x_0`) and damping (`x_1`) terms via `SparseEquationDiscoverer`.

---

## 10. Performance, Benchmarking, and Resource Safeguards

### Parallel Parameter Sweeps (`src/performance_benchmark.py`)
Dense parameter sweeps (such as 1D/2D Lyapunov scans, bifurcation sweeps, and basin-of-attraction grids) are embarrassingly parallel. `PerformanceBenchmark.parallel_parameter_sweep(sim_func, param_list, max_workers)` distributes tasks across CPU cores using `concurrent.futures.ProcessPoolExecutor`:
* **Deterministic Result Ordering:** Each submitted future is mapped to its integer index $i \in \{0, \dots, N-1\}$ in `future_to_idx`. As workers complete out of order via `as_completed`, results are placed into pre-allocated slot `results[idx]`, guaranteeing identical ordering between serial and parallel runs.
* **Fault Isolation:** Worker exceptions are caught per task and recorded as `{'error': str(e)}` without crashing the remaining sweep.

### Profiling Decorators (`src/profiling_tools.py`)
* `@time_it`: Wraps any function with `time.perf_counter()` to print wall-clock execution duration (`[Profiler] <func_name> executed in X.XXXX seconds.`).
* `@profile_it`: Wraps any function with `cProfile.Profile()`, sorts statistics by `pstats.SortKey.CUMULATIVE`, and prints the top 10 cumulative execution bottlenecks.

### Memory Safeguards Against OOM Crashes
* **Integration Sample Cap:** `NumericalBackend.robust_solve_ivp` enforces `max_samples=1000000`. If a user passes a `t_eval` array exceeding `max_samples`, the backend downsamples `t_eval` by stride `len(t_eval) // max_samples` and emits a `UserWarning`.
* **Pairwise Distance Matrix Caps:** Computing pairwise Euclidean distances via `pdist` or `cdist` requires $O(N^2)$ memory. To prevent multi-gigabyte allocations on long trajectories:
  * `AttractorAnalyzer.correlation_dimension` enforces `max_points=2000` (verified by `test_correlation_dimension_memory_safeguard` on a $10,000$-point input).
  * `ChaosAnalyzer.recurrence_matrix` downsamples trajectories to `max_points=2000`.
  * `SeparatrixAnalyzer.detect_manifold_intersection` subsamples each manifold branch to $1,000$ points.

### Speed vs. Accuracy Trade-offs
Tightening `rtol` and `atol` from $10^{-6}$ to $10^{-9}$ increases the number of right-hand-side function evaluations (`nfev`) and runtime, particularly during tangent-space QR integration where $n + n^2$ coupled equations are evaluated at every finite-difference Jacobian step. For exploratory parameter scans, use `rtol=1e-6, atol=1e-7`; reserve `rtol=1e-9, atol=1e-9` and `DOP853` for final validation and publication plots.

---

## 11. Project Architecture and Repository Structure

### Modular Architecture Diagram

```mermaid
flowchart TB
    subgraph Orchestration & Provenance
        LAB[src/laboratory.py<br/>Unified CLI Entry Point]
        EXP[experiments/*.json<br/>16 Experiment Presets]
        REP[src/reproducibility.py<br/>ReproducibilityTracker]
    end

    subgraph Numerical & Performance Core
        NB[src/numerical_backend.py<br/>NumericalBackend]
        NV[src/numerical_validation.py<br/>NumericalValidator]
        CVA[src/convergence_analysis.py<br/>ConvergenceAnalyzer]
        PB[src/performance_benchmark.py<br/>PerformanceBenchmark]
        PT[src/profiling_tools.py<br/>@time_it / @profile_it]
    end

    subgraph Oscillator Physics Models
        LIN[Linear & Coupled Models<br/>damped_oscillator.py<br/>analytical_solution.py<br/>damping_analysis.py<br/>energy_analysis.py<br/>forcing.py<br/>resonance_analysis.py<br/>spectral_analysis.py<br/>coupled_oscillators.py]
        DUF[src/nonlinear_oscillators.py<br/>DuffingOscillator]
        VDP[src/van_der_pol.py<br/>VanDerPolOscillator]
    end

    subgraph Nonlinear Dynamics, Chaos & Geometry
        CHAOS[src/chaos_analysis.py<br/>ChaosAnalyzer]
        LYAP[src/lyapunov_analysis.py<br/>LyapunovAnalyzer]
        ATTR[src/attractor_analysis.py<br/>AttractorAnalyzer]
        BIF[Bifurcation & Continuation<br/>equilibrium_analysis.py<br/>periodic_orbit_analysis.py<br/>continuation.py<br/>branch_tracking.py<br/>bifurcation_analysis.py]
        MAN[Global Manifolds & Separatrix<br/>invariant_sets.py<br/>manifold_analysis.py<br/>separatrix_analysis.py<br/>global_phase_space.py]
        ADV[Advanced Chaos & Crises<br/>chaos_classification.py<br/>transient_chaos.py<br/>intermittency_analysis.py<br/>crisis_analysis.py<br/>advanced_chaos.py]
    end

    subgraph Data-Driven System ID & ROM
        SYSID[System Identification Suite<br/>data_preprocessing.py<br/>parameter_estimation.py<br/>model_discovery.py<br/>dynamic_mode_decomposition.py<br/>reduced_order_model.py<br/>system_identification.py]
    end

    EXP --> LAB
    LAB --> REP
    LAB --> NB
    NB --> Oscillator Physics Models
    Oscillator Physics Models --> Nonlinear Dynamics, Chaos & Geometry
    Nonlinear Dynamics, Chaos & Geometry --> Data-Driven System ID & ROM
    Numerical & Performance Core --> Nonlinear Dynamics, Chaos & Geometry
```

### Complete Repository Directory Tree

```text
Damped-Oscillator-Laboratory/
│
├── README.md                                    # Comprehensive project documentation
├── LICENSE                                      # MIT License (Copyright (c) 2026 Deborudra De)
├── requirements.txt                             # Python package dependencies
├── .gitignore                                   # Git ignore rules for Python/venv artifacts
│
├── src/                                         # Source code modules (Milestones 1-20)
│   ├── laboratory.py                            # Milestone 20: Master CLI orchestrator
│   ├── damped_oscillator.py                     # Core linear damped oscillator model
│   ├── damping_analysis.py                      # Underdamped, critical & overdamped classification
│   ├── analytical_solution.py                   # Closed-form linear oscillator evaluator
│   ├── validation.py                            # Core analytical-vs-numerical validation
│   ├── phase_space.py                           # Phase-portrait trajectory utilities
│   ├── energy_analysis.py                       # Mechanical energy & dissipation calculator
│   ├── forcing.py                               # ForcingFunction, ZeroForcing, SinusoidalForcing
│   ├── resonance_analysis.py                    # Frequency-response & resonance sweep tools
│   ├── spectral_analysis.py                     # SpectralAnalyzer (FFT, PSD, windowing)
│   ├── coupled_oscillators.py                   # MDOF normal modes, eigenvalues & beating
│   ├── nonlinear_oscillators.py                 # Milestone 10: DuffingOscillator & hysteresis
│   ├── van_der_pol.py                           # Milestone 11: VanDerPolOscillator & limit cycles
│   ├── chaos_analysis.py                        # Milestone 12: ChaosAnalyzer, Poincaré & recurrence
│   ├── lyapunov_analysis.py                     # Milestones 13-14: LyapunovAnalyzer (LLE, QR, D_KY)
│   ├── attractor_analysis.py                    # Milestone 14: AttractorAnalyzer (D_box, D_2)
│   ├── equilibrium_analysis.py                  # Milestone 15: EquilibriumAnalyzer (fsolve & eig)
│   ├── periodic_orbit_analysis.py               # Milestone 15: PeriodicOrbitAnalyzer (Floquet)
│   ├── continuation.py                          # Milestone 15: ContinuationEngine (adaptive dp)
│   ├── branch_tracking.py                       # Milestone 15: BasinMapper (2D multistability)
│   ├── bifurcation_analysis.py                  # Milestone 15: Bifurcation plotting & Feigenbaum
│   ├── invariant_sets.py                        # Milestone 16: InvariantSetAnalyzer (hyperbolicity)
│   ├── manifold_analysis.py                     # Milestone 16: ManifoldPropagator (W^s & W^u)
│   ├── separatrix_analysis.py                   # Milestone 16: SeparatrixAnalyzer (homoclinic)
│   ├── global_phase_space.py                    # Milestone 16: GlobalPhaseSpaceMap & Duffing lab
│   ├── chaos_classification.py                  # Milestone 17: ChaosEvidence & ChaosClassifier
│   ├── transient_chaos.py                       # Milestone 17: TransientChaosAnalyzer (survival)
│   ├── intermittency_analysis.py                # Milestone 17: IntermittencyAnalyzer (laminar/burst)
│   ├── crisis_analysis.py                       # Milestone 17: CrisisAnalyzer (interior/boundary)
│   ├── advanced_chaos.py                        # Milestone 17: Advanced chaos runner & JSON export
│   ├── data_preprocessing.py                    # Milestone 18: DataPreprocessor (SNR, derivatives)
│   ├── parameter_estimation.py                  # Milestone 18: ParameterEstimator (Least-Squares)
│   ├── model_discovery.py                       # Milestone 18: SparseEquationDiscoverer (SINDy)
│   ├── dynamic_mode_decomposition.py            # Milestone 18: DMDAnalyzer (Exact DMD & EDMD)
│   ├── reduced_order_model.py                   # Milestone 18: PODAnalyzer (SVD rank reduction)
│   ├── system_identification.py                 # Milestone 18: SystemIdentificationOrchestrator
│   ├── numerical_backend.py                     # Milestone 19: NumericalBackend (solvers & memory)
│   ├── numerical_validation.py                  # Milestone 19: NumericalValidator (RMSE & energy)
│   ├── convergence_analysis.py                  # Milestone 19: ConvergenceAnalyzer (tolerance study)
│   ├── performance_benchmark.py                 # Milestone 19: PerformanceBenchmark (parallel pool)
│   ├── profiling_tools.py                       # Milestone 19: @time_it & @profile_it decorators
│   └── reproducibility.py                       # Milestone 19: ReproducibilityTracker (manifests)
│
├── experiments/                                 # Reproducible JSON experiment presets
│   ├── periodic_case.json                       # Period-1 forced Duffing configuration
│   ├── period_doubling_case.json                # Period-doubled double-well Duffing configuration
│   ├── complex_case.json                        # Chaotic-candidate double-well Duffing configuration
│   ├── solver_sensitivity_case.json             # Perturbed IC solver sensitivity configuration
│   ├── lyapunov_validation.json                 # Stable linear oscillator LLE validation preset
│   ├── lyapunov_scan.json                       # 1D F0 Lyapunov scan configuration
│   ├── attractor_dimension.json                 # Long-time strange attractor geometry preset
│   ├── bifurcation_scan.json                    # Stiffness k equilibrium continuation preset
│   ├── multistability.json                      # 2D basin-of-attraction sampling preset
│   ├── manifold_duffing.json                    # Unforced double-well saddle manifold preset
│   ├── global_phase_space.json                  # Global phase-space resolution & tolerance preset
│   ├── transient_chaos.json                     # Escape threshold & ensemble size preset
│   ├── intermittency.json                       # Rolling variance & F0 intermittency scan preset
│   ├── crisis_analysis.json                     # Variance expansion crisis detection preset
│   ├── system_id_linear.json                    # Bounded linear parameter estimation preset
│   └── convergence_study.json                   # Multi-tolerance & multi-solver study preset
│
├── tests/                                       # Automated unit, validation & integration tests
│   ├── test_analytical_solution.py
│   ├── test_numerical_solution.py
│   ├── test_validation.py
│   ├── test_phase_space.py
│   ├── test_energy_analysis.py
│   ├── test_forced_oscillator.py
│   ├── test_resonance.py
│   ├── test_spectral_analysis.py
│   ├── test_coupled_oscillators.py
│   ├── test_nonlinear_oscillators.py
│   ├── test_van_der_pol.py
│   ├── test_chaos_analysis.py
│   ├── test_lyapunov_analysis.py
│   ├── test_attractor_analysis.py
│   ├── test_bifurcation_analysis.py
│   ├── test_invariant_sets.py
│   ├── test_manifold_analysis.py
│   ├── test_separatrix_analysis.py
│   ├── test_chaos_classification.py
│   ├── test_transient_chaos.py
│   ├── test_crisis_analysis.py
│   ├── test_system_identification.py
│   ├── test_numerical_backend.py
│   └── test_milestone20_integration.py
│
├── docs/                                        # Scientific theory & engineering audit reports
│   ├── theory.md                                # Mathematical derivations across all milestones
│   ├── milestone19_audit.md                     # Bottleneck & memory audit documentation
│   ├── performance_and_validation.md            # Solver stiffness & energy balance methodology
│   └── milestone20_audit_and_validation.md      # Final integration & release validation report
│
└── results/                                     # Generated CSV trajectories & JSON reports
    ├── van_der_pol/
    ├── chaos/
    ├── lyapunov/
    ├── attractor/
    ├── bifurcation/
    ├── basins/
    ├── manifolds/
    ├── advanced_chaos/
    └── system_identification/
```

---

## 12. Installation and Execution Instructions

### System Requirements
* **Operating System:** Linux, macOS, or Windows 10/11.
* **Python Version:** Python `3.8` or newer.
* **Required Packages:** `numpy`, `scipy`, `matplotlib`, `pytest` (listed in `requirements.txt`).

### Step-by-Step Setup

1. **Clone the repository from GitHub:**
   ```bash
   git clone [https://github.com/debo-flow/Damped-Oscillator-Laboratory.git](https://github.com/debo-flow/Damped-Oscillator-Laboratory.git)
   cd Damped-Oscillator-Laboratory
   ```

2. **Create and activate an isolated Python virtual environment:**
   * **On Linux / macOS:**
     ```bash
     python3 -m venv .venv
     source .venv/bin/activate
     ```
   * **On Windows (Command Prompt):**
     ```cmd
     python -m venv .venv
     .venv\Scripts\activate.bat
     ```
   * **On Windows (PowerShell):**
     ```powershell
     python -m venv .venv
     .venv\Scripts\Activate.ps1
     ```

3. **Install the required scientific dependencies:**
   ```bash
   pip install --upgrade pip
   pip install -r requirements.txt
   ```

4. **Verify the installation by running the automated test suite:**
   ```bash
   pytest tests/ -v
   ```

---

## 13. Complete Application User Guide

`Damped-Oscillator-Laboratory` provides three primary operational workflows: (1) executing JSON experiment presets via the master CLI orchestrator, (2) running individual milestone laboratory modules directly, and (3) importing the scientific classes into custom Python scripts.

### 1. Launching Experiments via the Master CLI (`src/laboratory.py`)
The unified CLI accepts `--experiment <path_to_json>` and `--seed <int>`:

```bash
# Run a Poincaré & phase-space analysis on the complex double-well Duffing preset
python src/laboratory.py --experiment experiments/complex_case.json --seed 42

# Run equilibrium continuation and bifurcation detection
python src/laboratory.py --experiment experiments/bifurcation_scan.json --seed 42

# Propagate global stable and unstable invariant manifolds around the Duffing saddle
python src/laboratory.py --experiment experiments/manifold_duffing.json --seed 42

# Run transient chaos survival probability and exponential escape-rate fitting
python src/laboratory.py --experiment experiments/transient_chaos.json --seed 42
```

### 2. Running Individual Laboratory Modules Directly
To run the built-in multi-experiment demonstrations for a specific milestone:

```bash
# Van der Pol limit-cycle convergence, mu regimes (0.1, 1.5, 5.0), E_ref balance & CSV export
python src/van_der_pol.py

# Sensitive dependence d(t) paired simulation & F0 Poincaré bifurcation sweep
python src/chaos_analysis.py

# Finite-time Lyapunov convergence study & 1D F0 Lyapunov parameter scan
python src/lyapunov_analysis.py

# Softening Duffing equilibrium branch continuation & stability-colored plotting
python src/bifurcation_analysis.py

# Double-well Duffing saddle eigenstructure & global W^s / W^u manifold plot
python src/global_phase_space.py

# Transient chaos escape survival plot & ChaosEvidence JSON report generation
python src/advanced_chaos.py
```

### 3. Configuring Physical Parameters and Solver Settings Programmatically
Add `src/` to `sys.path` to configure custom models, solver tolerances, and analyses in Python:

```python
import sys
sys.path.append("src")

import numpy as np
from numerical_backend import NumericalBackend
from van_der_pol import VanDerPolOscillator
from lyapunov_analysis import LyapunovAnalyzer
from attractor_analysis import AttractorAnalyzer
from model_discovery import SparseEquationDiscoverer

# A. Select Solver Based on Stiffness
recommended = NumericalBackend.recommend_solver(is_stiff=True, high_precision=True)
print("Recommended Stiff Solver:", recommended)  # Returns 'Radau'

# B. Configure & Simulate a Van der Pol Oscillator
vdp = VanDerPolOscillator(mu=2.5, x0=0.5, v0=0.0, duration=80.0, num_samples=8000)
sim = vdp.simulate(method=recommended, rtol=1e-8, atol=1e-8)

# C. Extract Full Lyapunov Spectrum & Kaplan-Yorke Dimension
lyap = LyapunovAnalyzer(vdp._ode_system, dimension=2)
spec = lyap.calculate_full_spectrum(
    y0=np.array([0.5, 0.0]), t_max=200.0, tau_r=1.0, transient_time=40.0,
    method="RK45", rtol=1e-8, atol=1e-8
)
print("Ordered Lyapunov Spectrum:", spec["final_spectrum"])
print("Kaplan-Yorke Dimension D_KY:", spec["kaplan_yorke_dim"])
print("Max QR Orthogonality Error:", np.max(spec["orthogonality_errors"]))

# D. Discover Governing Equations from Trajectory Data via SINDy
X_state = np.column_stack((sim["x"], sim["v"]))
dX_dt = np.array([vdp._ode_system(t, y) for t, y in zip(sim["time"], X_state)])
sindy = SparseEquationDiscoverer(poly_order=3, use_sine=False)
discovered = sindy.discover(X_state, dX_dt, threshold=0.05)
for eq in discovered["equations"]:
    print("Discovered ODE:", eq)
```

---

## 14. Scientific Visualization and Screenshots

### Catalogue of Generated Scientific Plots
When executed, the laboratory modules generate the following Matplotlib visualizations:

1. **Limit-Cycle Multi-IC Attraction (`src/van_der_pol.py`):** Two-panel plot showing time-domain displacement $x(t)$ (left) and phase space $(x, v)$ (right) for four distinct initial conditions `[(0.1, 0.0), (3.0, 0.0), (-2.0, 3.0), (0.0, -4.0)]` converging onto the $\mu = 1.0$ limit cycle.
2. **Van der Pol $\mu$-Regime Grid (`src/van_der_pol.py`):** $3 \times 2$ subplot grid comparing steady-state waveforms and phase-space orbits across $\mu = 0.1$ (near-sinusoidal), $\mu = 1.5$ (nonlinear distortion), and $\mu = 5.0$ (stiff relaxation oscillations integrated with `BDF`).
3. **Energy-Like Growth & Dissipation (`src/van_der_pol.py`):** Two-panel plot of $E_{\text{ref}}(t) = \frac{1}{2}v^2 + \frac{1}{2}x^2$ (top) and $\dot{E}_{\text{ref}}(t)$ (bottom) with blue shading where $\dot{E}_{\text{ref}} > 0$ ($|x|<1$) and red shading where $\dot{E}_{\text{ref}} < 0$ ($|x|>1$).
4. **Sensitive Dependence Diagnostic (`src/chaos_analysis.py`):** Two-panel plot of Euclidean separation $d(t) = \sqrt{(x_1-x_2)^2 + (v_1-v_2)^2}$ (top) and logarithmic separation $\log_{10} d(t)$ (bottom) for two trajectories separated initially by $\epsilon = 10^{-5}$.
5. **Poincaré-Based Bifurcation Diagram (`src/chaos_analysis.py`):** Scatter plot of post-transient stroboscopic displacements $x_n$ versus driving amplitude $F_0 \in [0.25, 0.40]$.
6. **Post-Transient Phase Space & Poincaré Section (`src/chaos_analysis.py`):** Side-by-side comparison of the continuous phase portrait $(x, v)$ and its overlaid red stroboscopic Poincaré points sampled every $T_{\text{drive}}$.
7. **Finite-Time Lyapunov Convergence (`src/lyapunov_analysis.py`):** Two-panel plot displaying local step growth rates $\lambda_i$ (top) and cumulative running average $\lambda(t)$ (bottom) relative to the $\lambda = 0$ dashed reference line.
8. **1D Lyapunov Parameter Scan (`src/lyapunov_analysis.py`):** Line and area plot of $\lambda_{\max}$ versus $F_0$, shading chaotic candidate intervals ($\lambda_{\max} > 0$) in red and periodic/stable intervals ($\lambda_{\max} \le 0$) in green.
9. **Stability-Colored Equilibrium Bifurcation Diagram (`src/bifurcation_analysis.py`):** Scatter plot of equilibrium state $x^*$ versus stiffness $k$, coloring stable branches blue, unstable branches red, and marking candidate bifurcation events with star markers (`*`) and text annotations.
10. **Global Invariant Manifolds (`src/global_phase_space.py`):** Phase-space plot of the double-well Duffing oscillator showing the origin saddle point (`ko`), backward-integrated stable manifold branches $W^s$ (`b-`), and forward-integrated unstable manifold branches $W^u$ (`r-`).
11. **Transient Chaos Survival Function (`src/advanced_chaos.py`):** Semilog plot (`plt.yscale('log')`) of empirical survival probability $P(\tau > t)$ (`b.`) with an overlaid exponential decay curve $e^{-\kappa t}$ (`r-`).
12. **System Identification Validation & Residuals (`src/system_identification.py`):** Two-panel plot comparing observed trajectory data (`k-`) against model predictions (`r--`) (top) and plotting residual error $x_{\text{obs}} - x_{\text{pred}}$ (`b-`) vs. time (bottom).
13. **Numerical Tolerance Convergence Plot (`src/convergence_analysis.py`):** Log-log plot (`plt.loglog`) of trajectory RMSE against shrinking tolerances (`rtol = atol`) with an inverted horizontal axis (`plt.gca().invert_xaxis()`).

### Screenshot Placeholder Section
> **Note on Repository Image Assets:** No pre-rendered PNG/SVG plot screenshots are committed to the repository root or `docs/` directory in order to keep the Git repository lightweight.
>
> **How to Add Screenshots Later:**
> 1. Create a directory named `docs/figures/` in the repository root.
> 2. Run any laboratory script (for example, `python src/global_phase_space.py` or `python src/van_der_pol.py`) and save the resulting Matplotlib window (or call `plt.savefig("docs/figures/<plot_name>.png", dpi=300)`).
> 3. Embed the saved figures here using standard Markdown syntax:
>    `![Double-Well Duffing Invariant Manifolds](docs/figures/duffing_manifolds.png)`

---

## 15. Data Export and Reproducibility

### Exported Files and Directory Locations
The laboratory writes structured CSV and JSON outputs to the `results/` directory tree (automatically creating subdirectories via `os.makedirs(..., exist_ok=True)`):

| Output File Path | Generating Function & Module | Format | Recorded Fields / Schema |
| :--- | :--- | :--- | :--- |
| `results/van_der_pol/simulation.csv` | `export_van_der_pol_csv()` in `src/van_der_pol.py` | CSV | `time, displacement, velocity, energy_reference, energy_rate` |
| `results/chaos/poincare_section.csv` | `export_poincare_csv()` in `src/chaos_analysis.py` | CSV | `sample_index, time, x, v` |
| `results/advanced_chaos/chaos_evidence.json` | `export_chaos_report()` in `src/advanced_chaos.py` | JSON | `ChaosEvidence` fields (`lyapunov_positive`, `poincare_complex`, `broadband_spectrum`, `fractal_dimension`, `transient_status`, `crisis_candidate`, `intermittency_candidate`, `confidence_level`, `classification`) |
| `results/system_identification/<filename>.json` | `SystemIdentificationOrchestrator.export_report()` in `src/system_identification.py` | JSON | Custom dictionary of estimated parameters, standard errors, condition numbers, SINDy equations, or residual metrics (with automatic NumPy array-to-list serialization). |
| `results/reproducibility_manifest.json` | `ReproducibilityTracker.export_manifest()` in `src/reproducibility.py` (invoked by `src/laboratory.py`) | JSON | `experiment_name`, UTC ISO-8601 `timestamp`, `environment` (`python_version`, `os`, `numpy_version`), and full `configuration` dictionary. |

### Reproducing Previous Experiments
To reproduce any stochastic or sensitive numerical experiment (such as random perturbation vector initialization in `LyapunovAnalyzer.calculate_largest_lyapunov`, ensemble escape times in `run_transient_chaos_experiment`, or Gaussian noise injection in `DataPreprocessor.add_gaussian_noise`):
1. Pass the exact `--seed` integer to the CLI orchestrator:
   ```bash
   python src/laboratory.py --experiment experiments/complex_case.json --seed 42
   ```
2. Inspect `results/reproducibility_manifest.json` to verify that the solver settings, parameters, and NumPy/Python versions match the reference run.

---

## 16. Testing and Quality Assurance

### Testing Framework and Philosophy
The test suite in `tests/` is built with `unittest.TestCase` and is fully compatible with `pytest`. To avoid brittle tests or long CI runtimes, mathematical components are tested against **analytical synthetic baselines** (e.g., testing `numerical_jacobian` on a known polynomial vector field, testing `box_counting_dimension` on a 1D line in 2D space, testing `PeriodicOrbitAnalyzer` classification on a known multiplier $\rho = -1.0001$, and testing `ParameterEstimator` on a noiseless linear ramp).

### Executing the Test Suite
Run all tests from the root directory:

```bash
# Run the complete test suite with verbose output
pytest tests/ -v

# Run a specific milestone test module
pytest tests/test_lyapunov_analysis.py -v
pytest tests/test_system_identification.py -v
pytest tests/test_milestone20_integration.py -v
```

### Interpreting Test Results
* **`PASSED`:** The numerical output matched the analytical baseline within the asserted floating-point tolerance (`assertAlmostEqual`, `np.testing.assert_allclose`, `assertLess`) or raised the expected exception (`assertRaises(ValueError)`).
* **`FAILED`:** Indicates a regression in mathematical formulas, solver tolerances, or data structures. Check the traceback diff to inspect the exact numerical residual.

---

## 17. Technology Stack

| Technology | Purpose | Actual Usage in Repository |
| :--- | :--- | :--- |
| **Python (`>= 3.8`)** | Core programming language & standard library | Object-oriented oscillator models, `@dataclass` (`ChaosEvidence`), `concurrent.futures.ProcessPoolExecutor` (`performance_benchmark.py`), `cProfile`/`pstats` (`profiling_tools.py`), `argparse` CLI (`laboratory.py`), `csv`, `json`, `unittest`. |
| **NumPy (`numpy`)** | Array computing & numerical linear algebra | State-space vector arithmetic, `np.linalg.eig` (Jacobian/Floquet/DMD eigenvalues), `np.linalg.qr` (tangent-space reorthonormalization), `np.linalg.svd` (DMD & POD reduction), `np.linalg.lstsq` (SINDy STLSQ), `np.linalg.pinv`, `np.linalg.inv` & `np.linalg.cond` (Fisher Information Matrix), `np.polyfit` & `np.corrcoef` ($D_{\text{box}}, D_2, \kappa, \gamma$ scaling fits), `np.gradient` (curvature & state derivatives). |
| **SciPy (`scipy`)** | Scientific integration, optimization & signal processing | `scipy.integrate.solve_ivp` (`RK45`, `RK23`, `DOP853`, `Radau`, `BDF`, `LSODA`), `scipy.integrate.cumulative_trapezoid` (work-energy balance), `scipy.optimize.fsolve` (equilibrium root-finding), `scipy.optimize.least_squares` (bounded parameter recovery), `scipy.interpolate.interp1d` (cubic Poincaré interpolation), `scipy.signal.find_peaks` & `correlate` (periodicity & autocorrelation), `scipy.spatial.distance.pdist` & `cdist` ($D_2$ correlation sums & manifold intersections). |
| **Matplotlib (`matplotlib`)** | 2D scientific visualization | `matplotlib.pyplot` multi-panel time series, phase portraits, Poincaré maps, bifurcation diagrams, manifold overlays, log-log convergence plots, and semilog survival curves. |
| **pytest (`pytest`)** | Automated test runner | Test discovery and execution across all `tests/test_*.py` files. |

---

## 18. Limitations and Scientific Considerations

1. **Finite-Precision Chaotic Shadowing:** In chaotic regimes ($\lambda_{\max} > 0$), initial roundoff or solver truncation differences of $\delta_0 \sim 10^{-16}$ grow as $\delta(t) \sim \delta_0 e^{\lambda_{\max} t}$, reaching macroscopic $O(1)$ divergence around the Lyapunov horizon $t_{\text{horizon}} \approx \frac{1}{\lambda_{\max}}\ln(1/\delta_0)$. Consequently, two high-accuracy solvers (`RK45` vs. `DOP853`) will not agree pointwise at large $t$; validation must rely on invariant statistical measures ($\lambda_{\max}, D_{KY}, D_2$, Poincaré attractor geometry).
2. **Numerical Candidates vs. Mathematical Proofs:** Labels such as `chaotic_candidate`, `strongly_supported_chaos`, `homoclinic_candidate`, `period_doubling_candidate`, and `interior_crisis_candidate` reflect empirical satisfaction of finite-resolution numerical thresholds. They do not constitute computer-assisted rigorous proofs (such as interval-arithmetic Tucker-style proofs or analytical Melnikov integral proofs).
3. **Backward-Time Integration of Stable Manifolds ($W^s$):** Integrating a dissipative system backward in time ($t \to -\infty$) reverses the sign of all eigenvalues. Any tiny numerical component along the strongly contracting forward eigendirection (or out of the $W^s$ tangent line) grows exponentially backward in time, limiting the duration over which 1D backward integration remains faithful to the true stable manifold.
4. **Finite-Difference Noise Amplification in SINDy:** `DataPreprocessor.estimate_derivatives` uses central finite differences (`np.gradient`). Under high observation noise (low SNR), finite-difference derivatives amplify high-frequency variance, which can cause `SparseEquationDiscoverer` (STLSQ) to retain spurious polynomial terms unless the threshold or smoothing is carefully tuned.
5. **Natural Parameter Continuation Limits:** `ContinuationEngine.continue_equilibrium_branch` increments the parameter $p \to p + \Delta p$ directly. At a sharp fold (saddle-node turnaround), the Jacobian $J(\mathbf{x}^*, p)$ becomes singular and `fsolve` fails to converge, causing the adaptive step $\Delta p$ to halve until reaching `dp_min` and terminating the branch rather than curving backward around the fold.

---

## 19. Project Roadmap

### Completed Capabilities (Milestones 1–20)
* [x] Linear damped oscillator modeling, regime classification ($\zeta < 1, \zeta = 1, \zeta > 1$), and closed-form analytical solutions.
* [x] Sinusoidal forcing, resonance frequency-response sweeps, FFT/PSD spectral analysis, and coupled MDOF normal modes.
* [x] Duffing nonlinear oscillator ($\alpha x^3$) and Van der Pol self-sustained oscillator ($-\mu(1-x^2)\dot{x}$) with $E_{\text{ref}}$ balance diagnostics.
* [x] Cubic-interpolated stroboscopic Poincaré maps, Euclidean cluster periodicity detection, and binary recurrence matrices.
* [x] Benettin Largest Lyapunov Exponent ($\lambda_{\max}$), QR tangent-space Full Lyapunov Spectrum ($\lambda_1 \ge \dots \ge \lambda_n$), and Kaplan–Yorke dimension ($D_{KY}$).
* [x] Box-Counting ($D_{\text{box}}$) and Correlation ($D_2$) fractal dimension estimators with $R^2 > 0.95$ guards and $O(N^2)$ subsampling safeguards.
* [x] Equilibrium continuation, Floquet multiplier monodromy analysis, Feigenbaum ratios, and 2D basin-of-attraction grid mapping.
* [x] Hyperbolic saddle eigenstructure analysis, global 1D invariant manifold propagation ($W^s, W^u$), and homoclinic return candidate detection.
* [x] Multi-diagnostic `ChaosClassifier`, chaotic-saddle survival fitting ($P(\tau>t) \approx e^{-\kappa t}$), intermittency scaling ($\langle L \rangle \sim |\mu-\mu_c|^{-\gamma}$), and interior/boundary crisis detection.
* [x] Bounded least-squares parameter estimation with Fisher conditioning, SINDy STLSQ equation discovery, Exact DMD, Koopman EDMD, and SVD-based POD reduction.
* [x] Unified `NumericalBackend`, `ProcessPoolExecutor` parallel parameter sweeps, `@time_it` / `@profile_it` decorators, tolerance convergence studies, `ReproducibilityTracker` manifests, and the `src/laboratory.py` master CLI.

### Partially Implemented Capabilities
* **Master CLI Routing for System ID & Convergence Presets:** While `src/system_identification.py` and `src/convergence_analysis.py` are fully implemented and verified via unit tests, the `experiment_type == 'system_identification'` and `experiment_type == 'convergence_analysis'` branches inside `src/laboratory.py` currently contain `pass` placeholders awaiting direct JSON-to-function binding.
* **Milestone 14 `calculate_largest_lyapunov` Placeholder Note:** When updating `src/lyapunov_analysis.py` in Milestone 14 to add `calculate_full_spectrum`, keep the full Milestone 13 implementation body of `calculate_largest_lyapunov` intact rather than leaving the abbreviated comment block.

### Future Development (Beyond Milestone 20)
* [ ] **Stochastic Oscillators & Langevin Dynamics:** Euler–Maruyama and Milstein stochastic differential equation (SDE) integrators for thermal Brownian motion, Kramers barrier-crossing rates, and stochastic resonance in double-well Duffing potentials.
* [ ] **Pseudo-Arclength Continuation:** Keller's tangent predictor-corrector continuation to seamlessly traverse saddle-node fold turnarounds and track unstable periodic branches.
* [ ] **Regularized Differentiation for Noisy SINDy:** Savitzky–Golay filtering and Total Variation Regularized Differentiation (TVRegDiff) in `DataPreprocessor` to improve equation discovery at low SNR.
* [ ] **Adaptive Manifold Mesh Refinement:** Recursive insertion of intermediate initial conditions along $W^u$ and $W^s$ whenever adjacent trajectory points exceed chord-length or curvature thresholds.

---

## 20. Contributing Guidelines

Contributions from physicists, applied mathematicians, and scientific Python developers are welcome.

### Development Setup & Workflow
1. Fork the repository on GitHub and clone your fork locally.
2. Create a virtual environment and install dependencies (`pip install -r requirements.txt`).
3. Create a descriptive branch for your work:
   ```bash
   git checkout -b feature/your-scientific-enhancement
   ```

### Coding & Scientific Conventions
* **Separation of Concerns:** Keep numerical algorithms and mathematical data structures strictly separated from `matplotlib.pyplot` plotting routines so all functions remain headless-testable.
* **Honest Diagnostics:** Never introduce black-box "chaos scores" or claim that finite-time numerical thresholds constitute rigorous mathematical proof. Use explicit candidate labels and report fit quality ($R^2$, condition numbers, convergence flags).
* **Type Hints & Docstrings:** Include Python type annotations (`typing.Dict`, `np.ndarray`, `Callable`) and clear docstrings stating the mathematical equation being solved.
* **Memory Safety:** Guard any $O(N^2)$ pairwise distance calculation or long-time trajectory array with configurable `max_points` / `max_samples` limits.

### Pull Requests, Bug Reports & Testing Requirements
* Every new mathematical routine must be accompanied by deterministic unit tests in `tests/` using synthetic analytical baselines.
* Run `pytest tests/ -v` and ensure all unit and integration tests pass before opening a Pull Request.
* For scientific bug reports or corrections, open a GitHub Issue specifying the equation, parameter set, solver settings (`method`, `rtol`, `atol`), expected analytical/theoretical behavior, and observed numerical output.

---

## 21. License, Citation, and Acknowledgements

### License
This repository is licensed under the **MIT License** (`Copyright (c) 2026 Deborudra De`). See the [`LICENSE`](LICENSE) file in the root directory for the full text.

### Suggested Citation
If you use `Damped-Oscillator-Laboratory` in academic coursework, thesis research, or computational physics publications, please cite the software using the following *suggested* citation format (note: this is a suggested software repository citation format rather than an external journal publication):

```bibtex
@software{de2026damped,
  author       = {De, Deborudra},
  title        = {Damped-Oscillator-Laboratory: A Computational Physics, Nonlinear Dynamics, Quantitative Chaos, and Data-Driven System Identification Engine},
  year         = {2026},
  version      = {20.0.0},
  publisher    = {GitHub},
  license      = {MIT},
  url          = {[https://github.com/debo-flow/Damped-Oscillator-Laboratory](https://github.com/debo-flow/Damped-Oscillator-Laboratory)}
}
```

### Acknowledgements
* Built upon the open-source scientific Python ecosystem: **NumPy**, **SciPy**, **Matplotlib**, and **pytest**.
* Numerical algorithms draw upon foundational dynamical-systems methodologies by Giancarlo Benettin et al. (continuous Lyapunov renormalization), James L. Kaplan & James A. Yorke (Lyapunov dimension conjecture), Peter Grassberger & Itamar Procaccia (correlation dimension $D_2$), Peter J. Schmid (Dynamic Mode Decomposition), and Steven L. Brunton, Joshua L. Proctor & J. Nathan Kutz (Sparse Identification of Nonlinear Dynamics / SINDy).

---

## 22. Frequently Asked Questions (FAQ)

**Q1: Which physics models are implemented out of the box?**
The laboratory implements free and sinusoidally forced linear viscously damped oscillators, coupled multi-degree-of-freedom (MDOF) linear mass-spring arrays, the cubic nonlinear Duffing oscillator (hardening, softening, and double-well potentials), and the autonomous/forced nonlinear Van der Pol oscillator. Moreover, `LyapunovAnalyzer`, `EquilibriumAnalyzer`, `PeriodicOrbitAnalyzer`, `ManifoldPropagator`, and `NumericalBackend` accept any custom user-defined vector field `f(t, y)`.

**Q2: Which ODE solvers are supported, and when should I switch from `RK45`?**
`NumericalBackend` supports `RK45`, `RK23`, `DOP853`, `Radau`, `BDF`, and `LSODA`. Use `RK45` for standard non-stiff runs, switch to `DOP853` when high phase accuracy is needed for Poincaré maps or chaos studies, and switch to `BDF` or `Radau` for stiff systems such as the Van der Pol oscillator at large $\mu \gg 1$.

**Q3: Why does the laboratory use labels like `chaotic_candidate` and `strongly_supported_chaos` instead of `CHAOS_PROVEN`?**
Because finite-precision floating-point integration over a finite time interval $[0, T]$ cannot rigorously prove asymptotic ($t \to \infty$) mathematical chaos. A positive finite-time exponent can arise from long transients or numerical instability. By requiring convergence verification (`variation < 0.05`), complex Poincaré structure (`poincare_count > 50`), and non-integer Kaplan–Yorke dimension ($D_{KY}$) in `ChaosClassifier`, the laboratory distinguishes transient artifacts from strongly supported chaotic regimes.

**Q4: How does the laboratory prevent out-of-memory (OOM) crashes during long chaos simulations?**
`NumericalBackend.robust_solve_ivp` caps `t_eval` arrays at `max_samples=1000000`, and all $O(N^2)$ pairwise distance routines (`AttractorAnalyzer.correlation_dimension`, `ChaosAnalyzer.recurrence_matrix`, and `SeparatrixAnalyzer.detect_manifold_intersection`) automatically downsample trajectories exceeding $1,000\text{–}2,000$ points.

**Q5: Can I use the System Identification modules on experimental CSV data from a real physical pendulum or circuit?**
Yes. Load your time and state columns into NumPy arrays, estimate derivatives via `DataPreprocessor.estimate_derivatives` (or pass measured velocity/acceleration directly), and run `ParameterEstimator.estimate` for known model structures or `SparseEquationDiscoverer.discover` for SINDy equation discovery. Be mindful that numerical differentiation of noisy experimental data benefits from high SNR or pre-smoothing.

**Q6: How do I run the entire test suite to verify my local setup?**
Activate your virtual environment and run `pytest tests/ -v` from the root of the repository.
