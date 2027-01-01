# Damped Oscillator Laboratory v3.0 — Cross-OS Edition

A numerically verified computational physics laboratory and standalone **Cross-OS Application** (Windows, macOS, Linux, Android, iOS, ChromeOS) — **zero Streamlit required**.

## Run on Every Operating System

### 1. Instant Zero-Install (Windows, macOS, Linux)
Double-click `web/index.html` in any browser — the entire 6-workbench physics engine runs natively client-side with zero Python or server setup.

### 2. Android, iOS, Windows, macOS, Linux (Installable PWA via GitHub Pages)
Push to GitHub and enable **Settings -> Pages -> Source: GitHub Actions**. The included `.github/workflows/deploy-and-build.yml` workflow automatically publishes `web/` as an installable, offline-capable Progressive Web App (PWA):
- **Android (Chrome/Edge)**: Open your GitHub Pages URL -> tap **Install App** (or menu -> *Add to Home screen*).
- **iOS (Safari)**: Open your GitHub Pages URL -> tap **Share** -> *Add to Home Screen*.
- **Windows / macOS / Linux**: Click the install icon in the browser address bar to install as a standalone desktop app.

### 3. Native Desktop App Window (Windows, macOS, Linux)
```bash
pip install -e ".[desktop]"
python run_app.py
```
Uses native OS webviews (`Edge WebView2` on Windows, `WKWebView` on macOS, `WebKitGTK` on Linux) via `pywebview`, or falls back automatically to Python's built-in HTTP server with zero extra dependencies.

### 4. GitHub Codespaces / Headless Server / LAN Mobile Access
```bash
python run_app.py --host 0.0.0.0 --port 8080 --no-browser
```

### 5. Standalone Executables (`.exe`, `.app`, Linux Binary)
Every push to `main` runs `.github/workflows/deploy-and-build.yml` to build ready-to-download executables for **Windows**, **macOS**, and **Linux** under GitHub **Actions -> Artifacts**.

## Verify the Python Physics Engine (`dolab`)
```bash
pip install -e ".[dev]"
pytest
```

## Six Interactive Workbenches
1. **Linear, Resonance & Energy**: 5-regime closed-form analytical solver (including exact critical damping & undamped secular resonance), augmented-state exact energy balance, Bode amplitude/phase curves, and CSV export.
2. **Coupled 2-DOF & Nonlinear Stiff**: Generalized normal-mode eigenanalysis, double-well Duffing equilibria & saddle manifolds (`W^u` / `W^s`), and Van der Pol with automatic stiffness routing (explicit RK45 to implicit L-stable `TR-BDF2` / `Radau` with analytic Jacobian).
3. **Chaos, Lyapunov & Dimension**: 6-state Benettin-Wolf QR Lyapunov spectrum with Liouville trace check, Kaplan-Yorke `D_KY`, stroboscopic Poincare section, guarded Gottwald-Melbourne 0-1 chaos test, and Grassberger-Procaccia `D2` + Takens MLE.
4. **Bifurcation & Global Phase Space**: Fast RK4 stroboscopic bifurcation sweeps, forward/backward hysteresis continuation, 2D basins of attraction, 2-parameter `(gamma, omega)` FTLE chaos maps, and Helmholtz escape ensembles.
5. **Spectral & System Identification**: Coherent-gain Hann FFT, Parseval-verified Welch PSD, NLS parameter estimation with 95% confidence intervals (plus browser CSV upload), Delay-Coordinate DMD, and Savitzky-Golay normalized STLSQ SINDy.
6. **Experiment Catalog & Validation**: Inspector/exporter for all 20 repaired, ASCII-clean Pydantic v2 JSON experiment configs plus live RK4 `O(dt^4)` convergence and stiff-solver benchmarks.
