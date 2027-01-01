(function () {
  "use strict";

  const P = window.DOLabPhysics;
  const PALETTE = {
    blue: "#1A73E8",
    red: "#D93025",
    cyan: "#12B5CB",
    orange: "#FA903E",
    green: "#188038",
    purple: "#9334E6",
    gray: "#64748B"
  };

  let uploadedCsv = null;
  let lastLinearExport = null;
  const renderedWorkbenches = new Set();

  function $(id) { return document.getElementById(id); }
  function numVal(id) { return parseFloat($(id).value); }
  function intVal(id) { return parseInt($(id).value, 10); }

  function isDark() { return document.documentElement.getAttribute("data-theme") === "dark"; }

  function baseLayout(title, xTitle, yTitle, extra = {}) {
    const dark = isDark();
    return Object.assign({
      title: { text: title, font: { size: 14, color: dark ? "#f1f5f9" : "#111827" } },
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "rgba(0,0,0,0)",
      font: { family: "Inter, system-ui, sans-serif", size: 12, color: dark ? "#e2e8f0" : "#1f2937" },
      margin: { l: 52, r: 20, t: 44, b: 46 },
      legend: { orientation: "h", y: 1.08, x: 1, xanchor: "right" },
      xaxis: { title: xTitle, gridcolor: dark ? "#25334d" : "#e5e7eb", zerolinecolor: dark ? "#475569" : "#9ca3af" },
      yaxis: { title: yTitle, gridcolor: dark ? "#25334d" : "#e5e7eb", zerolinecolor: dark ? "#475569" : "#9ca3af" }
    }, extra);
  }

  const PLOT_CFG = { responsive: true, displaylogo: false };

  function renderMetrics(containerId, items) {
    $(containerId).innerHTML = items.map((m) => `
      <div class="metric">
        <div class="m-label">${m.label}</div>
        <div class="m-value">${m.value}</div>
        ${m.sub ? `<div class="m-sub">${m.sub}</div>` : ""}
      </div>
    `).join("");
  }

  function downloadText(filename, content, mime) {
    const blob = new Blob([content], { type: mime });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    URL.revokeObjectURL(url);
  }

  /* ==================== WORKBENCH 1: LINEAR ==================== */
  function updateLinear() {
    const m = Math.max(0.05, numVal("lin-m"));
    const c = Math.max(0, numVal("lin-c"));
    const k = Math.max(0.05, numVal("lin-k"));
    const T = Math.max(1, numVal("lin-T"));
    const x0 = numVal("lin-x0");
    const v0 = numVal("lin-v0");
    const F0 = Math.max(0, numVal("lin-F0"));
    const wd = Math.max(0.05, numVal("lin-wd"));

    const t = P.linspace(0, T, 1200);
    const ana = P.linearAnalytical(t, m, c, k, x0, v0, F0, wd);
    const num = P.solveLinearExactEnergy(t, m, c, k, x0, v0, F0, wd);
    const frf = P.computeFrequencyResponse(m, c, k, Math.max(F0, 1.0));

    let maxDx = 0;
    for (let i = 0; i < t.length; i++) {
      const d = Math.abs(ana.x[i] - num.x[i]);
      if (d > maxDx) maxDx = d;
    }

    $("linSecularWarn").style.display = ana.secularResonance ? "block" : "none";
    renderMetrics("linMetrics", [
      { label: "Regime", value: ana.regime.replace("_", " ").toUpperCase() },
      { label: "Damping Ratio \u03b6", value: ana.zeta.toFixed(4) },
      { label: "Natural Freq \u03c90", value: ana.omega0.toFixed(4) },
      { label: "Analytical vs DOPRI5", value: maxDx.toExponential(2) },
      { label: "Energy Closure Err", value: num.maxBalanceError.toExponential(2) }
    ]);

    lastLinearExport = { t, x: num.x, v: num.v, energy: num.totalEnergy };

    Plotly.react("plot-lin-ts", [
      { x: Array.from(t), y: Array.from(ana.x), name: "Analytical x(t)", line: { color: PALETTE.blue, width: 2.2 } },
      { x: Array.from(t), y: Array.from(num.x), name: "DOPRI5 x(t)", line: { color: PALETTE.orange, width: 1.5, dash: "dot" } }
    ], baseLayout("Displacement x(t)", "Time t", "x(t)"), PLOT_CFG);

    Plotly.react("plot-lin-phase", [
      { x: Array.from(num.x), y: Array.from(num.v), name: "Phase Orbit", mode: "lines", line: { color: PALETTE.cyan, width: 2 } },
      { x: [x0], y: [v0], name: "Start", mode: "markers", marker: { color: PALETTE.red, size: 9 } }
    ], baseLayout("Phase Space (x, v)", "Position x", "Velocity v"), PLOT_CFG);

    Plotly.react("plot-lin-energy", [
      { x: Array.from(t), y: Array.from(num.totalEnergy), name: "Total E(t)", line: { color: PALETTE.blue, width: 2.2 } },
      { x: Array.from(t), y: Array.from(num.kinetic), name: "Kinetic K(t)", line: { color: PALETTE.orange, width: 1.4 } },
      { x: Array.from(t), y: Array.from(num.potential), name: "Potential U(t)", line: { color: PALETTE.cyan, width: 1.4 } }
    ], baseLayout("Mechanical Energy Components", "Time t", "Energy"), PLOT_CFG);

    Plotly.react("plot-lin-residual", [
      { x: Array.from(t), y: Array.from(num.balanceResidual), name: "E-E0-(Wd-Wc)", line: { color: PALETTE.red, width: 1.6 } }
    ], baseLayout("Exact Energy-Work Closure Residual", "Time t", "Residual"), PLOT_CFG);

    Plotly.react("plot-lin-bode-amp", [
      { x: Array.from(frf.omega), y: Array.from(frf.amplitude), name: "|X(\u03c9)|", line: { color: PALETTE.blue, width: 2.2 } }
    ], baseLayout("Bode Amplitude Gain |X(\u03c9)|", "Drive Frequency \u03c9", "Amplitude"), PLOT_CFG);

    Plotly.react("plot-lin-bode-phase", [
      { x: Array.from(frf.omega), y: Array.from(frf.phaseDeg), name: "Phase (deg)", line: { color: PALETTE.orange, width: 2 } }
    ], baseLayout("Phase Response (deg)", "Drive Frequency \u03c9", "Phase (deg)"), PLOT_CFG);
  }

  /* ==================== WORKBENCH 2: COUPLED, DUFFING, VDP ==================== */
  function updateCoupled() {
    const t = P.linspace(0, 30, 1200);
    const res = P.solveCoupled2DOF(t, numVal("c2-m1"), numVal("c2-m2"), numVal("c2-k1"), numVal("c2-k2"), numVal("c2-k3"));
    renderMetrics("c2Metrics", [
      { label: "Mode 1 (\u03c91)", value: res.modalOmegas[0].toFixed(5) },
      { label: "Mode 2 (\u03c92)", value: res.modalOmegas[1].toFixed(5) },
      { label: "M-Orthonormality Err", value: res.mOrthoError.toExponential(2) }
    ]);
    Plotly.react("plot-c2-pos", [
      { x: Array.from(t), y: Array.from(res.x1), name: "x1(t)", line: { color: PALETTE.blue } },
      { x: Array.from(t), y: Array.from(res.x2), name: "x2(t)", line: { color: PALETTE.orange } }
    ], baseLayout("Physical Displacements x1(t), x2(t)", "Time t", "Displacement"), PLOT_CFG);

    Plotly.react("plot-c2-energy", [
      { x: Array.from(t), y: Array.from(res.energyMass1), name: "E(mass 1)", line: { color: PALETTE.cyan } },
      { x: Array.from(t), y: Array.from(res.energyMass2), name: "E(mass 2)", line: { color: PALETTE.red } },
      { x: Array.from(t), y: Array.from(res.totalEnergy), name: "Total E", line: { color: PALETTE.gray, dash: "dash" } }
    ], baseLayout("Mass & Total Mechanical Energy", "Time t", "Energy"), PLOT_CFG);
  }

  function updateDuffing() {
    const d = numVal("duf-d"), a = numVal("duf-a"), b = numVal("duf-b"), g = numVal("duf-g"), w = numVal("duf-w");
    const t = P.linspace(0, 60, 1800);
    const sol = P.solveDuffing(t, d, a, b, g, w);
    const eqs = P.duffingEquilibria(d, a, b);

    $("dufEqTable").innerHTML = `<table class="data-table"><thead><tr><th>x_eq</th><th>V(x_eq)</th><th>Classification</th></tr></thead><tbody>` +
      eqs.map((e) => `<tr><td>${e.xEq.toFixed(4)}</td><td>${e.potentialV.toFixed(4)}</td><td>${e.classification}</td></tr>`).join("") +
      `</tbody></table>`;

    const traces = [{ x: Array.from(sol.x), y: Array.from(sol.v), name: "Trajectory", mode: "lines", line: { color: PALETTE.blue, width: 1.4 } }];
    if (a < 0 && b > 0) {
      const mf = P.duffingSaddleManifolds(d, a, b);
      for (const [tag, color, lbl] of [
        ["wu_plus", PALETTE.red, "W^u(+)"],
        ["wu_minus", PALETTE.red, "W^u(-)"],
        ["ws_plus", PALETTE.green, "W^s(+)"],
        ["ws_minus", PALETTE.green, "W^s(-)"]
      ]) {
        traces.push({ x: Array.from(mf.branches[tag].x), y: Array.from(mf.branches[tag].v), name: lbl, mode: "lines", line: { color, width: 1.7, dash: "dot" } });
      }
    }
    Plotly.react("plot-duf-phase", traces, baseLayout("Duffing Phase Portrait & Saddle Manifolds", "x", "v"), PLOT_CFG);

    const xPot = P.linspace(-2, 2, 240);
    const vPot = Array.from(xPot, (x) => 0.5 * a * x * x + 0.25 * b * Math.pow(x, 4));
    Plotly.react("plot-duf-pot", [
      { x: Array.from(xPot), y: vPot, name: "V(x)", line: { color: PALETTE.purple, width: 2.4 } }
    ], baseLayout("Nonlinear Potential Landscape V(x)", "x", "V(x)"), PLOT_CFG);
  }

  function updateVdP() {
    const mu = numVal("vdp-mu");
    $("vdp-mu-val").textContent = mu.toFixed(1);
    const A = numVal("vdp-A"), w = numVal("vdp-w"), solver = $("vdp-solver").value;
    const tEnd = Math.max(30, 2.5 * mu);
    const res = P.solveVdP(tEnd, mu, A, w, [2, 0], solver, 1500);
    renderMetrics("vdpMetrics", [
      { label: "Solver Selected", value: res.solverUsed },
      { label: "Runtime", value: `${res.runtimeMs.toFixed(1)} ms` },
      { label: "Function Evals", value: res.nfev.toLocaleString() },
      { label: "Jacobian Evals", value: res.njev.toLocaleString() }
    ]);
    Plotly.react("plot-vdp-ts", [
      { x: Array.from(res.t), y: Array.from(res.x), name: "x(t)", line: { color: PALETTE.blue } }
    ], baseLayout(`Van der Pol Relaxation Oscillation (\u03bc=${mu})`, "Time t", "x(t)"), PLOT_CFG);
    Plotly.react("plot-vdp-phase", [
      { x: Array.from(res.x), y: Array.from(res.v), name: "Limit Cycle", line: { color: PALETTE.red } }
    ], baseLayout("Van der Pol Phase Plane", "x", "v"), PLOT_CFG);
  }

  /* ==================== WORKBENCH 3: CHAOS ==================== */
  function updateChaos() {
    const d = numVal("ch-d"), a = numVal("ch-a"), b = numVal("ch-b"), g = numVal("ch-g"), w = numVal("ch-w"), nPoin = intVal("ch-n");
    $("ch-g-val").textContent = g.toFixed(2);
    const lyap = P.lyapunovSpectrumDuffing(d, a, b, g, w);
    const poin = P.sampleStroboscopicDuffing(d, a, b, g, w, [0.1, 0], 70, nPoin);
    const t01 = P.zeroOneChaosTest(poin.x, 42, 50);
    const d2 = P.correlationDimension2D(poin.x, poin.v, 10, 650);

    renderMetrics("chaosMetrics", [
      { label: "\u03bb1 (Max Lyap)", value: `${lyap.lambda1 >= 0 ? "+" : ""}${lyap.lambda1.toFixed(5)}` },
      { label: "\u03bb2", value: `${lyap.lambda2 >= 0 ? "+" : ""}${lyap.lambda2.toFixed(5)}` },
      { label: "Liouville Err", value: lyap.liouvilleError.toExponential(2) },
      { label: "Flow D_KY", value: lyap.dKyFlow.toFixed(4) },
      { label: "0-1 Test K", value: t01.K.toFixed(4), sub: t01.verdict },
      { label: "GP D2 (Map)", value: d2.d2Gp.toFixed(4), sub: `Takens: ${Number.isFinite(d2.d2Takens) ? d2.d2Takens.toFixed(3) : "N/A"}` }
    ]);

    Plotly.react("plot-ch-poincare", [{
      x: Array.from(poin.x), y: Array.from(poin.v), mode: "markers", type: "scattergl",
      name: "Poincar\u00e9", marker: { color: PALETTE.blue, size: 3.5, opacity: 0.75 }
    }], baseLayout(`Stroboscopic Poincar\u00e9 Section (N=${nPoin})`, "x(nT)", "v(nT)"), PLOT_CFG);

    Plotly.react("plot-ch-lyap", [
      { x: Array.from(lyap.tHistory), y: Array.from(lyap.l1History), name: "\u03bb1(t)", line: { color: PALETTE.red, width: 2 } },
      { x: Array.from(lyap.tHistory), y: Array.from(lyap.l2History), name: "\u03bb2(t)", line: { color: PALETTE.blue, width: 2 } }
    ], baseLayout("Lyapunov Spectrum Convergence (Benettin-Wolf QR)", "Elapsed Time", "Exponent"), PLOT_CFG);

    Plotly.react("plot-ch-pq", [{
      x: Array.from(t01.pSample), y: Array.from(t01.qSample), mode: "lines", name: "(p_c, q_c)", line: { color: PALETTE.cyan, width: 1.4 }
    }], baseLayout(`Gottwald-Melbourne Translation Plane (K=${t01.K.toFixed(4)})`, "p_c(n)", "q_c(n)"), PLOT_CFG);

    Plotly.react("plot-ch-d2", [{
      x: d2.radii.map((r) => Math.log(r)), y: d2.correlationSum.map((c) => Math.log(c)),
      mode: "markers+lines", name: "ln C(r)", marker: { color: PALETTE.orange }
    }], baseLayout(`Grassberger-Procaccia Scaling (D2=${d2.d2Gp.toFixed(3)})`, "ln(r)", "ln C(r)"), PLOT_CFG);
  }

  /* ==================== WORKBENCH 4: GLOBAL SPACE ==================== */
  function updateBifurcation() {
    const gMin = numVal("bif-gmin"), gMax = numVal("bif-gmax"), nG = intVal("bif-n"), withCont = $("bif-cont").value === "yes";
    const bif = P.fastBifurcationSweep(gMin, gMax, nG, 0.3, -1.0, 1.0, 1.2);
    const traces = [{
      x: Array.from(bif.gx), y: Array.from(bif.yx), mode: "markers", type: "scattergl",
      name: "Forward Sweep", marker: { color: PALETTE.blue, size: 2.3, opacity: 0.65 }
    }];
    const metrics = [
      { label: "RK4 Runtime", value: `${bif.runtimeMs.toFixed(1)} ms` },
      { label: "Chaos Onset \u03b3", value: bif.firstChaoticGamma ? bif.firstChaoticGamma.toFixed(4) : "None" },
      { label: "Periodic Windows", value: String(bif.periodicWindows) }
    ];
    if (withCont) {
      const cont = P.fastContinuationSweep(gMin, gMax, Math.min(90, nG), 0.3, -1.0, 1.0, 1.2);
      traces.push({
        x: Array.from(cont.bwdGx), y: Array.from(cont.bwdYx), mode: "markers", type: "scattergl",
        name: "Backward Branch", marker: { color: PALETTE.red, size: 2.4, opacity: 0.55 }
      });
      metrics.push({ label: "Max Hysteresis |\u0394<x>|", value: cont.maxHysteresis.toFixed(4) });
    }
    renderMetrics("bifMetrics", metrics);
    Plotly.react("plot-bif", traces, baseLayout("Stroboscopic Bifurcation Diagram (Duffing)", "Forcing \u03b3", "x(nT)"), PLOT_CFG);
  }

  function updateBasin() {
    const res = P.computeBasinOfAttraction(numVal("bas-d"), -1.0, 1.0, numVal("bas-g"), 1.2, intVal("bas-n"));
    renderMetrics("basinMetrics", [
      { label: "Runtime", value: `${res.runtimeMs.toFixed(1)} ms` },
      { label: "Left Well (x < 0)", value: `${(100 * res.leftFraction).toFixed(1)}%` },
      { label: "Right Well (x \u2265 0)", value: `${(100 * res.rightFraction).toFixed(1)}%` }
    ]);
    Plotly.react("plot-basin", [{
      x: res.xAxis, y: res.vAxis, z: res.basinSign, type: "heatmap",
      colorscale: [[0, PALETTE.blue], [1, PALETTE.orange]], showscale: false
    }], baseLayout("Double-Well Basins of Attraction (Blue = Left, Orange = Right)", "x0", "v0"), PLOT_CFG);
  }

  function updateFtle() {
    const res = P.computeFtleChaosMap(numVal("ftle-d"), 0.20, 0.55, 0.90, 1.40, intVal("ftle-n"));
    renderMetrics("ftleMetrics", [
      { label: "Runtime", value: `${res.runtimeMs.toFixed(1)} ms` },
      { label: "Chaotic Fraction (>0.02)", value: `${(100 * res.chaoticFraction).toFixed(1)}%` }
    ]);
    Plotly.react("plot-ftle", [{
      x: res.gammaAxis, y: res.omegaAxis, z: res.ftleGrid, type: "heatmap",
      colorscale: "RdBu", reversescale: true, zmid: 0, colorbar: { title: "FTLE" }
    }], baseLayout("2-Parameter (\u03b3, \u03c9) Finite-Time Lyapunov Chaos Map", "Forcing \u03b3", "Drive Frequency \u03c9"), PLOT_CFG);
  }

  function updateEscape() {
    const res = P.helmholtzEscapeEnsemble(numVal("esc-b"), numVal("esc-F"), numVal("esc-w"), intVal("esc-n"));
    renderMetrics("escMetrics", [
      { label: "Escaped Fraction", value: `${res.escapedPct.toFixed(1)}%` },
      { label: "Mean Escape Time", value: Number.isFinite(res.meanEscapeTime) ? res.meanEscapeTime.toFixed(2) : "N/A" },
      { label: "Decay Rate \u03ba", value: Number.isFinite(res.escapeRateKappa) ? res.escapeRateKappa.toFixed(4) : "N/A" },
      { label: "Runtime", value: `${res.runtimeMs.toFixed(1)} ms` }
    ]);
    Plotly.react("plot-esc-surv", [{
      x: res.tGrid, y: res.survivalFraction, name: "Survival S(t)", line: { color: PALETTE.blue, width: 2.2 }
    }], baseLayout("Ensemble Survival Fraction S(t)", "Time t", "Remaining Fraction", { yaxis: { type: "log", title: "Fraction Remaining" } }), PLOT_CFG);

    Plotly.react("plot-esc-hist", [{
      x: res.escapeTimes, type: "histogram", nbinsx: 26, marker: { color: PALETTE.orange }, name: "Escape Times"
    }], baseLayout("Escape-Time Distribution", "Escape Time", "Count"), PLOT_CFG);
  }

  /* ==================== WORKBENCH 5: SPECTRAL & SYSID ==================== */
  function updateSpectrum() {
    const g = numVal("sp-g"), T = numVal("sp-T"), fs = numVal("sp-fs");
    const n = Math.floor(T * fs);
    const t = P.linspace(0, T, n);
    const sol = P.solveDuffing(t, 0.3, -1.0, 1.0, g, 1.2);
    const sp = P.computeSpectrum(t, sol.x);

    renderMetrics("specMetrics", [
      { label: "Dominant Peak", value: `${sp.dominantFreqHz.toFixed(4)} Hz` },
      { label: "Time-Domain Variance", value: sp.varTime.toFixed(5) },
      { label: "Parseval Rel Error", value: `${(100 * sp.parsevalRelError).toFixed(3)}%` }
    ]);
    Plotly.react("plot-sp-fft", [{
      x: Array.from(sp.freqsFft), y: Array.from(sp.amplitude), name: "FFT Amp", line: { color: PALETTE.blue }
    }], baseLayout("Single-Sided Hann FFT Amplitude", "Frequency (Hz)", "Amplitude", { xaxis: { range: [0, 2.0], title: "Frequency (Hz)" } }), PLOT_CFG);

    Plotly.react("plot-sp-psd", [{
      x: Array.from(sp.freqsPsd), y: Array.from(sp.psd), name: "Welch PSD", line: { color: PALETTE.red }
    }], baseLayout("Welch Power Spectral Density", "Frequency (Hz)", "PSD", {
      xaxis: { range: [0, 2.0], title: "Frequency (Hz)" },
      yaxis: { type: "log", title: "PSD" }
    }), PLOT_CFG);
  }

  function updateNlsDmd() {
    let t, xObs;
    if (uploadedCsv) {
      t = uploadedCsv.t; xObs = uploadedCsv.x;
    } else {
      const cT = numVal("id-c"), kT = numVal("id-k"), noise = numVal("id-noise");
      t = P.linspace(0, 15, 751);
      const sol = P.linearAnalytical(t, 1.0, cT, kT, 1.2, -0.4, 0, 1);
      const rng = P.mulberry32(7);
      xObs = Float64Array.from(sol.x, (v) => v + noise * P.randn(rng));
    }
    const nls = P.estimateLinearParameters(t, xObs, 1.0);
    const dmd = P.delayDMD(t, nls.xFit, 20);

    renderMetrics("nlsMetrics", [
      { label: "NLS c (95% CI)", value: `${nls.c.toFixed(4)} \u00b1 ${nls.ci95C.toFixed(4)}` },
      { label: "NLS k (95% CI)", value: `${nls.k.toFixed(4)} \u00b1 ${nls.ci95K.toFixed(4)}` },
      { label: "Fit R\u00b2", value: nls.r2.toFixed(5) },
      { label: "DMD Eig 1", value: `${dmd.eigRe.toFixed(4)}${dmd.eigIm >= 0 ? "+" : ""}${dmd.eigIm.toFixed(4)}j` }
    ]);

    Plotly.react("plot-nls", [
      { x: Array.from(t), y: Array.from(xObs), mode: "markers", name: "Observations", marker: { color: "#94A3B8", size: 3.5 } },
      { x: Array.from(t), y: Array.from(nls.xFit), mode: "lines", name: "NLS Fit", line: { color: PALETTE.blue, width: 2.2 } },
      { x: Array.from(dmd.tRecon), y: Array.from(dmd.xRecon), mode: "lines", name: "Delay-DMD", line: { color: PALETTE.orange, width: 1.8, dash: "dot" } }
    ], baseLayout("Parameter Estimation & Delay-DMD Reconstruction", "Time t", "x(t)"), PLOT_CFG);
  }

  function updateSindy() {
    const noise = numVal("sy-noise"), thresh = numVal("sy-thresh"), win = intVal("sy-win");
    const t = P.linspace(0, 40, 4001);
    const sol = P.solveDuffing(t, 0.3, -1.0, 1.0, 0.5, 1.2, [0.5, 0.2]);
    const rng = P.mulberry32(7);
    const xNoisy = Float64Array.from(sol.x, (v) => v + noise * P.randn(rng));
    const res = P.discoverSindyModel(t, xNoisy, 1.2, thresh, win);

    $("sindyBanner").innerHTML = `<strong>Discovered Equation:</strong> <code>${res.equation}</code> (Acceleration R\u00b2 = ${res.r2.toFixed(5)})<br><small>True chaotic Duffing target: <code>x'' = +1.0000*x -0.3000*v -1.0000*x^3 +0.5000*cos(wt)</code></small>`;
    const rows = Object.entries(res.terms).map(([term, val]) => `<tr><td>${term}</td><td>${val.toFixed(5)}</td></tr>`).join("");
    $("sindyTable").innerHTML = `<table class="data-table"><thead><tr><th>Active Library Term</th><th>Coefficient</th></tr></thead><tbody>${rows}</tbody></table>`;
  }

  /* ==================== WORKBENCH 6: CATALOG & BENCHMARKS ==================== */
  function initCatalog() {
    const catalog = window.DOLAB_EXPERIMENTS || {};
    const names = Object.keys(catalog).sort();
    $("catalogTable").innerHTML = `<table class="data-table"><thead><tr><th>Filename</th><th>Category</th><th>Model</th><th>Analysis</th><th>Description</th></tr></thead><tbody>` +
      names.map((fn) => {
        const c = catalog[fn];
        return `<tr><td><code>${fn}</code></td><td>${c.category}</td><td>${c.model}</td><td>${c.analysis}</td><td>${c.description}</td></tr>`;
      }).join("") + `</tbody></table>`;

    const sel = $("expSelect");
    sel.innerHTML = names.map((fn) => `<option value="${fn}">${fn}</option>`).join("");
    const showJson = () => {
      const key = sel.value;
      $("expJsonView").textContent = JSON.stringify(catalog[key], null, 2);
    };
    sel.addEventListener("change", showJson);
    showJson();

    $("downloadExpJson").addEventListener("click", () => {
      const key = sel.value;
      downloadText(key, JSON.stringify(catalog[key], null, 2) + "\n", "application/json");
    });

    $("runBenchBtn").addEventListener("click", () => {
      const conv = P.rk4ConvergenceBenchmark();
      const rRk = P.solveVdP(250, 100, 0, 1, [2, 0], "RK45", 1000);
      const rSt = P.solveVdP(250, 100, 0, 1, [2, 0], "TR-BDF2", 1000);
      $("benchCard").style.display = "block";
      $("benchSummary").innerHTML =
        `Stiff Van der Pol (\u03bc=100, T=250): Explicit RK45 took <b>${rRk.runtimeMs.toFixed(1)} ms</b> (${rRk.nfev.toLocaleString()} evals) vs. ` +
        `Implicit TR-BDF2+Jac <b>${rSt.runtimeMs.toFixed(1)} ms</b> (${rSt.nfev.toLocaleString()} evals) — ` +
        `<b>${(rRk.runtimeMs / Math.max(rSt.runtimeMs, 0.1)).toFixed(1)}x speedup</b>.`;
      const rows = conv.dts.map((dt, i) => `
        <tr>
          <td>${dt}</td>
          <td>${conv.errors[i].toExponential(3)}</td>
          <td>${i === 0 ? "\u2014" : conv.observedOrders[i - 1].toFixed(3)}</td>
        </tr>`).join("");
      $("benchTable").innerHTML = `<table class="data-table"><thead><tr><th>Step Size \u0394t</th><th>Absolute Error at t=10</th><th>Observed Order (Theory = 4.000)</th></tr></thead><tbody>${rows}</tbody></table>`;
    });
  }

  /* ==================== NAVIGATION, TABS, THEME & PWA ==================== */
  function activateWorkbench(wbId) {
    document.querySelectorAll(".wb-section").forEach((s) => s.classList.toggle("active", s.id === wbId));
    document.querySelectorAll(".nav-btn").forEach((b) => b.classList.toggle("active", b.dataset.wb === wbId));
    $("sidebar").classList.remove("open");
    $("backdrop").classList.remove("open");

    if (!renderedWorkbenches.has(wbId)) {
      renderedWorkbenches.add(wbId);
      if (wbId === "wb-linear") updateLinear();
      if (wbId === "wb-coupled") { updateCoupled(); updateDuffing(); updateVdP(); }
      if (wbId === "wb-chaos") updateChaos();
      if (wbId === "wb-global") updateBifurcation();
      if (wbId === "wb-sysid") { updateSpectrum(); updateNlsDmd(); updateSindy(); }
    }
    setTimeout(() => window.dispatchEvent(new Event("resize")), 40);
  }

  function setupTabs() {
    document.querySelectorAll(".tabs").forEach((bar) => {
      const btns = bar.querySelectorAll(".tab-btn");
      btns.forEach((btn) => {
        btn.addEventListener("click", () => {
          const target = btn.dataset.tab;
          btns.forEach((b) => b.classList.toggle("active", b === btn));
          const container = bar.parentElement;
          container.querySelectorAll(":scope > .tab-panel").forEach((panel) => {
            panel.classList.toggle("active", panel.id === target);
          });
          if (target === "glb-t2" && !$("plot-basin").data) updateBasin();
          if (target === "glb-t3" && !$("plot-ftle").data) updateFtle();
          if (target === "glb-t4" && !$("plot-esc-surv").data) updateEscape();
          setTimeout(() => window.dispatchEvent(new Event("resize")), 40);
        });
      });
    });
  }

  function toggleTheme() {
    const next = isDark() ? "light" : "dark";
    document.documentElement.setAttribute("data-theme", next);
    localStorage.setItem("dolab-theme", next);
    // Re-render currently visible workbench so Plotly colors adapt
    const active = document.querySelector(".wb-section.active");
    if (active) {
      renderedWorkbenches.delete(active.id);
      activateWorkbench(active.id);
    }
  }

  function setupPwa() {
    if ("serviceWorker" in navigator && (location.protocol === "https:" || location.hostname === "localhost" || location.hostname === "127.0.0.1")) {
      navigator.serviceWorker.register("./sw.js").catch(() => {});
    }
    let deferredPrompt = null;
    window.addEventListener("beforeinstallprompt", (e) => {
      e.preventDefault();
      deferredPrompt = e;
      $("installPwaBtn").style.display = "inline-flex";
    });
    $("installPwaBtn").addEventListener("click", async () => {
      if (!deferredPrompt) return;
      deferredPrompt.prompt();
      await deferredPrompt.userChoice;
      deferredPrompt = null;
      $("installPwaBtn").style.display = "none";
    });
  }

  window.addEventListener("DOMContentLoaded", () => {
    const savedTheme = localStorage.getItem("dolab-theme");
    if (savedTheme === "dark") document.documentElement.setAttribute("data-theme", "dark");

    $("menuToggle").addEventListener("click", () => {
      $("sidebar").classList.toggle("open");
      $("backdrop").classList.toggle("open");
    });
    $("backdrop").addEventListener("click", () => {
      $("sidebar").classList.remove("open");
      $("backdrop").classList.remove("open");
    });
    $("themeToggle").addEventListener("click", toggleTheme);
    $("themeToggleMobile").addEventListener("click", toggleTheme);

    document.querySelectorAll(".nav-btn").forEach((btn) => {
      btn.addEventListener("click", () => activateWorkbench(btn.dataset.wb));
    });

    setupTabs();
    initCatalog();
    setupPwa();

    // Live input listeners
    ["lin-m", "lin-c", "lin-k", "lin-T", "lin-x0", "lin-v0", "lin-F0", "lin-wd"].forEach((id) => {
      $(id).addEventListener("change", updateLinear);
    });
    $("linDownloadCsv").addEventListener("click", () => {
      if (!lastLinearExport) return;
      const { t, x, v, energy } = lastLinearExport;
      let csv = "t,x,v,energy\n";
      for (let i = 0; i < t.length; i++) csv += `${t[i]},${x[i]},${v[i]},${energy[i]}\n`;
      downloadText("linear_trajectory.csv", csv, "text/csv");
    });

    ["c2-m1", "c2-m2", "c2-k1", "c2-k2", "c2-k3"].forEach((id) => $(id).addEventListener("change", updateCoupled));
    ["duf-d", "duf-a", "duf-b", "duf-g", "duf-w"].forEach((id) => $(id).addEventListener("change", updateDuffing));
    ["vdp-mu", "vdp-A", "vdp-w", "vdp-solver"].forEach((id) => $(id).addEventListener("change", updateVdP));
    $("vdp-mu").addEventListener("input", () => { $("vdp-mu-val").textContent = numVal("vdp-mu").toFixed(1); });

    $("ch-g").addEventListener("input", () => { $("ch-g-val").textContent = numVal("ch-g").toFixed(2); });
    $("runChaosBtn").addEventListener("click", updateChaos);

    $("runBifBtn").addEventListener("click", updateBifurcation);
    $("runBasinBtn").addEventListener("click", updateBasin);
    $("runFtleBtn").addEventListener("click", updateFtle);
    $("runEscBtn").addEventListener("click", updateEscape);

    $("runSpecBtn").addEventListener("click", updateSpectrum);
    $("runNlsBtn").addEventListener("click", updateNlsDmd);
    $("runSindyBtn").addEventListener("click", updateSindy);

    $("id-csv").addEventListener("change", (evt) => {
      const file = evt.target.files[0];
      if (!file) { uploadedCsv = null; return; }
      const reader = new FileReader();
      reader.onload = () => {
        const lines = String(reader.result).trim().split(/\r?\n/);
        const header = lines[0].split(",").map((s) => s.trim().toLowerCase());
        const ti = header.indexOf("t"), xi = header.indexOf("x");
        if (ti < 0 || xi < 0) { alert("CSV must contain 't' and 'x' columns."); return; }
        const ts = [], xs = [];
        for (let i = 1; i < lines.length; i++) {
          const cols = lines[i].split(",");
          const tv = parseFloat(cols[ti]), xv = parseFloat(cols[xi]);
          if (Number.isFinite(tv) && Number.isFinite(xv)) { ts.push(tv); xs.push(xv); }
        }
        if (ts.length < 30) { alert("CSV needs at least 30 valid numeric rows."); return; }
        uploadedCsv = { t: Float64Array.from(ts), x: Float64Array.from(xs) };
        updateNlsDmd();
      };
      reader.readAsText(file);
    });

    activateWorkbench("wb-linear");
  });
})();
