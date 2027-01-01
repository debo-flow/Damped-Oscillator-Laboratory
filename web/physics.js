/* ============================================================================
 * Damped Oscillator Laboratory v3.0 — Client-Side Computational Physics Engine
 * Zero external dependencies. Runs natively on Windows, macOS, Linux, Android, iOS.
 * ============================================================================ */
(function (global) {
  "use strict";

  function mulberry32(seed) {
    let a = seed >>> 0;
    return function () {
      a |= 0;
      a = (a + 0x6d2b79f5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function randn(rng) {
    let u = 0, v = 0;
    while (u === 0) u = rng();
    while (v === 0) v = rng();
    return Math.sqrt(-2.0 * Math.log(u)) * Math.cos(2.0 * Math.PI * v);
  }

  function linspace(start, end, n) {
    const out = new Float64Array(n);
    if (n === 1) { out[0] = start; return out; }
    const step = (end - start) / (n - 1);
    for (let i = 0; i < n; i++) out[i] = start + i * step;
    return out;
  }

  function mean(arr) {
    let s = 0;
    for (let i = 0; i < arr.length; i++) s += arr[i];
    return arr.length ? s / arr.length : 0;
  }

  function std(arr) {
    const m = mean(arr);
    let s = 0;
    for (let i = 0; i < arr.length; i++) {
      const d = arr[i] - m;
      s += d * d;
    }
    return arr.length ? Math.sqrt(s / arr.length) : 0;
  }

  function percentile(sortedArr, p) {
    if (!sortedArr.length) return 0;
    const idx = (p / 100) * (sortedArr.length - 1);
    const lo = Math.floor(idx), hi = Math.ceil(idx);
    if (lo === hi) return sortedArr[lo];
    return sortedArr[lo] + (idx - lo) * (sortedArr[hi] - sortedArr[lo]);
  }

  function polyfitLine(x, y) {
    const n = x.length;
    let sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (let i = 0; i < n; i++) {
      sx += x[i]; sy += y[i]; sxx += x[i] * x[i]; sxy += x[i] * y[i];
    }
    const denom = n * sxx - sx * sx;
    if (Math.abs(denom) < 1e-30) return { slope: 0, intercept: sy / Math.max(1, n) };
    const slope = (n * sxy - sx * sy) / denom;
    const intercept = (sy - slope * sx) / n;
    return { slope, intercept };
  }

  // Gaussian elimination with partial pivoting for small dense systems A x = b
  function solveLinearSystem(A, b) {
    const n = b.length;
    const M = A.map((row, i) => {
      const r = new Float64Array(n + 1);
      for (let j = 0; j < n; j++) r[j] = row[j];
      r[n] = b[i];
      return r;
    });
    for (let col = 0; col < n; col++) {
      let piv = col, maxAbs = Math.abs(M[col][col]);
      for (let r = col + 1; r < n; r++) {
        const v = Math.abs(M[r][col]);
        if (v > maxAbs) { maxAbs = v; piv = r; }
      }
      if (maxAbs < 1e-15) continue;
      if (piv !== col) { const tmp = M[col]; M[col] = M[piv]; M[piv] = tmp; }
      const diag = M[col][col];
      for (let r = col + 1; r < n; r++) {
        const f = M[r][col] / diag;
        for (let c = col; c <= n; c++) M[r][c] -= f * M[col][c];
      }
    }
    const x = new Float64Array(n);
    for (let i = n - 1; i >= 0; i--) {
      let s = M[i][n];
      for (let j = i + 1; j < n; j++) s -= M[i][j] * x[j];
      x[i] = Math.abs(M[i][i]) > 1e-15 ? s / M[i][i] : 0;
    }
    return x;
  }

  function invertSmallMatrix(A) {
    const n = A.length;
    const inv = Array.from({ length: n }, () => new Float64Array(n));
    for (let col = 0; col < n; col++) {
      const e = new Float64Array(n);
      e[col] = 1;
      const x = solveLinearSystem(A, e);
      for (let r = 0; r < n; r++) inv[r][col] = x[r];
    }
    return inv;
  }

  // Adaptive Dormand-Prince RK45 with cubic Hermite dense output
  function dopri5(rhs, t0, tEnd, y0, tEval, rtol = 1e-9, atol = 1e-11, maxSteps = 200000) {
    const dim = y0.length;
    const dir = tEnd >= t0 ? 1 : -1;
    let t = t0;
    let y = Float64Array.from(y0);
    let f1 = rhs(t, y);
    let nfev = 1;

    let h = Math.min(Math.abs(tEnd - t0) / 20, 0.05) * dir;
    if (h === 0) h = 1e-3 * dir;

    const out = Array.from({ length: dim }, () => new Float64Array(tEval.length));
    let evalIdx = 0;
    while (evalIdx < tEval.length && (dir > 0 ? tEval[evalIdx] <= t0 : tEval[evalIdx] >= t0)) {
      for (let d = 0; d < dim; d++) out[d][evalIdx] = y[d];
      evalIdx++;
    }

    const yt = new Float64Array(dim);
    const yNew = new Float64Array(dim);
    const yErr = new Float64Array(dim);

    let steps = 0;
    while (dir * (tEnd - t) > 1e-12 && steps < maxSteps) {
      if (dir * (t + h - tEnd) > 0) h = tEnd - t;

      for (let d = 0; d < dim; d++) yt[d] = y[d] + h * (1 / 5) * f1[d];
      const f2 = rhs(t + h * (1 / 5), yt);

      for (let d = 0; d < dim; d++) yt[d] = y[d] + h * ((3 / 40) * f1[d] + (9 / 40) * f2[d]);
      const f3 = rhs(t + h * (3 / 10), yt);

      for (let d = 0; d < dim; d++) yt[d] = y[d] + h * ((44 / 45) * f1[d] - (56 / 15) * f2[d] + (32 / 9) * f3[d]);
      const f4 = rhs(t + h * (4 / 5), yt);

      for (let d = 0; d < dim; d++) {
        yt[d] = y[d] + h * ((19372 / 6561) * f1[d] - (25360 / 2187) * f2[d] + (64448 / 6561) * f3[d] - (212 / 729) * f4[d]);
      }
      const f5 = rhs(t + h * (8 / 9), yt);

      for (let d = 0; d < dim; d++) {
        yt[d] = y[d] + h * ((9017 / 3168) * f1[d] - (355 / 33) * f2[d] + (46732 / 5247) * f3[d] + (49 / 176) * f4[d] - (5103 / 18656) * f5[d]);
      }
      const f6 = rhs(t + h, yt);

      for (let d = 0; d < dim; d++) {
        yNew[d] = y[d] + h * ((35 / 384) * f1[d] + (500 / 1113) * f3[d] + (125 / 192) * f4[d] - (2187 / 6784) * f5[d] + (11 / 84) * f6[d]);
      }
      const f7 = rhs(t + h, yNew);
      nfev += 6;

      let errSq = 0;
      for (let d = 0; d < dim; d++) {
        yErr[d] = h * ((71 / 57600) * f1[d] - (71 / 16695) * f3[d] + (71 / 1920) * f4[d] - (17253 / 339200) * f5[d] + (22 / 525) * f6[d] - (1 / 40) * f7[d]);
        const sc = atol + rtol * Math.max(Math.abs(y[d]), Math.abs(yNew[d]));
        const r = yErr[d] / sc;
        errSq += r * r;
      }
      const errNorm = Math.sqrt(errSq / dim);

      if (errNorm <= 1.0 || Math.abs(h) <= 1e-11) {
        const tNext = t + h;
        // Cubic Hermite interpolation onto all tEval points in [t, tNext]
        while (evalIdx < tEval.length && dir * (tEval[evalIdx] - tNext) <= 1e-12) {
          const s = (tEval[evalIdx] - t) / h;
          const s2 = s * s, s3 = s2 * s;
          const h00 = 2 * s3 - 3 * s2 + 1;
          const h10 = s3 - 2 * s2 + s;
          const h01 = -2 * s3 + 3 * s2;
          const h11 = s3 - s2;
          for (let d = 0; d < dim; d++) {
            out[d][evalIdx] = h00 * y[d] + h10 * h * f1[d] + h01 * yNew[d] + h11 * h * f7[d];
          }
          evalIdx++;
        }
        t = tNext;
        y.set(yNew);
        f1 = f7;
        steps++;
        const fac = Math.min(5.0, Math.max(0.2, 0.9 * Math.pow(Math.max(errNorm, 1e-15), -0.2)));
        h *= fac;
      } else {
        const fac = Math.max(0.1, 0.9 * Math.pow(errNorm, -0.25));
        h *= fac;
      }
    }

    while (evalIdx < tEval.length) {
      for (let d = 0; d < dim; d++) out[d][evalIdx] = y[d];
      evalIdx++;
    }
    return { t: tEval, y: out, nfev, steps };
  }

  /* =========================================================================
   * 1. LINEAR OSCILLATOR (5-REGIME ANALYTICAL + EXACT ENERGY + BODE FRF)
   * ========================================================================= */
  function linearAnalytical(t, m, c, k, x0, v0, F0 = 0.0, omegaD = 1.0, phase = 0.0) {
    const n = t.length;
    const omega0 = Math.sqrt(k / m);
    const zeta = c / (2 * Math.sqrt(k * m));
    const f0 = F0 / m;
    const secular = F0 !== 0 && zeta < 1e-12 && Math.abs(omegaD - omega0) < 1e-10 * omega0;

    const xp = new Float64Array(n);
    const vp = new Float64Array(n);
    if (F0 !== 0) {
      if (secular) {
        const coef = f0 / (2 * omega0);
        for (let i = 0; i < n; i++) {
          const ang = omega0 * t[i] + phase;
          xp[i] = coef * t[i] * Math.sin(ang);
          vp[i] = coef * (Math.sin(ang) + omega0 * t[i] * Math.cos(ang));
        }
      } else {
        const dr = omega0 * omega0 - omegaD * omegaD;
        const di = 2 * zeta * omega0 * omegaD;
        const mag2 = dr * dr + di * di;
        const nr = f0 * Math.cos(phase);
        const ni = f0 * Math.sin(phase);
        const Xr = (nr * dr + ni * di) / mag2;
        const Xi = (ni * dr - nr * di) / mag2;
        for (let i = 0; i < n; i++) {
          const cw = Math.cos(omegaD * t[i]);
          const sw = Math.sin(omegaD * t[i]);
          xp[i] = Xr * cw - Xi * sw;
          vp[i] = -omegaD * (Xr * sw + Xi * cw);
        }
      }
    }

    const xh0 = x0 - xp[0];
    const vh0 = v0 - vp[0];
    const x = new Float64Array(n);
    const v = new Float64Array(n);
    let regime = "underdamped";

    if (zeta < 1e-12) {
      regime = "undamped";
      const A = xh0, B = vh0 / omega0;
      for (let i = 0; i < n; i++) {
        const tau = t[i] - t[0];
        const ct = Math.cos(omega0 * tau), st = Math.sin(omega0 * tau);
        x[i] = A * ct + B * st + xp[i];
        v[i] = -A * omega0 * st + B * omega0 * ct + vp[i];
      }
    } else if (Math.abs(zeta - 1.0) <= 1e-7) {
      regime = "critically_damped";
      const c1 = xh0, c2 = vh0 + omega0 * xh0;
      for (let i = 0; i < n; i++) {
        const tau = t[i] - t[0];
        const env = Math.exp(-omega0 * tau);
        const lin = c1 + c2 * tau;
        x[i] = lin * env + xp[i];
        v[i] = (c2 - omega0 * lin) * env + vp[i];
      }
    } else if (zeta < 1.0) {
      regime = "underdamped";
      const wd = omega0 * Math.sqrt(1 - zeta * zeta);
      const alpha = zeta * omega0;
      const A = xh0, B = (vh0 + alpha * xh0) / wd;
      for (let i = 0; i < n; i++) {
        const tau = t[i] - t[0];
        const env = Math.exp(-alpha * tau);
        const ct = Math.cos(wd * tau), st = Math.sin(wd * tau);
        x[i] = env * (A * ct + B * st) + xp[i];
        v[i] = env * ((-alpha * A + wd * B) * ct + (-alpha * B - wd * A) * st) + vp[i];
      }
    } else {
      regime = "overdamped";
      const s = omega0 * Math.sqrt(zeta * zeta - 1);
      const r1 = -zeta * omega0 + s;
      const r2 = -zeta * omega0 - s;
      const c1 = (vh0 - r2 * xh0) / (r1 - r2);
      const c2 = xh0 - c1;
      for (let i = 0; i < n; i++) {
        const tau = t[i] - t[0];
        const e1 = Math.exp(r1 * tau), e2 = Math.exp(r2 * tau);
        x[i] = c1 * e1 + c2 * e2 + xp[i];
        v[i] = c1 * r1 * e1 + c2 * r2 * e2 + vp[i];
      }
    }

    return {
      t, x, v, omega0, zeta,
      qFactor: zeta > 1e-12 ? 1 / (2 * zeta) : Infinity,
      regime, secularResonance: secular
    };
  }

  function solveLinearExactEnergy(t, m, c, k, x0, v0, F0 = 0.0, omegaD = 1.0, phase = 0.0) {
    const rhs = (ti, y) => {
      const xi = y[0], vi = y[1];
      const force = F0 * Math.cos(omegaD * ti + phase);
      const acc = (force - c * vi - k * xi) / m;
      return [vi, acc, force * vi, c * vi * vi];
    };
    const sol = dopri5(rhs, t[0], t[t.length - 1], [x0, v0, 0, 0], t, 1e-10, 1e-12);
    const x = sol.y[0], v = sol.y[1], wDrive = sol.y[2], wDiss = sol.y[3];
    const n = t.length;
    const kinetic = new Float64Array(n);
    const potential = new Float64Array(n);
    const totalEnergy = new Float64Array(n);
    const balanceResidual = new Float64Array(n);
    let maxErr = 0;
    const e0 = 0.5 * m * v[0] * v[0] + 0.5 * k * x[0] * x[0];
    for (let i = 0; i < n; i++) {
      kinetic[i] = 0.5 * m * v[i] * v[i];
      potential[i] = 0.5 * k * x[i] * x[i];
      totalEnergy[i] = kinetic[i] + potential[i];
      balanceResidual[i] = (totalEnergy[i] - e0) - (wDrive[i] - wDiss[i]);
      const ae = Math.abs(balanceResidual[i]);
      if (ae > maxErr) maxErr = ae;
    }
    return { t, x, v, kinetic, potential, totalEnergy, wDrive, wDiss, balanceResidual, maxBalanceError: maxErr, nfev: sol.nfev };
  }

  function computeFrequencyResponse(m, c, k, F0 = 1.0, nPoints = 400) {
    const omega0 = Math.sqrt(k / m);
    const zeta = c / (2 * Math.sqrt(k * m));
    const omegas = linspace(0.05, 3.0 * omega0, nPoints);
    const amplitude = new Float64Array(nPoints);
    const phaseDeg = new Float64Array(nPoints);
    for (let i = 0; i < nPoints; i++) {
      const w = omegas[i];
      const dr = k - m * w * w;
      const di = c * w;
      const mag = Math.hypot(dr, di);
      amplitude[i] = F0 / Math.max(mag, 1e-12);
      phaseDeg[i] = (-Math.atan2(di, dr)) * (180 / Math.PI);
    }
    return { omega: omegas, amplitude, phaseDeg, omega0, zeta };
  }

  /* =========================================================================
   * 2. COUPLED 2-DOF NORMAL MODES, DUFFING MANIFOLDS & AUTO-STIFF VAN DER POL
   * ========================================================================= */
  function solveCoupled2DOF(t, m1, m2, k1, k2, k3, y0 = [1, 0, 0, 0]) {
    // Symmetric matrix S = M^{-1/2} K M^{-1/2}
    const s11 = (k1 + k2) / m1;
    const s22 = (k2 + k3) / m2;
    const s12 = -k2 / Math.sqrt(m1 * m2);
    const tr = s11 + s22;
    const diff = s11 - s22;
    const disc = Math.sqrt(diff * diff + 4 * s12 * s12);
    const lam1 = Math.max(0, 0.5 * (tr - disc));
    const lam2 = Math.max(0, 0.5 * (tr + disc));

    const theta = 0.5 * Math.atan2(2 * s12, s11 - s22);
    const ct = Math.cos(theta), st = Math.sin(theta);
    // Check ordering so eigenvector 0 corresponds to lam1
    let u1 = [ct, st], u2 = [-st, ct];
    const rq1 = u1[0] * (s11 * u1[0] + s12 * u1[1]) + u1[1] * (s12 * u1[0] + s22 * u1[1]);
    if (Math.abs(rq1 - lam1) > Math.abs(rq1 - lam2)) {
      const tmp = u1; u1 = u2; u2 = tmp;
    }
    // Transform back: v = M^{-1/2} u => V^T M V = I identically
    const v1 = [u1[0] / Math.sqrt(m1), u1[1] / Math.sqrt(m2)];
    const v2 = [u2[0] / Math.sqrt(m1), u2[1] / Math.sqrt(m2)];
    const mOrthoErr = Math.max(
      Math.abs(v1[0] * m1 * v1[0] + v1[1] * m2 * v1[1] - 1),
      Math.abs(v2[0] * m1 * v2[0] + v2[1] * m2 * v2[1] - 1),
      Math.abs(v1[0] * m1 * v2[0] + v1[1] * m2 * v2[1])
    );

    const rhs = (ti, y) => {
      const x1 = y[0], x2 = y[1], vel1 = y[2], vel2 = y[3];
      const a1 = (-k1 * x1 - k2 * (x1 - x2)) / m1;
      const a2 = (-k3 * x2 - k2 * (x2 - x1)) / m2;
      return [vel1, vel2, a1, a2];
    };
    const sol = dopri5(rhs, t[0], t[t.length - 1], y0, t, 1e-9, 1e-11);
    const x1 = sol.y[0], x2 = sol.y[1], vel1 = sol.y[2], vel2 = sol.y[3];
    const n = t.length;
    const e1 = new Float64Array(n), e2 = new Float64Array(n), eTot = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      e1[i] = 0.5 * m1 * vel1[i] * vel1[i] + 0.5 * k1 * x1[i] * x1[i];
      e2[i] = 0.5 * m2 * vel2[i] * vel2[i] + 0.5 * k3 * x2[i] * x2[i];
      eTot[i] = e1[i] + e2[i] + 0.5 * k2 * (x1[i] - x2[i]) * (x1[i] - x2[i]);
    }
    return {
      t, x1, x2, v1: vel1, v2: vel2,
      modalOmegas: [Math.sqrt(lam1), Math.sqrt(lam2)],
      mOrthoError: mOrthoErr,
      energyMass1: e1, energyMass2: e2, totalEnergy: eTot
    };
  }

  function duffingEquilibria(delta, alpha, beta) {
    const xs = [0];
    if (beta !== 0 && -alpha / beta > 0) {
      const r = Math.sqrt(-alpha / beta);
      xs.push(-r, r);
    }
    xs.sort((a, b) => a - b);
    return xs.map((xeq) => {
      const kEff = alpha + 3 * beta * xeq * xeq;
      const disc = delta * delta - 4 * kEff;
      let kind = "Center (neutral)";
      if (disc >= 0) {
        const s = Math.sqrt(disc);
        const l1 = 0.5 * (-delta + s), l2 = 0.5 * (-delta - s);
        if (l1 * l2 < -1e-12) kind = "Saddle (unstable)";
        else if (Math.max(l1, l2) < -1e-12) kind = "Stable node";
        else if (Math.min(l1, l2) > 1e-12) kind = "Unstable node";
      } else {
        if (-delta < -1e-12) kind = "Stable spiral";
        else if (-delta > 1e-12) kind = "Unstable spiral";
      }
      return {
        xEq: xeq,
        potentialV: 0.5 * alpha * xeq * xeq + 0.25 * beta * Math.pow(xeq, 4),
        classification: kind
      };
    });
  }

  function solveDuffing(t, delta, alpha, beta, gamma, omega, y0 = [0.1, 0.0]) {
    const rhs = (ti, y) => [y[1], gamma * Math.cos(omega * ti) - delta * y[1] - alpha * y[0] - beta * y[0] * y[0] * y[0]];
    const sol = dopri5(rhs, t[0], t[t.length - 1], y0, t, 1e-8, 1e-10);
    return { t, x: sol.y[0], v: sol.y[1], nfev: sol.nfev };
  }

  function duffingSaddleManifolds(delta, alpha, beta, tForward = 24, tBackward = 10, rMax = 2.4) {
    const s = Math.sqrt(delta * delta - 4 * alpha);
    const lamU = 0.5 * (-delta + s);
    const lamS = 0.5 * (-delta - s);
    const vuNorm = Math.hypot(1, lamU);
    const vsNorm = Math.hypot(1, lamS);
    const vu = [1 / vuNorm, lamU / vuNorm];
    const vs = [1 / vsNorm, lamS / vsNorm];
    const eps = 1e-4;
    const rhs = (ti, y) => [y[1], -delta * y[1] - alpha * y[0] - beta * y[0] * y[0] * y[0]];

    const branches = {};
    for (const [sign, tag] of [[1, "plus"], [-1, "minus"]]) {
      const tf = linspace(0, tForward, 600);
      const su = dopri5(rhs, 0, tForward, [sign * eps * vu[0], sign * eps * vu[1]], tf, 1e-8, 1e-10);
      branches[`wu_${tag}`] = { x: su.y[0], v: su.y[1] };

      // Backward manifold with radius clamp
      const bx = [], bv = [];
      let x = sign * eps * vs[0], v = sign * eps * vs[1];
      const dt = -0.02;
      const steps = Math.round(tBackward / 0.02);
      for (let i = 0; i < steps; i++) {
        bx.push(x); bv.push(v);
        if (x * x + v * v > rMax * rMax) break;
        const k1x = v, k1v = -delta * v - alpha * x - beta * x * x * x;
        const x2 = x + 0.5 * dt * k1x, v2 = v + 0.5 * dt * k1v;
        const k2x = v2, k2v = -delta * v2 - alpha * x2 - beta * x2 * x2 * x2;
        const x3 = x + 0.5 * dt * k2x, v3 = v + 0.5 * dt * k2v;
        const k3x = v3, k3v = -delta * v3 - alpha * x3 - beta * x3 * x3 * x3;
        const x4 = x + dt * k3x, v4 = v + dt * k3v;
        const k4x = v4, k4v = -delta * v4 - alpha * x4 - beta * x4 * x4 * x4;
        x += (dt / 6) * (k1x + 2 * k2x + 2 * k3x + k4x);
        v += (dt / 6) * (k1v + 2 * k2v + 2 * k3v + k4v);
      }
      branches[`ws_${tag}`] = { x: bx, v: bv };
    }
    return { lambdaU: lamU, lambdaS: lamS, branches };
  }

  // L-stable adaptive TR-BDF2 with exact 2x2 analytic Jacobian for stiff Van der Pol
  function solveVdPStiffTRBDF2(tEnd, mu, A, omega, y0, nEval = 1800) {
    const tStart = performance.now();
    const gamma = 2.0 - Math.SQRT2;
    const d = gamma / 2.0;
    const wA = 1.0 / (gamma * (2.0 - gamma));
    const wB = ((1.0 - gamma) * (1.0 - gamma)) / (gamma * (2.0 - gamma));
    const cLte = (3 * gamma * gamma - 4 * gamma + 2) / (6.0 * (2.0 - gamma));
    const e0 = cLte / gamma, e1 = -cLte / (gamma * (1 - gamma)), e2 = cLte / (1 - gamma);

    const rhs = (t, x, v) => [v, mu * (1 - x * x) * v - x + A * Math.cos(omega * t)];
    const rtol = 1e-5, atol = 1e-7;
    const tEval = linspace(0, tEnd, nEval);
    const xOut = new Float64Array(nEval);
    const vOut = new Float64Array(nEval);
    xOut[0] = y0[0]; vOut[0] = y0[1];
    let evalIdx = 1;

    let t = 0, x = y0[0], v = y0[1];
    let [fn0, fn1] = rhs(t, x, v);
    let nfev = 1, njev = 0;
    let h = Math.min(0.05, 0.5 / Math.max(1, Math.abs(mu)));
    let steps = 0;

    while (t < tEnd - 1e-12 && steps < 100000) {
      if (t + h > tEnd) h = tEnd - t;
      const dh = d * h;

      // Stage 1: Trapezoidal to t + gamma*h
      const tg = t + gamma * h;
      const r10 = x + dh * fn0, r11 = v + dh * fn1;
      let xg = x + gamma * h * fn0, vg = v + gamma * h * fn1;
      let fg0 = 0, fg1 = 0, ok = false;
      for (let it = 0; it < 8; it++) {
        [fg0, fg1] = rhs(tg, xg, vg); nfev++;
        const res0 = xg - dh * fg0 - r10;
        const res1 = vg - dh * fg1 - r11;
        const tol = 1e-11 * (1 + Math.max(Math.abs(xg), Math.abs(vg)));
        if (Math.max(Math.abs(res0), Math.abs(res1)) < tol) { ok = true; break; }
        const j10 = -2 * mu * xg * vg - 1, j11 = mu * (1 - xg * xg); njev++;
        const m00 = 1, m01 = -dh, m10 = -dh * j10, m11 = 1 - dh * j11;
        const det = m00 * m11 - m01 * m10;
        const dx = (m11 * res0 - m01 * res1) / det;
        const dv = (-m10 * res0 + m00 * res1) / det;
        xg -= dx; vg -= dv;
        if (Math.max(Math.abs(dx), Math.abs(dv)) < tol) { [fg0, fg1] = rhs(tg, xg, vg); nfev++; ok = true; break; }
      }

      // Stage 2: BDF2 to t + h
      let x1 = 0, v1 = 0, f10 = 0, f11 = 0;
      if (ok) {
        ok = false;
        const t1 = t + h;
        const r20 = wA * xg - wB * x, r21 = wA * vg - wB * v;
        x1 = xg + (1 - gamma) * h * fg0;
        v1 = vg + (1 - gamma) * h * fg1;
        for (let it = 0; it < 8; it++) {
          [f10, f11] = rhs(t1, x1, v1); nfev++;
          const res0 = x1 - dh * f10 - r20;
          const res1 = v1 - dh * f11 - r21;
          const tol = 1e-11 * (1 + Math.max(Math.abs(x1), Math.abs(v1)));
          if (Math.max(Math.abs(res0), Math.abs(res1)) < tol) { ok = true; break; }
          const j10 = -2 * mu * x1 * v1 - 1, j11 = mu * (1 - x1 * x1); njev++;
          const m00 = 1, m01 = -dh, m10 = -dh * j10, m11 = 1 - dh * j11;
          const det = m00 * m11 - m01 * m10;
          const dx = (m11 * res0 - m01 * res1) / det;
          const dv = (-m10 * res0 + m00 * res1) / det;
          x1 -= dx; v1 -= dv;
          if (Math.max(Math.abs(dx), Math.abs(dv)) < tol) { [f10, f11] = rhs(t1, x1, v1); nfev++; ok = true; break; }
        }
      }

      if (!ok || !Number.isFinite(x1) || !Number.isFinite(v1)) {
        h *= 0.35;
        continue;
      }

      const er0 = h * (e0 * fn0 + e1 * fg0 + e2 * f10);
      const er1 = h * (e0 * fn1 + e1 * fg1 + e2 * f11);
      const s0 = atol + rtol * Math.max(Math.abs(x), Math.abs(x1));
      const s1 = atol + rtol * Math.max(Math.abs(v), Math.abs(v1));
      const errNorm = Math.sqrt(0.5 * ((er0 / s0) ** 2 + (er1 / s1) ** 2));

      if (errNorm <= 1.0 || h <= 1e-9) {
        const tNext = t + h;
        while (evalIdx < nEval && tEval[evalIdx] <= tNext + 1e-12) {
          const s = (tEval[evalIdx] - t) / h;
          const s2 = s * s, s3 = s2 * s;
          const h00 = 2 * s3 - 3 * s2 + 1, h10 = s3 - 2 * s2 + s;
          const h01 = -2 * s3 + 3 * s2, h11 = s3 - s2;
          xOut[evalIdx] = h00 * x + h10 * h * fn0 + h01 * x1 + h11 * h * f10;
          vOut[evalIdx] = h00 * v + h10 * h * fn1 + h01 * v1 + h11 * h * f11;
          evalIdx++;
        }
        t = tNext; x = x1; v = v1; fn0 = f10; fn1 = f11; steps++;
        const fac = Math.min(3.0, Math.max(0.3, 0.9 * Math.pow(Math.max(errNorm, 1e-12), -1 / 3)));
        h = Math.min(h * fac, tEnd / 40);
      } else {
        h *= Math.max(0.2, 0.9 * Math.pow(errNorm, -1 / 3));
      }
    }
    while (evalIdx < nEval) { xOut[evalIdx] = x; vOut[evalIdx] = v; evalIdx++; }

    return {
      t: tEval, x: xOut, v: vOut,
      solverUsed: "TR-BDF2 (Implicit + Analytic Jac)",
      nfev, njev, runtimeMs: performance.now() - tStart
    };
  }

  function solveVdP(tEnd = 60, mu = 1, A = 0, omega = 1, y0 = [2, 0], solverMode = "auto", nEval = 1800) {
    const useStiff = solverMode === "TR-BDF2" || (solverMode === "auto" && Math.abs(mu) >= 15);
    if (useStiff) return solveVdPStiffTRBDF2(tEnd, mu, A, omega, y0, nEval);
    const t0 = performance.now();
    const tEval = linspace(0, tEnd, nEval);
    const rhs = (ti, y) => [y[1], mu * (1 - y[0] * y[0]) * y[1] - y[0] + A * Math.cos(omega * ti)];
    const sol = dopri5(rhs, 0, tEnd, y0, tEval, 1e-6, 1e-8, 300000);
    return {
      t: tEval, x: sol.y[0], v: sol.y[1],
      solverUsed: "RK45 (Explicit DOPRI5)",
      nfev: sol.nfev, njev: 0, runtimeMs: performance.now() - t0
    };
  }

  /* =========================================================================
   * 3. CHAOS: BENETTIN-WOLF QR LYAPUNOV, POINCARE, 0-1 TEST, GP D2
   * ========================================================================= */
  function kaplanYorkeDimension(exponents) {
    const exps = exponents.slice().sort((a, b) => b - a);
    if (!exps.length || exps[0] <= 0) return 0;
    let csum = 0, j = 0;
    for (let i = 0; i < exps.length; i++) {
      if (csum + exps[i] >= 0) { csum += exps[i]; j = i; } else break;
    }
    if (j === exps.length - 1) return exps.length;
    return (j + 1) + csum / Math.abs(exps[j + 1]);
  }

  function lyapunovSpectrumDuffing(delta, alpha, beta, gamma, omega, y0 = [0.1, 0], nTransient = 50, nSteps = 320) {
    const T = (2 * Math.PI) / omega;
    const dtQr = T / 4;
    const subSteps = 20;
    const h = dtQr / subSteps;

    let x = y0[0], v = y0[1], t = 0;
    // Burn transient
    const transSteps = nTransient * subSteps;
    for (let i = 0; i < transSteps; i++) {
      const c0 = Math.cos(omega * t), ch = Math.cos(omega * (t + 0.5 * h)), c1 = Math.cos(omega * (t + h));
      const k1x = v, k1v = gamma * c0 - delta * v - alpha * x - beta * x * x * x;
      const x2 = x + 0.5 * h * k1x, v2 = v + 0.5 * h * k1v;
      const k2x = v2, k2v = gamma * ch - delta * v2 - alpha * x2 - beta * x2 * x2 * x2;
      const x3 = x + 0.5 * h * k2x, v3 = v + 0.5 * h * k2v;
      const k3x = v3, k3v = gamma * ch - delta * v3 - alpha * x3 - beta * x3 * x3 * x3;
      const x4 = x + h * k3x, v4 = v + h * k3v;
      const k4x = v4, k4v = gamma * c1 - delta * v4 - alpha * x4 - beta * x4 * x4 * x4;
      x += (h / 6) * (k1x + 2 * k2x + 2 * k3x + k4x);
      v += (h / 6) * (k1v + 2 * k2v + 2 * k3v + k4v);
      t += h;
    }

    // 6-state variational RK4: [x, v, p00, p01, p10, p11]
    let q00 = 1, q01 = 0, q10 = 0, q11 = 1;
    let sum1 = 0, sum2 = 0;
    const tHist = new Float64Array(nSteps);
    const l1Hist = new Float64Array(nSteps);
    const l2Hist = new Float64Array(nSteps);

    function augDeriv(ti, z) {
      const zx = z[0], zv = z[1];
      const j10 = -(alpha + 3 * beta * zx * zx), j11 = -delta;
      return [
        zv,
        gamma * Math.cos(omega * ti) - delta * zv - alpha * zx - beta * zx * zx * zx,
        z[4],
        z[5],
        j10 * z[2] + j11 * z[4],
        j10 * z[3] + j11 * z[5]
      ];
    }

    for (let k = 0; k < nSteps; k++) {
      let z = [x, v, q00, q01, q10, q11];
      for (let s = 0; s < subSteps; s++) {
        const k1 = augDeriv(t, z);
        const z2 = z.map((val, idx) => val + 0.5 * h * k1[idx]);
        const k2 = augDeriv(t + 0.5 * h, z2);
        const z3 = z.map((val, idx) => val + 0.5 * h * k2[idx]);
        const k3 = augDeriv(t + 0.5 * h, z3);
        const z4 = z.map((val, idx) => val + h * k3[idx]);
        const k4 = augDeriv(t + h, z4);
        for (let idx = 0; idx < 6; idx++) z[idx] += (h / 6) * (k1[idx] + 2 * k2[idx] + 2 * k3[idx] + k4[idx]);
        t += h;
      }
      x = z[0]; v = z[1];
      // Gram-Schmidt 2x2 QR orthogonalization
      const a0 = z[2], a1 = z[4], b0 = z[3], b1 = z[5];
      const r11 = Math.max(Math.hypot(a0, a1), 1e-300);
      q00 = a0 / r11; q10 = a1 / r11;
      const r12 = q00 * b0 + q10 * b1;
      const u0 = b0 - r12 * q00, u1 = b1 - r12 * q10;
      const r22 = Math.max(Math.hypot(u0, u1), 1e-300);
      q01 = u0 / r22; q11 = u1 / r22;

      sum1 += Math.log(r11);
      sum2 += Math.log(r22);
      const elapsed = (k + 1) * dtQr;
      tHist[k] = elapsed;
      l1Hist[k] = sum1 / elapsed;
      l2Hist[k] = sum2 / elapsed;
    }

    const lam1 = Math.max(l1Hist[nSteps - 1], l2Hist[nSteps - 1]);
    const lam2 = Math.min(l1Hist[nSteps - 1], l2Hist[nSteps - 1]);
    return {
      lambda1: lam1,
      lambda2: lam2,
      liouvilleError: Math.abs(lam1 + lam2 + delta),
      dKyFlow: kaplanYorkeDimension([lam1, 0, lam2]),
      tHistory: tHist,
      l1History: l1Hist,
      l2History: l2Hist
    };
  }

  function sampleStroboscopicDuffing(delta, alpha, beta, gamma, omega, y0 = [0.1, 0], nTrans = 70, nPoints = 900) {
    const T = (2 * Math.PI) / omega;
    const stepsPerT = 60;
    const dt = T / stepsPerT;
    const cos0 = new Float64Array(stepsPerT);
    const cosH = new Float64Array(stepsPerT);
    const cos1 = new Float64Array(stepsPerT);
    for (let s = 0; s < stepsPerT; s++) {
      cos0[s] = Math.cos(omega * s * dt);
      cosH[s] = Math.cos(omega * (s + 0.5) * dt);
      cos1[s] = Math.cos(omega * (s + 1.0) * dt);
    }
    let x = y0[0], v = y0[1];
    const stepPeriod = () => {
      for (let s = 0; s < stepsPerT; s++) {
        const c0 = cos0[s], ch = cosH[s], c1 = cos1[s];
        const k1x = v, k1v = gamma * c0 - delta * v - alpha * x - beta * x * x * x;
        const x2 = x + 0.5 * dt * k1x, v2 = v + 0.5 * dt * k1v;
        const k2x = v2, k2v = gamma * ch - delta * v2 - alpha * x2 - beta * x2 * x2 * x2;
        const x3 = x + 0.5 * dt * k2x, v3 = v + 0.5 * dt * k2v;
        const k3x = v3, k3v = gamma * ch - delta * v3 - alpha * x3 - beta * x3 * x3 * x3;
        const x4 = x + dt * k3x, v4 = v + dt * k3v;
        const k4x = v4, k4v = gamma * c1 - delta * v4 - alpha * x4 - beta * x4 * x4 * x4;
        x += (dt / 6) * (k1x + 2 * k2x + 2 * k3x + k4x);
        v += (dt / 6) * (k1v + 2 * k2v + 2 * k3v + k4v);
      }
    };
    for (let i = 0; i < nTrans; i++) stepPeriod();
    const xp = new Float64Array(nPoints);
    const vp = new Float64Array(nPoints);
    for (let i = 0; i < nPoints; i++) {
      stepPeriod();
      xp[i] = x; vp[i] = v;
    }
    return { x: xp, v: vp };
  }

  function zeroOneChaosTest(phi, seed = 42, nC = 50) {
    const N = phi.length;
    let absMean = 0;
    for (let i = 0; i < N; i++) absMean += Math.abs(phi[i]);
    absMean /= Math.max(1, N);
    const sd = std(phi);
    if (sd < 1e-6 * Math.max(1, absMean)) {
      return {
        K: 0, pSample: new Float64Array(N), qSample: new Float64Array(N),
        verdict: "Regular (fixed-point / period-1)"
      };
    }
    const mu = mean(phi);
    const phiNorm = new Float64Array(N);
    for (let i = 0; i < N; i++) phiNorm[i] = (phi[i] - mu) / sd;

    const nCut = Math.max(10, Math.min(Math.floor(N / 10), 120));
    const rng = mulberry32(seed);
    const kcList = [];
    const pqStore = [];

    for (let ci = 0; ci < nC; ci++) {
      const c = (Math.PI / 5) + rng() * ((3 * Math.PI) / 5);
      const p = new Float64Array(N), q = new Float64Array(N);
      let sp = 0, sq = 0;
      for (let i = 0; i < N; i++) {
        const ang = (i + 1) * c;
        sp += phiNorm[i] * Math.cos(ang);
        sq += phiNorm[i] * Math.sin(ang);
        p[i] = sp; q[i] = sq;
      }
      const lags = new Float64Array(nCut);
      const D = new Float64Array(nCut);
      for (let lag = 1; lag <= nCut; lag++) {
        let ms = 0;
        const cnt = N - lag;
        for (let i = 0; i < cnt; i++) {
          const dp = p[i + lag] - p[i];
          const dq = q[i + lag] - q[i];
          ms += dp * dp + dq * dq;
        }
        lags[lag - 1] = lag;
        D[lag - 1] = ms / cnt;
      }
      // Pearson correlation(lags, D)
      const ml = mean(lags), mD = mean(D);
      let num = 0, dl2 = 0, dD2 = 0;
      for (let i = 0; i < nCut; i++) {
        const a = lags[i] - ml, b = D[i] - mD;
        num += a * b; dl2 += a * a; dD2 += b * b;
      }
      const denom = Math.sqrt(dl2 * dD2);
      if (denom > 1e-15) {
        kcList.push(num / denom);
        pqStore.push([p, q]);
      }
    }

    if (!kcList.length) {
      return { K: 0, pSample: new Float64Array(N), qSample: new Float64Array(N), verdict: "Indeterminate" };
    }
    const sorted = kcList.slice().sort((a, b) => a - b);
    const kMed = percentile(sorted, 50);
    let bestIdx = 0, bestDiff = Infinity;
    for (let i = 0; i < kcList.length; i++) {
      const df = Math.abs(kcList[i] - kMed);
      if (df < bestDiff) { bestDiff = df; bestIdx = i; }
    }
    const verdict = kMed > 0.6 ? "Chaotic" : (kMed < 0.25 ? "Regular" : "Transitional");
    return { K: kMed, pSample: pqStore[bestIdx][0], qSample: pqStore[bestIdx][1], verdict };
  }

  function correlationDimension2D(x, v, theiler = 10, maxPoints = 700) {
    const step = Math.max(1, Math.floor(x.length / maxPoints));
    const px = [], pv = [];
    for (let i = 0; i < x.length; i += step) { px.push(x[i]); pv.push(v[i]); }
    const sx = std(px), sv = std(pv);
    if (sx < 1e-10 || sv < 1e-10) {
      return { d2Gp: 0, d2Takens: 0, radii: [], correlationSum: [] };
    }
    const mx = mean(px), mv = mean(pv);
    const N = px.length;
    for (let i = 0; i < N; i++) { px[i] = (px[i] - mx) / sx; pv[i] = (pv[i] - mv) / sv; }

    const dists = [];
    for (let i = 0; i < N; i++) {
      for (let j = i + theiler + 1; j < N; j++) {
        const d = Math.hypot(px[i] - px[j], pv[i] - pv[j]);
        if (d > 1e-12) dists.push(d);
      }
    }
    if (dists.length < 100) return { d2Gp: 0, d2Takens: 0, radii: [], correlationSum: [] };
    dists.sort((a, b) => a - b);

    const rLo = Math.max(percentile(dists, 0.5), 1e-6);
    const rHi = Math.max(percentile(dists, 15.0), rLo * 2);
    const radii = [], cSum = [], logR = [], logC = [];
    const M = dists.length;
    for (let k = 0; k < 20; k++) {
      const r = rLo * Math.pow(rHi / rLo, k / 19);
      // Binary search count < r
      let lo = 0, hi = M;
      while (lo < hi) {
        const mid = (lo + hi) >>> 1;
        if (dists[mid] < r) lo = mid + 1; else hi = mid;
      }
      const cVal = lo / M;
      if (cVal > 0) {
        radii.push(r); cSum.push(cVal);
        logR.push(Math.log(r)); logC.push(Math.log(cVal));
      }
    }
    const fit = polyfitLine(logR, logC);

    // Takens MLE
    const rMax = percentile(dists, 10.0);
    let logSum = 0, cnt = 0;
    for (let i = 0; i < M && dists[i] < rMax; i++) {
      logSum += Math.log(dists[i] / rMax);
      cnt++;
    }
    const dTakens = cnt > 10 ? -cnt / logSum : NaN;
    return { d2Gp: fit.slope, d2Takens: dTakens, radii, correlationSum: cSum };
  }

  /* =========================================================================
   * 4. BIFURCATION, CONTINUATION, BASINS, FTLE MAP, HELMHOLTZ ESCAPE
   * ========================================================================= */
  function fastBifurcationSweep(gMin, gMax, nGamma, delta, alpha, beta, omega, nTrans = 70, nKeep = 22) {
    const t0 = performance.now();
    const gammas = linspace(gMin, gMax, nGamma);
    const T = (2 * Math.PI) / omega;
    const stepsPerT = 50;
    const dt = T / stepsPerT;
    const cos0 = new Float64Array(stepsPerT);
    const cosH = new Float64Array(stepsPerT);
    const cos1 = new Float64Array(stepsPerT);
    for (let s = 0; s < stepsPerT; s++) {
      cos0[s] = Math.cos(omega * s * dt);
      cosH[s] = Math.cos(omega * (s + 0.5) * dt);
      cos1[s] = Math.cos(omega * (s + 1.0) * dt);
    }

    const gx = new Float64Array(nGamma * nKeep);
    const yx = new Float64Array(nGamma * nKeep);
    let firstChaos = null;
    let windowsCount = 0;

    for (let gi = 0; gi < nGamma; gi++) {
      const g = gammas[gi];
      let x = 0.5, v = 0.0;
      for (let p = 0; p < nTrans + nKeep; p++) {
        for (let s = 0; s < stepsPerT; s++) {
          const c0 = cos0[s], ch = cosH[s], c1 = cos1[s];
          const k1x = v, k1v = g * c0 - delta * v - alpha * x - beta * x * x * x;
          const x2 = x + 0.5 * dt * k1x, v2 = v + 0.5 * dt * k1v;
          const k2x = v2, k2v = g * ch - delta * v2 - alpha * x2 - beta * x2 * x2 * x2;
          const x3 = x + 0.5 * dt * k2x, v3 = v + 0.5 * dt * k2v;
          const k3x = v3, k3v = g * ch - delta * v3 - alpha * x3 - beta * x3 * x3 * x3;
          const x4 = x + dt * k3x, v4 = v + dt * k3v;
          const k4x = v4, k4v = g * c1 - delta * v4 - alpha * x4 - beta * x4 * x4 * x4;
          x += (dt / 6) * (k1x + 2 * k2x + 2 * k3x + k4x);
          v += (dt / 6) * (k1v + 2 * k2v + 2 * k3v + k4v);
        }
        if (p >= nTrans) {
          const idx = gi * nKeep + (p - nTrans);
          gx[idx] = g;
          yx[idx] = x;
        }
      }
      const uniq = [];
      for (let k = 0; k < nKeep; k++) {
        const val = yx[gi * nKeep + k];
        if (uniq.every((u) => Math.abs(val - u) > 1.5e-2)) uniq.push(val);
      }
      if (firstChaos === null && uniq.length >= Math.floor(nKeep / 2)) firstChaos = g;
      if (firstChaos !== null && g > firstChaos && uniq.length <= 6) windowsCount++;
    }

    return { gx, yx, firstChaoticGamma: firstChaos, periodicWindows: windowsCount, runtimeMs: performance.now() - t0 };
  }

  function fastContinuationSweep(gMin, gMax, nGamma, delta, alpha, beta, omega, nTrans = 45, nKeep = 16) {
    const t0 = performance.now();
    const gammas = linspace(gMin, gMax, nGamma);
    const T = (2 * Math.PI) / omega;
    const stepsPerT = 50;
    const dt = T / stepsPerT;
    const cos0 = new Float64Array(stepsPerT), cosH = new Float64Array(stepsPerT), cos1 = new Float64Array(stepsPerT);
    for (let s = 0; s < stepsPerT; s++) {
      cos0[s] = Math.cos(omega * s * dt);
      cosH[s] = Math.cos(omega * (s + 0.5) * dt);
      cos1[s] = Math.cos(omega * (s + 1.0) * dt);
    }

    function sweep(gArr) {
      let x = 0.5, v = 0;
      const gx = new Float64Array(gArr.length * nKeep);
      const yx = new Float64Array(gArr.length * nKeep);
      const means = new Float64Array(gArr.length);
      for (let gi = 0; gi < gArr.length; gi++) {
        const g = gArr[gi];
        let ms = 0;
        for (let p = 0; p < nTrans + nKeep; p++) {
          for (let s = 0; s < stepsPerT; s++) {
            const c0 = cos0[s], ch = cosH[s], c1 = cos1[s];
            const k1x = v, k1v = g * c0 - delta * v - alpha * x - beta * x * x * x;
            const x2 = x + 0.5 * dt * k1x, v2 = v + 0.5 * dt * k1v;
            const k2x = v2, k2v = g * ch - delta * v2 - alpha * x2 - beta * x2 * x2 * x2;
            const x3 = x + 0.5 * dt * k2x, v3 = v + 0.5 * dt * k2v;
            const k3x = v3, k3v = g * ch - delta * v3 - alpha * x3 - beta * x3 * x3 * x3;
            const x4 = x + dt * k3x, v4 = v + dt * k3v;
            const k4x = v4, k4v = g * c1 - delta * v4 - alpha * x4 - beta * x4 * x4 * x4;
            x += (dt / 6) * (k1x + 2 * k2x + 2 * k3x + k4x);
            v += (dt / 6) * (k1v + 2 * k2v + 2 * k3v + k4v);
          }
          if (p >= nTrans) {
            const idx = gi * nKeep + (p - nTrans);
            gx[idx] = g; yx[idx] = x; ms += x;
          }
        }
        means[gi] = ms / nKeep;
      }
      return { gx, yx, means };
    }

    const fwd = sweep(gammas);
    const revG = Float64Array.from(gammas).reverse();
    const bwd = sweep(revG);
    let maxHyst = 0;
    for (let i = 0; i < nGamma; i++) {
      const d = Math.abs(fwd.means[i] - bwd.means[nGamma - 1 - i]);
      if (d > maxHyst) maxHyst = d;
    }
    return { bwdGx: bwd.gx, bwdYx: bwd.yx, maxHysteresis: maxHyst, runtimeMs: performance.now() - t0 };
  }

  function computeBasinOfAttraction(delta, alpha, beta, gamma, omega, gridN = 40, xLim = 2.0, vLim = 2.0, tEnd = 30.0) {
    const t0 = performance.now();
    const xs = linspace(-xLim, xLim, gridN);
    const vs = linspace(-vLim, vLim, gridN);
    const dt = 0.05;
    const nSteps = Math.round(tEnd / dt);
    const cos0 = new Float64Array(nSteps), cosH = new Float64Array(nSteps), cos1 = new Float64Array(nSteps);
    for (let s = 0; s < nSteps; s++) {
      const ti = s * dt;
      cos0[s] = Math.cos(omega * ti);
      cosH[s] = Math.cos(omega * (ti + 0.5 * dt));
      cos1[s] = Math.cos(omega * (ti + dt));
    }

    const z = [];
    let leftCount = 0;
    for (let j = 0; j < gridN; j++) {
      const row = new Int8Array(gridN);
      for (let i = 0; i < gridN; i++) {
        let x = xs[i], v = vs[j];
        for (let s = 0; s < nSteps; s++) {
          const c0 = cos0[s], ch = cosH[s], c1 = cos1[s];
          const k1x = v, k1v = gamma * c0 - delta * v - alpha * x - beta * x * x * x;
          const x2 = x + 0.5 * dt * k1x, v2 = v + 0.5 * dt * k1v;
          const k2x = v2, k2v = gamma * ch - delta * v2 - alpha * x2 - beta * x2 * x2 * x2;
          const x3 = x + 0.5 * dt * k2x, v3 = v + 0.5 * dt * k2v;
          const k3x = v3, k3v = gamma * ch - delta * v3 - alpha * x3 - beta * x3 * x3 * x3;
          const x4 = x + dt * k3x, v4 = v + dt * k3v;
          const k4x = v4, k4v = gamma * c1 - delta * v4 - alpha * x4 - beta * x4 * x4 * x4;
          x += (dt / 6) * (k1x + 2 * k2x + 2 * k3x + k4x);
          v += (dt / 6) * (k1v + 2 * k2v + 2 * k3v + k4v);
        }
        if (x < 0) { row[i] = -1; leftCount++; } else row[i] = 1;
      }
      z.push(Array.from(row));
    }
    const tot = gridN * gridN;
    return {
      xAxis: Array.from(xs), vAxis: Array.from(vs), basinSign: z,
      leftFraction: leftCount / tot, rightFraction: (tot - leftCount) / tot,
      runtimeMs: performance.now() - t0
    };
  }

  function computeFtleChaosMap(delta, gMin = 0.20, gMax = 0.55, wMin = 0.90, wMax = 1.40, gridN = 14) {
    const t0 = performance.now();
    const gAxis = linspace(gMin, gMax, gridN);
    const wAxis = linspace(wMin, wMax, gridN);
    const dt = 0.04, burnSteps = 900, renormSteps = 50, nRenorm = 24, eps = 1e-6;
    const z = [];
    let chaoticCnt = 0;

    function stepPair(t, x, v, g, w) {
      const c0 = Math.cos(w * t), ch = Math.cos(w * (t + 0.5 * dt)), c1 = Math.cos(w * (t + dt));
      const k1x = v, k1v = g * c0 - delta * v + x - x * x * x;
      const x2 = x + 0.5 * dt * k1x, v2 = v + 0.5 * dt * k1v;
      const k2x = v2, k2v = g * ch - delta * v2 + x2 - x2 * x2 * x2;
      const x3 = x + 0.5 * dt * k2x, v3 = v + 0.5 * dt * k2v;
      const k3x = v3, k3v = g * ch - delta * v3 + x3 - x3 * x3 * x3;
      const x4 = x + dt * k3x, v4 = v + dt * k3v;
      const k4x = v4, k4v = g * c1 - delta * v4 + x4 - x4 * x4 * x4;
      return [
        x + (dt / 6) * (k1x + 2 * k2x + 2 * k3x + k4x),
        v + (dt / 6) * (k1v + 2 * k2v + 2 * k3v + k4v)
      ];
    }

    for (let j = 0; j < gridN; j++) {
      const w = wAxis[j];
      const row = [];
      for (let i = 0; i < gridN; i++) {
        const g = gAxis[i];
        let x = 0.1, v = 0, t = 0;
        for (let s = 0; s < burnSteps; s++) { [x, v] = stepPair(t, x, v, g, w); t += dt; }
        let dx = eps, dv = 0, acc = 0;
        for (let r = 0; r < nRenorm; r++) {
          let x2 = x + dx, v2 = v + dv;
          for (let s = 0; s < renormSteps; s++) {
            [x, v] = stepPair(t, x, v, g, w);
            [x2, v2] = stepPair(t, x2, v2, g, w);
            t += dt;
          }
          const ddx = x2 - x, ddv = v2 - v;
          const dist = Math.max(Math.hypot(ddx, ddv), 1e-300);
          acc += Math.log(dist / eps);
          dx = ddx * (eps / dist);
          dv = ddv * (eps / dist);
        }
        const ftle = acc / (nRenorm * renormSteps * dt);
        if (ftle > 0.02) chaoticCnt++;
        row.push(ftle);
      }
      z.push(row);
    }
    return {
      gammaAxis: Array.from(gAxis), omegaAxis: Array.from(wAxis), ftleGrid: z,
      chaoticFraction: chaoticCnt / (gridN * gridN), runtimeMs: performance.now() - t0
    };
  }

  function helmholtzEscapeEnsemble(beta = 0.10, F = 0.11, omega = 0.85, nEnsemble = 350, tEnd = 120, escapeX = 2.0, seed = 42) {
    const t0 = performance.now();
    const rng = mulberry32(seed);
    const dt = 0.05;
    const nSteps = Math.round(tEnd / dt);
    const nGrid = 241;
    const sampleEvery = Math.max(1, Math.floor(nSteps / (nGrid - 1)));
    const tGrid = [];
    for (let s = 0; s <= nSteps; s += sampleEvery) tGrid.push(s * dt);

    const aliveCounts = new Float64Array(tGrid.length);
    const escapeTimes = [];

    for (let e = 0; e < nEnsemble; e++) {
      let x = -0.4 + rng() * 1.1;
      let v = -0.4 + rng() * 0.8;
      let escaped = false;
      let gIdx = 0;
      for (let s = 0; s <= nSteps; s++) {
        if (s % sampleEvery === 0 && gIdx < tGrid.length) {
          if (!escaped) aliveCounts[gIdx]++;
          gIdx++;
        }
        if (s === nSteps) break;
        if (!escaped) {
          const ti = s * dt;
          const c0 = Math.cos(omega * ti), ch = Math.cos(omega * (ti + 0.5 * dt)), c1 = Math.cos(omega * (ti + dt));
          const k1x = v, k1v = F * c0 - beta * v - x + x * x;
          const x2 = x + 0.5 * dt * k1x, v2 = v + 0.5 * dt * k1v;
          const k2x = v2, k2v = F * ch - beta * v2 - x2 + x2 * x2;
          const x3 = x + 0.5 * dt * k2x, v3 = v + 0.5 * dt * k2v;
          const k3x = v3, k3v = F * ch - beta * v3 - x3 + x3 * x3;
          const x4 = x + dt * k3x, v4 = v + dt * k3v;
          const k4x = v4, k4v = F * c1 - beta * v4 - x4 + x4 * x4;
          x += (dt / 6) * (k1x + 2 * k2x + 2 * k3x + k4x);
          v += (dt / 6) * (k1v + 2 * k2v + 2 * k3v + k4v);
          if (x >= escapeX || !Number.isFinite(x)) {
            escaped = true;
            escapeTimes.push((s + 1) * dt);
          }
        }
      }
    }

    const survival = Array.from(aliveCounts, (c) => Math.max(c / nEnsemble, 1e-4));
    const vx = [], vy = [];
    for (let i = 0; i < tGrid.length; i++) {
      if (tGrid[i] > 5 && survival[i] > 0.05 && survival[i] < 0.85) {
        vx.push(tGrid[i]); vy.push(Math.log(survival[i]));
      }
    }
    const kappa = vx.length >= 5 ? -polyfitLine(vx, vy).slope : NaN;
    return {
      tGrid, survivalFraction: survival, escapeTimes,
      escapedPct: (100 * escapeTimes.length) / nEnsemble,
      meanEscapeTime: escapeTimes.length ? mean(escapeTimes) : NaN,
      escapeRateKappa: kappa,
      runtimeMs: performance.now() - t0
    };
  }

  /* =========================================================================
   * 5. SPECTRAL (FFT + PARSEVAL WELCH PSD) & SYSTEM ID (NLS, DELAY-DMD, SINDY)
   * ========================================================================= */
  function fftRadix2(re, im) {
    const N = re.length;
    for (let i = 1, j = 0; i < N; i++) {
      let bit = N >>> 1;
      for (; j & bit; bit >>>= 1) j ^= bit;
      j ^= bit;
      if (i < j) {
        let tmp = re[i]; re[i] = re[j]; re[j] = tmp;
        tmp = im[i]; im[i] = im[j]; im[j] = tmp;
      }
    }
    for (let len = 2; len <= N; len <<= 1) {
      const ang = (-2 * Math.PI) / len;
      const wlenRe = Math.cos(ang), wlenIm = Math.sin(ang);
      for (let i = 0; i < N; i += len) {
        let wRe = 1, wIm = 0;
        const half = len >>> 1;
        for (let j = 0; j < half; j++) {
          const uRe = re[i + j], uIm = im[i + j];
          const vRe = re[i + j + half] * wRe - im[i + j + half] * wIm;
          const vIm = re[i + j + half] * wIm + im[i + j + half] * wRe;
          re[i + j] = uRe + vRe; im[i + j] = uIm + vIm;
          re[i + j + half] = uRe - vRe; im[i + j + half] = uIm - vIm;
          const nRe = wRe * wlenRe - wIm * wlenIm;
          wIm = wRe * wlenIm + wIm * wlenRe;
          wRe = nRe;
        }
      }
    }
  }

  function computeSpectrum(t, signal) {
    const Nraw = signal.length;
    const dt = (t[Nraw - 1] - t[0]) / (Nraw - 1);
    const fs = 1 / dt;
    const m = mean(signal);
    const y0 = new Float64Array(Nraw);
    let varTime = 0;
    for (let i = 0; i < Nraw; i++) { y0[i] = signal[i] - m; varTime += y0[i] * y0[i]; }
    varTime /= Nraw;

    // Largest power of 2 <= Nraw for exact coherent-gain Hann FFT
    let N = 1;
    while ((N << 1) <= Nraw) N <<= 1;
    const re = new Float64Array(N), im = new Float64Array(N);
    let cg = 0;
    for (let i = 0; i < N; i++) {
      const w = 0.5 * (1 - Math.cos((2 * Math.PI * i) / N));
      re[i] = y0[i] * w;
      cg += w;
    }
    cg /= N;
    fftRadix2(re, im);
    const half = (N >>> 1) + 1;
    const freqsFft = new Float64Array(half), amp = new Float64Array(half);
    let domIdx = 1, maxAmp = -1;
    for (let i = 0; i < half; i++) {
      freqsFft[i] = (i * fs) / N;
      amp[i] = (2 / (N * cg)) * Math.hypot(re[i], im[i]);
      if (i === 0) amp[i] *= 0.5;
      if (i >= 1 && amp[i] > maxAmp) { maxAmp = amp[i]; domIdx = i; }
    }

    // Welch PSD (50% overlap Hann segments)
    let nperseg = 1;
    const targetSeg = Math.min(1024, Math.max(64, Math.floor(Nraw / 4)));
    while ((nperseg << 1) <= targetSeg) nperseg <<= 1;
    const hop = nperseg >>> 1;
    const win = new Float64Array(nperseg);
    let winEnergy = 0;
    for (let i = 0; i < nperseg; i++) {
      win[i] = 0.5 * (1 - Math.cos((2 * Math.PI * i) / nperseg));
      winEnergy += win[i] * win[i];
    }
    const pHalf = (nperseg >>> 1) + 1;
    const psd = new Float64Array(pHalf);
    const freqsPsd = new Float64Array(pHalf);
    for (let i = 0; i < pHalf; i++) freqsPsd[i] = (i * fs) / nperseg;

    let nSegs = 0;
    for (let start = 0; start + nperseg <= Nraw; start += hop) {
      const sre = new Float64Array(nperseg), sim = new Float64Array(nperseg);
      let sm = 0;
      for (let i = 0; i < nperseg; i++) sm += y0[start + i];
      sm /= nperseg;
      for (let i = 0; i < nperseg; i++) sre[i] = (y0[start + i] - sm) * win[i];
      fftRadix2(sre, sim);
      for (let i = 0; i < pHalf; i++) {
        const mag2 = sre[i] * sre[i] + sim[i] * sim[i];
        const scale = (i === 0 || i === pHalf - 1) ? 1 : 2;
        psd[i] += (scale * mag2) / (fs * winEnergy);
      }
      nSegs++;
    }
    for (let i = 0; i < pHalf; i++) psd[i] /= Math.max(1, nSegs);

    let varPsd = 0;
    const df = fs / nperseg;
    for (let i = 0; i < pHalf - 1; i++) varPsd += 0.5 * (psd[i] + psd[i + 1]) * df;
    const parsevalRelError = Math.abs(varTime - varPsd) / Math.max(varTime, 1e-15);

    return {
      freqsFft, amplitude: amp, freqsPsd, psd,
      dominantFreqHz: freqsFft[domIdx], varTime, varPsd, parsevalRelError
    };
  }

  function estimateLinearParameters(t, xObs, mFixed = 1.0) {
    const N = t.length;
    const dt = (t[N - 1] - t[0]) / (N - 1);
    const v0g = (xObs[1] - xObs[0]) / dt;
    let p = [0.4, 3.5, xObs[0], v0g];
    const evalModel = (params) => linearAnalytical(t, mFixed, Math.max(0, params[0]), Math.max(1e-3, params[1]), params[2], params[3], 0, 1).x;

    let lam = 1e-2;
    let xFit = evalModel(p);
    let r = new Float64Array(N);
    let cost = 0;
    for (let i = 0; i < N; i++) { r[i] = xFit[i] - xObs[i]; cost += r[i] * r[i]; }

    const eps = 1e-5;
    let JTJ = Array.from({ length: 4 }, () => new Float64Array(4));

    for (let iter = 0; iter < 35; iter++) {
      const J = Array.from({ length: 4 }, () => new Float64Array(N));
      for (let j = 0; j < 4; j++) {
        const p2 = p.slice();
        p2[j] += eps;
        const f2 = evalModel(p2);
        for (let i = 0; i < N; i++) J[j][i] = (f2[i] - xFit[i]) / eps;
      }
      JTJ = Array.from({ length: 4 }, () => new Float64Array(4));
      const g = new Float64Array(4);
      for (let a = 0; a < 4; a++) {
        for (let i = 0; i < N; i++) g[a] += J[a][i] * r[i];
        for (let b = a; b < 4; b++) {
          let s = 0;
          for (let i = 0; i < N; i++) s += J[a][i] * J[b][i];
          JTJ[a][b] = s; JTJ[b][a] = s;
        }
      }
      const A = JTJ.map((row, a) => {
        const copy = Float64Array.from(row);
        copy[a] += lam * Math.max(copy[a], 1e-6);
        return copy;
      });
      const negG = g.map((v) => -v);
      const step = solveLinearSystem(A, negG);
      const pCand = [
        Math.max(0, p[0] + step[0]),
        Math.max(1e-3, p[1] + step[1]),
        p[2] + step[2],
        p[3] + step[3]
      ];
      const fCand = evalModel(pCand);
      let cCand = 0;
      const rCand = new Float64Array(N);
      for (let i = 0; i < N; i++) { rCand[i] = fCand[i] - xObs[i]; cCand += rCand[i] * rCand[i]; }
      if (cCand < cost) {
        const rel = Math.abs(cost - cCand) / Math.max(cost, 1e-15);
        p = pCand; xFit = fCand; r = rCand; cost = cCand;
        lam = Math.max(lam * 0.3, 1e-8);
        if (rel < 1e-10) break;
      } else {
        lam *= 5.0;
      }
    }

    const s2 = cost / Math.max(1, N - 4);
    const cov = invertSmallMatrix(JTJ);
    const ci95c = 1.96 * Math.sqrt(Math.max(0, s2 * cov[0][0]));
    const ci95k = 1.96 * Math.sqrt(Math.max(0, s2 * cov[1][1]));
    const mObs = mean(xObs);
    let ssTot = 0;
    for (let i = 0; i < N; i++) ssTot += (xObs[i] - mObs) ** 2;
    const r2 = 1 - cost / Math.max(ssTot, 1e-15);

    return { c: p[0], k: p[1], x0: p[2], v0: p[3], ci95C: ci95c, ci95K: ci95k, r2, xFit };
  }

  // Exact rank-2 Delay-Coordinate DMD via Hankel covariance eigen-projection
  function delayDMD(t, x, delayRows = 20) {
    const N = x.length;
    const dt = (t[N - 1] - t[0]) / (N - 1);
    const L = Math.min(Math.max(4, delayRows), Math.floor(N / 3));
    const M = N - L;
    const K = M - 1;
    // Build X1 (L x K) and X2 (L x K)
    const X1 = Array.from({ length: L }, (_, i) => x.subarray(i, i + K));
    const X2 = Array.from({ length: L }, (_, i) => x.subarray(i + 1, i + 1 + K));

    // Covariance C = X1 X1^T (L x L symmetric) -> top 2 eigenvectors via power iteration with deflation
    const C = Array.from({ length: L }, () => new Float64Array(L));
    for (let i = 0; i < L; i++) {
      for (let j = i; j < L; j++) {
        let s = 0;
        for (let k = 0; k < K; k++) s += X1[i][k] * X1[j][k];
        C[i][j] = s; C[j][i] = s;
      }
    }
    function topEigen(mat, orthoVec = null) {
      let v = new Float64Array(L);
      for (let i = 0; i < L; i++) v[i] = Math.sin(i + 1.3);
      if (orthoVec) {
        let dot = 0; for (let i = 0; i < L; i++) dot += v[i] * orthoVec[i];
        for (let i = 0; i < L; i++) v[i] -= dot * orthoVec[i];
      }
      let norm = Math.hypot(...v);
      for (let i = 0; i < L; i++) v[i] /= norm;
      let val = 0;
      for (let it = 0; it < 60; it++) {
        const w = new Float64Array(L);
        for (let i = 0; i < L; i++) {
          let s = 0; for (let j = 0; j < L; j++) s += mat[i][j] * v[j];
          w[i] = s;
        }
        if (orthoVec) {
          let dot = 0; for (let i = 0; i < L; i++) dot += w[i] * orthoVec[i];
          for (let i = 0; i < L; i++) w[i] -= dot * orthoVec[i];
        }
        norm = Math.max(Math.hypot(...w), 1e-15);
        val = 0;
        for (let i = 0; i < L; i++) { val += v[i] * w[i]; v[i] = w[i] / norm; }
      }
      return { vec: v, sigma: Math.sqrt(Math.max(val, 1e-15)) };
    }

    const e1 = topEigen(C);
    const e2 = topEigen(C, e1.vec);
    const U = [e1.vec, e2.vec];
    const S = [e1.sigma, e2.sigma];

    // V_r^T = S^{-1} U^T X1 (2 x K)
    const Vt = [new Float64Array(K), new Float64Array(K)];
    for (let r = 0; r < 2; r++) {
      for (let k = 0; k < K; k++) {
        let s = 0; for (let i = 0; i < L; i++) s += U[r][i] * X1[i][k];
        Vt[r][k] = s / S[r];
      }
    }
    // A_tilde = U^T X2 V_r S^{-1} (2 x 2)
    const UTX2 = [new Float64Array(K), new Float64Array(K)];
    for (let r = 0; r < 2; r++) {
      for (let k = 0; k < K; k++) {
        let s = 0; for (let i = 0; i < L; i++) s += U[r][i] * X2[i][k];
        UTX2[r][k] = s;
      }
    }
    const At = [[0, 0], [0, 0]];
    for (let r = 0; r < 2; r++) {
      for (let c = 0; c < 2; c++) {
        let s = 0; for (let k = 0; k < K; k++) s += UTX2[r][k] * Vt[c][k];
        At[r][c] = s / S[c];
      }
    }
    // Eigenvalues of 2x2 At -> continuous eigenvalues log(mu)/dt
    const tr = At[0][0] + At[1][1];
    const det = At[0][0] * At[1][1] - At[0][1] * At[1][0];
    const disc = tr * tr - 4 * det;
    let eigRe = 0, eigIm = 0;
    if (disc < 0) {
      const muRe = 0.5 * tr, muIm = 0.5 * Math.sqrt(-disc);
      const rMag = Math.hypot(muRe, muIm);
      const theta = Math.atan2(muIm, muRe);
      eigRe = Math.log(Math.max(rMag, 1e-15)) / dt;
      eigIm = theta / dt;
    } else {
      const mu1 = 0.5 * (tr + Math.sqrt(disc));
      eigRe = Math.log(Math.max(Math.abs(mu1), 1e-15)) / dt;
      eigIm = 0;
    }

    // Reconstruct x(t) via 2-step linear rollout in reduced space z_{k+1} = At z_k
    const tRecon = t.subarray(0, M);
    const xRecon = new Float64Array(M);
    let z0 = 0, z1 = 0;
    for (let i = 0; i < L; i++) { z0 += U[0][i] * x[i]; z1 += U[1][i] * x[i]; }
    for (let k = 0; k < M; k++) {
      xRecon[k] = U[0][0] * z0 + U[1][0] * z1;
      const nz0 = At[0][0] * z0 + At[0][1] * z1;
      const nz1 = At[1][0] * z0 + At[1][1] * z1;
      z0 = nz0; z1 = nz1;
    }
    return { eigRe, eigIm, tRecon, xRecon };
  }

  function savgolCoeffs(windowLen, polyOrder, deriv) {
    const half = (windowLen - 1) >>> 1;
    const p = polyOrder + 1;
    // Normal equations (V^T V) c = e_deriv
    const VTV = Array.from({ length: p }, () => new Float64Array(p));
    for (let k = -half; k <= half; k++) {
      for (let i = 0; i < p; i++) {
        for (let j = 0; j < p; j++) VTV[i][j] += Math.pow(k, i + j);
      }
    }
    const rhs = new Float64Array(p);
    let fact = 1;
    for (let f = 2; f <= deriv; f++) fact *= f;
    rhs[deriv] = fact;
    const a = solveLinearSystem(VTV, rhs);
    const coeffs = new Float64Array(windowLen);
    for (let idx = 0; idx < windowLen; idx++) {
      const k = idx - half;
      let s = 0;
      for (let j = 0; j < p; j++) s += a[j] * Math.pow(k, j);
      coeffs[idx] = s;
    }
    return coeffs;
  }

  function discoverSindyModel(t, xObs, omegaDrive = 1.2, threshold = 0.08, savgolWindow = 31) {
    const N = xObs.length;
    const dt = (t[N - 1] - t[0]) / (N - 1);
    let win = Math.max(7, Math.min(savgolWindow, Math.floor(N / 3) - 1));
    if (win % 2 === 0) win += 1;
    const half = (win - 1) >>> 1;

    const c0 = savgolCoeffs(win, 3, 0);
    const c1 = savgolCoeffs(win, 3, 1);
    const c2 = savgolCoeffs(win, 3, 2);

    const start = win, end = N - win, M = end - start;
    const xt = new Float64Array(M), vt = new Float64Array(M), at = new Float64Array(M), tt = new Float64Array(M);
    for (let i = 0; i < M; i++) {
      const center = start + i;
      let s0 = 0, s1 = 0, s2 = 0;
      for (let k = -half; k <= half; k++) {
        const xv = xObs[center + k];
        s0 += c0[k + half] * xv;
        s1 += c1[k + half] * xv;
        s2 += c2[k + half] * xv;
      }
      xt[i] = s0; vt[i] = s1 / dt; at[i] = s2 / (dt * dt); tt[i] = t[center];
    }

    const names = ["1", "x", "v", "x^2", "x*v", "v^2", "x^3", "x^2*v", "v^3"];
    const cols = [
      new Float64Array(M).fill(1),
      xt,
      vt,
      xt.map((u) => u * u),
      xt.map((u, i) => u * vt[i]),
      vt.map((u) => u * u),
      xt.map((u) => u * u * u),
      xt.map((u, i) => u * u * vt[i]),
      vt.map((u) => u * u * u)
    ];
    if (omegaDrive && omegaDrive > 0) {
      names.push("cos(wt)", "sin(wt)");
      cols.push(tt.map((ti) => Math.cos(omegaDrive * ti)), tt.map((ti) => Math.sin(omegaDrive * ti)));
    }

    const P = cols.length;
    const norms = new Float64Array(P);
    const colsN = cols.map((col, j) => {
      let s = 0; for (let i = 0; i < M; i++) s += col[i] * col[i];
      norms[j] = Math.max(Math.sqrt(s), 1e-12);
      const out = new Float64Array(M);
      for (let i = 0; i < M; i++) out[i] = col[i] / norms[j];
      return out;
    });

    function lstsqSubset(activeIdx) {
      const k = activeIdx.length;
      const A = Array.from({ length: k }, () => new Float64Array(k));
      const b = new Float64Array(k);
      for (let r = 0; r < k; r++) {
        const cr = colsN[activeIdx[r]];
        let br = 0; for (let i = 0; i < M; i++) br += cr[i] * at[i];
        b[r] = br;
        for (let c = r; c < k; c++) {
          const cc = colsN[activeIdx[c]];
          let s = 0; for (let i = 0; i < M; i++) s += cr[i] * cc[i];
          A[r][c] = s; A[c][r] = s;
        }
      }
      const solN = solveLinearSystem(A, b);
      const xi = new Float64Array(P);
      for (let r = 0; r < k; r++) xi[activeIdx[r]] = solN[r] / norms[activeIdx[r]];
      return xi;
    }

    let active = Array.from({ length: P }, (_, i) => i);
    let xi = lstsqSubset(active);
    for (let it = 0; it < 10; it++) {
      active = [];
      for (let j = 0; j < P; j++) if (Math.abs(xi[j]) >= threshold) active.push(j);
      if (!active.length) { xi.fill(0); break; }
      xi = lstsqSubset(active);
    }

    const ma = mean(at);
    let ssRes = 0, ssTot = 0;
    for (let i = 0; i < M; i++) {
      let pred = 0;
      for (let j = 0; j < P; j++) if (xi[j] !== 0) pred += cols[j][i] * xi[j];
      ssRes += (at[i] - pred) ** 2;
      ssTot += (at[i] - ma) ** 2;
    }
    const r2 = 1 - ssRes / Math.max(ssTot, 1e-15);
    const terms = {};
    const parts = [];
    for (let j = 0; j < P; j++) {
      if (Math.abs(xi[j]) > 0) {
        terms[names[j]] = xi[j];
        parts.push(`${xi[j] >= 0 ? "+" : ""}${xi[j].toFixed(4)}*${names[j]}`);
      }
    }
    return { terms, equation: "x'' = " + (parts.length ? parts.join(" ") : "0"), r2 };
  }

  function rk4ConvergenceBenchmark(dts = [0.1, 0.05, 0.025, 0.0125], tEnd = 10.0, omega0 = 2.0) {
    const exact = Math.cos(omega0 * tEnd);
    const w2 = omega0 * omega0;
    const errors = dts.map((dt) => {
      const nSteps = Math.round(tEnd / dt);
      const h = tEnd / nSteps;
      let x = 1, v = 0;
      for (let i = 0; i < nSteps; i++) {
        const k1x = v, k1v = -w2 * x;
        const k2x = v + 0.5 * h * k1v, k2v = -w2 * (x + 0.5 * h * k1x);
        const k3x = v + 0.5 * h * k2v, k3v = -w2 * (x + 0.5 * h * k2x);
        const k4x = v + h * k3v, k4v = -w2 * (x + h * k3x);
        x += (h / 6) * (k1x + 2 * k2x + 2 * k3x + k4x);
        v += (h / 6) * (k1v + 2 * k2v + 2 * k3v + k4v);
      }
      return Math.abs(x - exact);
    });
    const orders = [];
    for (let i = 0; i < dts.length - 1; i++) {
      orders.push(Math.log(errors[i] / errors[i + 1]) / Math.log(dts[i] / dts[i + 1]));
    }
    return { dts, errors, observedOrders: orders };
  }

  global.DOLabPhysics = {
    mulberry32, randn, linspace,
    linearAnalytical, solveLinearExactEnergy, computeFrequencyResponse,
    solveCoupled2DOF, duffingEquilibria, solveDuffing, duffingSaddleManifolds,
    solveVdP, lyapunovSpectrumDuffing, sampleStroboscopicDuffing,
    zeroOneChaosTest, correlationDimension2D,
    fastBifurcationSweep, fastContinuationSweep, computeBasinOfAttraction,
    computeFtleChaosMap, helmholtzEscapeEnsemble,
    computeSpectrum, estimateLinearParameters, delayDMD, discoverSindyModel,
    rk4ConvergenceBenchmark
  };
})(window);
