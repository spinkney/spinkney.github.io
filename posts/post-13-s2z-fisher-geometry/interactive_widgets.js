// Interactive Canvas Figures for Sum-to-Zero Fisher Geometry Post
// Visual specification matches R/theme_blog.R and my-light.theme from spinkney.github.io
(function () {
  "use strict";

  const PAL = {
    background: "#f0f2f5",
    codeBg: "#fafbfc",
    text: "#24292e",
    textLight: "#6a737d",
    teal: "#0d7d6c",
    blue: "#0366d6",
    purple: "#6f42c1",
    gold: "#b08800",
    red: "#cb2431",
    navy: "#032f62",
    grid: "#e1e4e8"
  };

  const FONT_SANS = '"Atkinson Hyperlegible", -apple-system, BlinkMacSystemFont, sans-serif';

  // ---------- Linear Algebra Utilities ----------
  function zeros(r, c) {
    const M = new Array(r);
    for (let i = 0; i < r; i++) M[i] = new Float64Array(c);
    return M;
  }

  function eye(n, scale = 1.0) {
    const M = zeros(n, n);
    for (let i = 0; i < n; i++) M[i][i] = scale;
    return M;
  }

  function transpose(A) {
    const r = A.length, c = A[0].length;
    const T = zeros(c, r);
    for (let i = 0; i < r; i++) {
      for (let j = 0; j < c; j++) T[j][i] = A[i][j];
    }
    return T;
  }

  function matMul(A, B) {
    const r = A.length, k = A[0].length, c = B[0].length;
    const C = zeros(r, c);
    for (let i = 0; i < r; i++) {
      for (let p = 0; p < k; p++) {
        const aip = A[i][p];
        if (aip === 0) continue;
        for (let j = 0; j < c; j++) C[i][j] += aip * B[p][j];
      }
    }
    return C;
  }

  function matAdd(A, B, alpha = 1.0, beta = 1.0) {
    const r = A.length, c = A[0].length;
    const C = zeros(r, c);
    for (let i = 0; i < r; i++) {
      for (let j = 0; j < c; j++) C[i][j] = alpha * A[i][j] + beta * B[i][j];
    }
    return C;
  }

  function helmertBasis(J) {
    const H = zeros(J, J - 1);
    for (let k = 1; k <= J - 1; k++) {
      const s = 1.0 / Math.sqrt(k * (k + 1));
      for (let i = 0; i < k; i++) H[i][k - 1] = s;
      H[k][k - 1] = -k * s;
    }
    return H;
  }

  function invertSPD(A) {
    const n = A.length;
    const M = zeros(n, 2 * n);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) M[i][j] = A[i][j];
      M[i][n + i] = 1.0;
    }
    for (let col = 0; col < n; col++) {
      let piv = col;
      let maxAbs = Math.abs(M[col][col]);
      for (let r = col + 1; r < n; r++) {
        if (Math.abs(M[r][col]) > maxAbs) {
          maxAbs = Math.abs(M[r][col]);
          piv = r;
        }
      }
      if (piv !== col) {
        const tmp = M[col]; M[col] = M[piv]; M[piv] = tmp;
      }
      const diag = Math.abs(M[col][col]) < 1e-14 ? 1e-14 : M[col][col];
      for (let j = col; j < 2 * n; j++) M[col][j] /= diag;
      for (let r = 0; r < n; r++) {
        if (r === col) continue;
        const f = M[r][col];
        if (f === 0) continue;
        for (let j = col; j < 2 * n; j++) M[r][j] -= f * M[col][j];
      }
    }
    const Inv = zeros(n, n);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) Inv[i][j] = 0.5 * (M[i][n + j] + M[j][n + i]);
    }
    return Inv;
  }

  function symEigenvalues(A) {
    const n = A.length;
    const M = zeros(n, n);
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) M[i][j] = 0.5 * (A[i][j] + A[j][i]);
    }
    for (let iter = 0; iter < 60 * n; iter++) {
      let p = 0, q = 1, maxOff = 0;
      for (let i = 0; i < n; i++) {
        for (let j = i + 1; j < n; j++) {
          const v = Math.abs(M[i][j]);
          if (v > maxOff) { maxOff = v; p = i; q = j; }
        }
      }
      if (maxOff < 1e-12) break;
      const app = M[p][p], aqq = M[q][q], apq = M[p][q];
      const tau = (aqq - app) / (2.0 * apq);
      const t = tau >= 0 ? 1.0 / (tau + Math.sqrt(1 + tau * tau)) : -1.0 / (-tau + Math.sqrt(1 + tau * tau));
      const c = 1.0 / Math.sqrt(1 + t * t);
      const s = t * c;
      M[p][p] = app - t * apq;
      M[q][q] = aqq + t * apq;
      M[p][q] = 0.0;
      M[q][p] = 0.0;
      for (let r = 0; r < n; r++) {
        if (r === p || r === q) continue;
        const mrp = M[r][p], mrq = M[r][q];
        M[r][p] = M[p][r] = c * mrp - s * mrq;
        M[r][q] = M[q][r] = s * mrp + c * mrq;
      }
    }
    const ev = new Array(n);
    for (let i = 0; i < n; i++) ev[i] = M[i][i];
    ev.sort((a, b) => b - a);
    return ev;
  }

  function cov2cor(S) {
    const n = S.length;
    const R = zeros(n, n);
    const invSd = new Float64Array(n);
    for (let i = 0; i < n; i++) invSd[i] = 1.0 / Math.sqrt(Math.max(S[i][i], 1e-30));
    for (let i = 0; i < n; i++) {
      for (let j = 0; j < n; j++) {
        R[i][j] = i === j ? 1.0 : Math.max(-1, Math.min(1, S[i][j] * invSd[i] * invSd[j]));
      }
    }
    return R;
  }

  function precisionMetrics(G) {
    const n = G.length;
    const S = invertSPD(G);
    const R = cov2cor(S);
    let maxCorr = 0, sumSq = 0, cnt = 0;
    for (let i = 0; i < n; i++) {
      for (let j = i + 1; j < n; j++) {
        const a = Math.abs(R[i][j]);
        if (a > maxCorr) maxCorr = a;
        sumSq += a * a;
        cnt++;
      }
    }
    const evG = symEigenvalues(G);
    const evR = symEigenvalues(R);
    let logDetR = 0;
    for (let i = 0; i < n; i++) logDetR += Math.log(Math.max(evR[i], 1e-16));
    const mi = Math.max(0, -0.5 * logDetR);
    const cond = evG[0] / Math.max(evG[n - 1], 1e-15);
    return { R, S, maxCorr, rmsCorr: cnt ? Math.sqrt(sumSq / cnt) : 0, mi, cond, evG };
  }

  function setupCanvas(canvas, cssHeight) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2.5);
    const rect = canvas.getBoundingClientRect();
    const w = Math.max(240, Math.floor(rect.width || 420));
    const h = cssHeight;
    if (canvas.width !== Math.floor(w * dpr) || canvas.height !== Math.floor(h * dpr)) {
      canvas.width = Math.floor(w * dpr);
      canvas.height = Math.floor(h * dpr);
      canvas.style.height = h + "px";
    }
    const ctx = canvas.getContext("2d");
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = PAL.background;
    ctx.fillRect(0, 0, w, h);
    return { ctx, w, h };
  }

  // Draws left and bottom axis lines + ticks matching R/theme_blog.R
  function drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, xlab, ylab, hTotal) {
    ctx.strokeStyle = PAL.textLight;
    ctx.lineWidth = 0.85;
    ctx.beginPath();
    ctx.moveTo(padL, padT);
    ctx.lineTo(padL, padT + ph);
    ctx.lineTo(padL + pw, padT + ph);
    ctx.stroke();

    ctx.font = `11px ${FONT_SANS}`;
    ctx.fillStyle = PAL.textLight;

    if (xTicks) {
      ctx.textAlign = "center";
      xTicks.forEach(tk => {
        ctx.beginPath();
        ctx.moveTo(tk.px, padT + ph);
        ctx.lineTo(tk.px, padT + ph + 4);
        ctx.stroke();
        ctx.fillText(tk.label, tk.px, padT + ph + 15);
      });
    }
    if (yTicks) {
      ctx.textAlign = "right";
      yTicks.forEach(tk => {
        ctx.beginPath();
        ctx.moveTo(padL - 4, tk.py);
        ctx.lineTo(padL, tk.py);
        ctx.stroke();
        ctx.fillText(tk.label, padL - 6, tk.py + 3.5);
      });
    }

    ctx.fillStyle = PAL.text;
    ctx.font = `700 12px ${FONT_SANS}`;
    if (xlab) {
      ctx.textAlign = "center";
      ctx.fillText(xlab, padL + pw / 2, hTotal - 5);
    }
    if (ylab) {
      ctx.save();
      ctx.translate(13, padT + ph / 2);
      ctx.rotate(-Math.PI / 2);
      ctx.textAlign = "center";
      ctx.fillText(ylab, 0, 0);
      ctx.restore();
    }
  }

  function divergingColor(val) {
    // -1 -> red (#cb2431), 0 -> #fafbfc (my-light.theme neutral), +1 -> teal (#0d7d6c)
    const v = Math.max(-1, Math.min(1, val));
    if (v >= 0) {
      const t = v;
      const r = Math.round(250 + t * (13 - 250));
      const g = Math.round(251 + t * (125 - 251));
      const b = Math.round(252 + t * (108 - 252));
      return `rgb(${r},${g},${b})`;
    } else {
      const t = -v;
      const r = Math.round(250 + t * (203 - 250));
      const g = Math.round(251 + t * (36 - 251));
      const b = Math.round(252 + t * (49 - 252));
      return `rgb(${r},${g},${b})`;
    }
  }

  function fmtNum(x, d = 3) {
    if (!isFinite(x)) return "—";
    const ax = Math.abs(x);
    if (ax === 0) return "0.000";
    if (ax < 1e-4 || ax >= 1e5) return x.toExponential(2);
    return x.toFixed(d);
  }

  // ---------- Eight Schools Exact Fisher Builder ----------
  const H8 = helmertBasis(8);
  const H8T = transpose(H8);

  function eightSchoolsMatrices(model, tau, sigmaVec, sMu) {
    const J = 8;
    const w = sigmaVec.map(s => 1.0 / (s * s));
    let wSum = 0;
    for (let i = 0; i < J; i++) wSum += w[i];
    const W = zeros(J, J);
    for (let i = 0; i < J; i++) W[i][i] = w[i];
    const V = sMu * sMu + (tau * tau) / J;
    const h0 = (100 * tau * tau) / Math.pow(25 + tau * tau, 2);
    const s2zEta = (2 * Math.pow(tau, 4)) / Math.pow(J * sMu * sMu + tau * tau, 2);
    const invTau2 = 1.0 / (tau * tau);

    let G, Ilik, labels;
    if (model === "centered_conv") {
      labels = ["log τ", "μ", "q₁", "q₂", "q₃", "q₄", "q₅", "q₆", "q₇", "q₈"];
      G = zeros(10, 10); Ilik = zeros(10, 10);
      G[0][0] = h0 + 2 * J;
      G[1][1] = 1.0 / (sMu * sMu) + J * invTau2;
      for (let j = 0; j < J; j++) {
        G[1][2 + j] = -invTau2; G[2 + j][1] = -invTau2;
        G[2 + j][2 + j] = w[j] + invTau2;
        Ilik[2 + j][2 + j] = w[j];
      }
    } else if (model === "centered_s2z") {
      labels = ["log τ", "q₁", "q₂", "q₃", "q₄", "q₅", "q₆", "q₇", "q₈"];
      G = zeros(9, 9); Ilik = zeros(9, 9);
      G[0][0] = h0 + 2 * (J - 1) + s2zEta;
      const off = -invTau2 / J + 1.0 / (J * J * V);
      for (let i = 0; i < J; i++) {
        Ilik[1 + i][1 + i] = w[i];
        for (let j = 0; j < J; j++) {
          G[1 + i][1 + j] = (i === j ? w[i] + invTau2 : 0) + off;
        }
      }
    } else if (model === "scaled_conv") {
      labels = ["log τ", "μ", "r₁", "r₂", "r₃", "r₄", "r₅", "r₆", "r₇", "r₈"];
      G = zeros(10, 10); Ilik = zeros(10, 10);
      G[0][0] = h0 + 2 * J;
      G[1][1] = 1.0 / (sMu * sMu) + wSum;
      Ilik[1][1] = wSum;
      for (let j = 0; j < J; j++) {
        G[1][2 + j] = w[j]; G[2 + j][1] = w[j];
        Ilik[1][2 + j] = w[j]; Ilik[2 + j][1] = w[j];
        G[2 + j][2 + j] = w[j] + invTau2;
        Ilik[2 + j][2 + j] = w[j];
      }
    } else if (model === "scaled_s2z") {
      labels = ["log τ", "θ", "h₁", "h₂", "h₃", "h₄", "h₅", "h₆", "h₇"];
      G = zeros(9, 9); Ilik = zeros(9, 9);
      G[0][0] = h0 + 2 * (J - 1) + s2zEta;
      G[1][1] = 1.0 / V + wSum;
      Ilik[1][1] = wSum;
      const HWH = matMul(H8T, matMul(W, H8));
      for (let k = 0; k < J - 1; k++) {
        let wk = 0;
        for (let i = 0; i < J; i++) wk += w[i] * H8[i][k];
        G[1][2 + k] = wk; G[2 + k][1] = wk;
        Ilik[1][2 + k] = wk; Ilik[2 + k][1] = wk;
        for (let l = 0; l < J - 1; l++) {
          Ilik[2 + k][2 + l] = HWH[k][l];
          G[2 + k][2 + l] = HWH[k][l] + (k === l ? invTau2 : 0);
        }
      }
    } else if (model === "non_centered_conv") {
      labels = ["log τ", "μ", "z₁", "z₂", "z₃", "z₄", "z₅", "z₆", "z₇", "z₈"];
      G = zeros(10, 10); Ilik = zeros(10, 10);
      G[0][0] = h0 + tau * tau * wSum;
      Ilik[0][0] = tau * tau * wSum;
      G[1][1] = 1.0 / (sMu * sMu) + wSum;
      Ilik[1][1] = wSum;
      for (let j = 0; j < J; j++) {
        G[1][2 + j] = tau * w[j]; G[2 + j][1] = tau * w[j];
        Ilik[1][2 + j] = tau * w[j]; Ilik[2 + j][1] = tau * w[j];
        G[2 + j][2 + j] = 1.0 + tau * tau * w[j];
        Ilik[2 + j][2 + j] = tau * tau * w[j];
      }
    } else if (model === "non_centered_s2z") {
      labels = ["log τ", "θ", "z₁", "z₂", "z₃", "z₄", "z₅", "z₆", "z₇"];
      G = zeros(9, 9); Ilik = zeros(9, 9);
      G[0][0] = h0 + ((J - 1) / J) * tau * tau * wSum + s2zEta;
      Ilik[0][0] = ((J - 1) / J) * tau * tau * wSum;
      G[1][1] = 1.0 / V + wSum;
      Ilik[1][1] = wSum;
      const HWH = matMul(H8T, matMul(W, H8));
      for (let k = 0; k < J - 1; k++) {
        let wk = 0;
        for (let i = 0; i < J; i++) wk += tau * w[i] * H8[i][k];
        G[1][2 + k] = wk; G[2 + k][1] = wk;
        Ilik[1][2 + k] = wk; Ilik[2 + k][1] = wk;
        for (let l = 0; l < J - 1; l++) {
          Ilik[2 + k][2 + l] = tau * tau * HWH[k][l];
          G[2 + k][2 + l] = (k === l ? 1.0 : 0) + tau * tau * HWH[k][l];
        }
      }
    }
    const Gloc = zeros(G.length - 1, G.length - 1);
    for (let i = 1; i < G.length; i++) {
      for (let j = 1; j < G.length; j++) Gloc[i - 1][j - 1] = G[i][j];
    }
    return { G, Gloc, Ilik, labels };
  }

  // =========================================================================
  // FIGURE 1: Two-Group Posterior Contours
  // =========================================================================
  function initRidgeGeometry() {
    const root = document.getElementById("viz-ridge-geometry");
    if (!root) return;

    const sWsum = root.querySelector("#rg-wsum");
    const sImb  = root.querySelector("#rg-imb");
    const sTau  = root.querySelector("#rg-tau");
    const sSmu  = root.querySelector("#rg-smu");

    const vWsum = root.querySelector("#rg-wsum-val");
    const vImb  = root.querySelector("#rg-imb-val");
    const vTau  = root.querySelector("#rg-tau-val");
    const vSmu  = root.querySelector("#rg-smu-val");

    const cConv = root.querySelector("#rg-canvas-conv");
    const cS2z  = root.querySelector("#rg-canvas-s2z");
    const bConv = root.querySelector("#rg-badge-conv");
    const bS2z  = root.querySelector("#rg-badge-s2z");
    const foot  = root.querySelector("#rg-footer");

    function setPreset(wsumLog, imb, tauLog, smuLog, activeBtn) {
      sWsum.value = wsumLog;
      sImb.value = imb;
      sTau.value = tauLog;
      sSmu.value = smuLog;
      root.querySelectorAll("[data-rg-preset]").forEach(b => b.classList.toggle("active", b === activeBtn));
      render();
    }

    root.querySelectorAll("[data-rg-preset]").forEach(btn => {
      btn.addEventListener("click", () => {
        const p = btn.getAttribute("data-rg-preset");
        if (p === "balanced-strong") setPreset(Math.log10(40), 0.5, Math.log10(2.0), Math.log10(5.0), btn);
        if (p === "weak-balanced")   setPreset(Math.log10(0.4), 0.5, Math.log10(0.6), Math.log10(5.0), btn);
        if (p === "unbalanced")      setPreset(Math.log10(25), 0.88, Math.log10(2.0), Math.log10(5.0), btn);
        if (p === "dogmatic")        setPreset(Math.log10(1.0), 1.0, Math.log10(1.0), Math.log10(0.1), btn);
      });
    });

    function drawEllipse2D(canvas, cov2x2, xlab, ylab, accent, ridgeSlope, corrVal) {
      const { ctx, w, h } = setupCanvas(canvas, 265);
      const padL = 50, padR = 16, padT = 14, padB = 40;
      const pw = w - padL - padR, ph = h - padT - padB;
      const cx = padL + pw / 2, cy = padT + ph / 2;

      const a = cov2x2[0][0], b = cov2x2[0][1], d = cov2x2[1][1];
      const tr = a + d;
      const disc = Math.sqrt(Math.max(0, 0.25 * (a - d) * (a - d) + b * b));
      const lam1 = Math.max(1e-12, 0.5 * tr + disc);
      const lam2 = Math.max(1e-12, 0.5 * tr - disc);
      const angle = 0.5 * Math.atan2(2 * b, a - d);

      const maxExt = 2.65 * Math.sqrt(Math.max(a, d, 0.02));
      const sc = Math.min((pw * 0.45) / maxExt, (ph * 0.45) / maxExt);

      // Major gridlines matching theme_blog.R (#e1e4e8)
      ctx.strokeStyle = PAL.grid;
      ctx.lineWidth = 0.8;
      for (let g = -2; g <= 2; g++) {
        const step = (maxExt / 2) * g;
        ctx.beginPath();
        ctx.moveTo(cx + step * sc, padT); ctx.lineTo(cx + step * sc, padT + ph);
        ctx.moveTo(padL, cy - step * sc); ctx.lineTo(padL + pw, cy - step * sc);
        ctx.stroke();
      }

      if (ridgeSlope !== null) {
        ctx.save();
        ctx.beginPath();
        ctx.rect(padL, padT, pw, ph);
        ctx.clip();
        ctx.strokeStyle = PAL.gold;
        ctx.setLineDash([5, 4]);
        ctx.lineWidth = 1.5;
        ctx.beginPath();
        ctx.moveTo(cx - maxExt * sc * 1.2, cy - (-maxExt * ridgeSlope) * sc * 1.2);
        ctx.lineTo(cx + maxExt * sc * 1.2, cy - (maxExt * ridgeSlope) * sc * 1.2);
        ctx.stroke();
        ctx.setLineDash([]);
        ctx.fillStyle = PAL.gold;
        ctx.font = `700 11px ${FONT_SANS}`;
        ctx.textAlign = "left";
        ctx.fillText("shift ridge: α + a₁ = const", padL + 12, padT + ph - 10);
        ctx.restore();
      }

      // 95% and 50% Gaussian contours
      [2.4477, 1.1774].forEach((rad, idx) => {
        ctx.beginPath();
        for (let k = 0; k <= 160; k++) {
          const th = (2 * Math.PI * k) / 160;
          const u = rad * Math.sqrt(lam1) * Math.cos(th);
          const v = rad * Math.sqrt(lam2) * Math.sin(th);
          const x = u * Math.cos(angle) - v * Math.sin(angle);
          const y = u * Math.sin(angle) + v * Math.cos(angle);
          const px = cx + x * sc;
          const py = cy - y * sc;
          if (k === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
        }
        ctx.closePath();
        ctx.fillStyle = idx === 0
          ? (accent === PAL.red ? "rgba(203,36,49,0.11)" : "rgba(13,125,108,0.12)")
          : (accent === PAL.red ? "rgba(203,36,49,0.22)" : "rgba(13,125,108,0.24)");
        ctx.fill();
        ctx.strokeStyle = accent;
        ctx.lineWidth = idx === 0 ? 2.0 : 1.3;
        ctx.stroke();
      });

      ctx.fillStyle = accent;
      ctx.beginPath(); ctx.arc(cx, cy, 3.0, 0, 2 * Math.PI); ctx.fill();

      const xTicks = [
        { px: cx - maxExt * sc, label: (-maxExt).toFixed(2) },
        { px: cx, label: "0.00" },
        { px: cx + maxExt * sc, label: (+maxExt).toFixed(2) }
      ];
      const yTicks = [
        { py: cy - maxExt * sc, label: (+maxExt).toFixed(2) },
        { py: cy, label: "0.00" },
        { py: cy + maxExt * sc, label: (-maxExt).toFixed(2) }
      ];
      drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, xlab, ylab, h);

      ctx.textAlign = "right";
      ctx.font = `11px ${FONT_SANS}`;
      ctx.fillStyle = PAL.textLight;
      ctx.fillText(`pair ρ = ${corrVal >= 0 ? "+" : ""}${corrVal.toFixed(4)}`, w - padR - 4, padT + 14);
    }

    function render() {
      const wsum = Math.pow(10, parseFloat(sWsum.value));
      const frac1 = parseFloat(sImb.value);
      const tau = Math.pow(10, parseFloat(sTau.value));
      const smu = Math.pow(10, parseFloat(sSmu.value));

      const w1 = wsum * frac1;
      const w2 = wsum * (1.0 - frac1);
      vWsum.textContent = fmtNum(wsum, 2);
      vImb.textContent  = `${Math.round(100 * frac1)}% / ${Math.round(100 * (1 - frac1))}%`;
      vTau.textContent  = fmtNum(tau, 2);
      vSmu.textContent  = fmtNum(smu, 2);

      const invTau2 = 1.0 / (tau * tau);
      const Pconv = [
        [1.0 / (smu * smu) + w1 + w2, w1, w2],
        [w1, w1 + invTau2, 0],
        [w2, 0, w2 + invTau2]
      ];
      const Sconv3 = invertSPD(Pconv);
      const Sconv2 = [[Sconv3[0][0], Sconv3[0][1]], [Sconv3[1][0], Sconv3[1][1]]];
      const corrConv1 = Sconv2[0][1] / Math.sqrt(Sconv2[0][0] * Sconv2[1][1]);

      const aConv = Pconv[0][0];
      const numConv = (w1 * w1) / (w1 + invTau2) + (w2 * w2) / (w2 + invTau2);
      const R2conv = numConv / aConv;

      const Vth = smu * smu + 0.5 * tau * tau;
      const aS2z = 1.0 / Vth + w1 + w2;
      const bS2zVal = (w1 - w2) / Math.sqrt(2.0);
      const dS2z = 0.5 * (w1 + w2) + invTau2;
      const Ps2z = [[aS2z, bS2zVal], [bS2zVal, dS2z]];
      const Ss2z = invertSPD(Ps2z);
      const corrS2z = Ss2z[0][1] / Math.sqrt(Ss2z[0][0] * Ss2z[1][1]);
      const numS2z = (bS2zVal * bS2zVal) / dS2z;
      const R2s2z = numS2z / aS2z;

      const gap = numConv - numS2z;
      const mConv = precisionMetrics(Pconv);
      const mS2z  = precisionMetrics(Ps2z);

      drawEllipse2D(cConv, Sconv2, "α (superpopulation mean)", "a₁ (group 1 effect)", PAL.red, -1.0, corrConv1);
      drawEllipse2D(cS2z, Ss2z, "θ = α + ā (finite-pop mean)", "h₁ = (a₁ − a₂)/√2 (zero-sum)", PAL.teal, null, corrS2z);

      bConv.textContent = `(R² = ${R2conv.toFixed(4)})`;
      bS2z.textContent  = `(R² = ${R2s2z.toFixed(4)})`;

      foot.innerHTML =
        `<span><strong>Loewner cross-info gap:</strong> +${fmtNum(gap, 4)} (≥ 0)</span>` +
        `<span><strong>Canonical R²:</strong> conv ${R2conv.toFixed(4)} vs s2z ${R2s2z.toFixed(4)}</span>` +
        `<span><strong>Condition number κ(P):</strong> ${fmtNum(mConv.cond, 1)} → ${fmtNum(mS2z.cond, 1)}</span>`;
    }

    [sWsum, sImb, sTau, sSmu].forEach(el => el.addEventListener("input", () => {
      root.querySelectorAll("[data-rg-preset]").forEach(b => b.classList.remove("active"));
      render();
    }));
    window.addEventListener("resize", render);
    render();
  }

  // =========================================================================
  // FIGURE 2: Six Eight Schools Fisher & Correlation Matrices
  // =========================================================================
  function initSixHeatmaps() {
    const root = document.getElementById("viz-six-heatmaps");
    if (!root) return;

    const MODELS = [
      { id: "centered_conv" },
      { id: "scaled_conv" },
      { id: "non_centered_conv" },
      { id: "centered_s2z" },
      { id: "scaled_s2z" },
      { id: "non_centered_s2z" }
    ];

    let regime = "standard";
    let viewMode = "corr";
    let hoverState = null;

    const sTau = root.querySelector("#hm-tau");
    const sSmu = root.querySelector("#hm-smu");
    const sPrec = root.querySelector("#hm-prec");
    const vTau = root.querySelector("#hm-tau-val");
    const vSmu = root.querySelector("#hm-smu-val");
    const vPrec = root.querySelector("#hm-prec-val");
    const inspector = root.querySelector("#hm-inspector");

    const sigmaBase = {
      balanced: [12.5, 12.5, 12.5, 12.5, 12.5, 12.5, 12.5, 12.5],
      standard: [15, 10, 16, 11, 9, 11, 10, 18],
      precise:  [1.5, 1.0, 1.6, 1.1, 0.9, 1.1, 1.0, 1.8]
    };

    root.querySelectorAll("[data-hm-regime]").forEach(btn => {
      btn.addEventListener("click", () => {
        regime = btn.getAttribute("data-hm-regime");
        root.querySelectorAll("[data-hm-regime]").forEach(b => b.classList.toggle("active", b === btn));
        sPrec.value = 0;
        render();
      });
    });

    root.querySelectorAll("[data-hm-mode]").forEach(btn => {
      btn.addEventListener("click", () => {
        viewMode = btn.getAttribute("data-hm-mode");
        root.querySelectorAll("[data-hm-mode]").forEach(b => b.classList.toggle("active", b === btn));
        render();
      });
    });

    function drawHeatmapCard(mObj, tau, sigVec, sMu) {
      const canvas = root.querySelector(`#hm-c-${mObj.id}`);
      const badge  = root.querySelector(`#hm-b-${mObj.id}`);
      const { G, Gloc, Ilik, labels } = eightSchoolsMatrices(mObj.id, tau, sigVec, sMu);
      const metLoc = precisionMetrics(Gloc);
      const metFull = precisionMetrics(G);

      const M = viewMode === "corr" ? metFull.R : (viewMode === "joint" ? G : Ilik);
      const n = M.length;

      const { ctx, w, h } = setupCanvas(canvas, 210);
      const padL = 38, padT = 10, padR = 10, padB = 22;
      const side = Math.min(w - padL - padR, h - padT - padB);
      const ox = padL + Math.floor((w - padL - padR - side) / 2);
      const oy = padT;
      const cell = side / n;

      let maxAbs = 1.0;
      if (viewMode !== "corr") {
        maxAbs = 1e-12;
        for (let i = 0; i < n; i++) {
          for (let j = 0; j < n; j++) {
            const v = Math.log10(1 + Math.abs(M[i][j]));
            if (v > maxAbs) maxAbs = v;
          }
        }
      }

      for (let i = 0; i < n; i++) {
        for (let j = 0; j < n; j++) {
          const val = M[i][j];
          if (viewMode === "corr") {
            ctx.fillStyle = i === j ? PAL.grid : divergingColor(val);
          } else {
            const scaled = Math.sign(val) * (Math.log10(1 + Math.abs(val)) / maxAbs);
            ctx.fillStyle = divergingColor(scaled);
          }
          ctx.fillRect(ox + j * cell, oy + i * cell, Math.ceil(cell), Math.ceil(cell));
          ctx.strokeStyle = PAL.grid;
          ctx.lineWidth = 0.6;
          ctx.strokeRect(ox + j * cell, oy + i * cell, cell, cell);
        }
      }

      ctx.strokeStyle = PAL.textLight;
      ctx.lineWidth = 0.9;
      ctx.strokeRect(ox, oy, side, side);

      ctx.strokeStyle = PAL.navy;
      ctx.lineWidth = 1.1;
      const sepIndices = mObj.id === "centered_s2z" ? [1] : [1, 2];
      sepIndices.forEach(si => {
        ctx.beginPath();
        ctx.moveTo(ox + si * cell, oy); ctx.lineTo(ox + si * cell, oy + side);
        ctx.moveTo(ox, oy + si * cell); ctx.lineTo(ox + side, oy + si * cell);
        ctx.stroke();
      });

      ctx.fillStyle = PAL.textLight;
      ctx.font = `10.5px ${FONT_SANS}`;
      ctx.textAlign = "right";
      for (let i = 0; i < n; i++) {
        if (i <= 2 || i === n - 1) {
          ctx.fillText(labels[i], ox - 5, oy + (i + 0.68) * cell);
        }
      }

      if (hoverState && hoverState.model === mObj.id) {
        const { r, c } = hoverState;
        if (r >= 0 && r < n && c >= 0 && c < n) {
          ctx.strokeStyle = PAL.text;
          ctx.lineWidth = 1.8;
          ctx.strokeRect(ox + c * cell + 0.5, oy + r * cell + 0.5, cell - 1, cell - 1);
        }
      }

      ctx.fillStyle = PAL.textLight;
      ctx.font = `10.5px ${FONT_SANS}`;
      ctx.textAlign = "center";
      ctx.fillText(`MI = ${fmtNum(metLoc.mi, 3)} nats,  κ = ${fmtNum(metLoc.cond, 1)}`, ox + side / 2, oy + side + 15);

      const mc = metLoc.maxCorr;
      badge.textContent = `(max|ρ| = ${mc < 1e-12 ? "0.0000" : mc.toFixed(4)})`;

      canvas._hmMeta = { ox, oy, side, cell, n, labels, M, R: metFull.R, G, Ilik, model: mObj.id };
    }

    function render() {
      const tau = Math.pow(10, parseFloat(sTau.value));
      const sMu = parseFloat(sSmu.value);
      const mult = Math.pow(10, parseFloat(sPrec.value));
      vTau.textContent = fmtNum(tau, 2);
      vSmu.textContent = fmtNum(sMu, 1);
      vPrec.textContent = `${mult.toFixed(2)}×`;

      const sigVec = sigmaBase[regime].map(s => s / mult);
      MODELS.forEach(m => drawHeatmapCard(m, tau, sigVec, sMu));
    }

    MODELS.forEach(mObj => {
      const canvas = root.querySelector(`#hm-c-${mObj.id}`);
      canvas.addEventListener("mousemove", ev => {
        const meta = canvas._hmMeta;
        if (!meta) return;
        const rect = canvas.getBoundingClientRect();
        const x = ev.clientX - rect.left;
        const y = ev.clientY - rect.top;
        const c = Math.floor((x - meta.ox) / meta.cell);
        const r = Math.floor((y - meta.oy) / meta.cell);
        if (r >= 0 && r < meta.n && c >= 0 && c < meta.n) {
          hoverState = { model: mObj.id, r, c };
          inspector.innerHTML =
            `<span><strong>${mObj.id}</strong> (${meta.labels[r]}, ${meta.labels[c]})</span>` +
            `<span><strong>Corr:</strong> ${fmtNum(meta.R[r][c], 5)}</span>` +
            `<span><strong>Ḡ:</strong> ${fmtNum(meta.G[r][c], 4)}</span>` +
            `<span><strong>I_lik:</strong> ${fmtNum(meta.Ilik[r][c], 4)}</span>`;
          render();
        }
      });
    });

    [sTau, sSmu, sPrec].forEach(el => el.addEventListener("input", render));
    window.addEventListener("resize", render);
    render();
  }

  // =========================================================================
  // FIGURE 3: Regime Crossover Curves + CmdStan Posterior Draws
  // =========================================================================
  function initRegimeCrossover() {
    const root = document.getElementById("viz-regime-crossover");
    if (!root || !window.S2Z_PAPER_DATA) return;

    const DATA = window.S2Z_PAPER_DATA;
    let regime = "precise";
    let curveMetric = "maxCorr";
    let familyPair = "scaled";
    let scatterAxes = "tau_loc";
    let cursorTau = 3.5;

    const cCurves = root.querySelector("#rc-canvas-curves");
    const cScatConv = root.querySelector("#rc-canvas-scat-conv");
    const cScatS2z  = root.querySelector("#rc-canvas-scat-s2z");
    const titleConv = root.querySelector("#rc-title-conv");
    const titleS2z  = root.querySelector("#rc-title-s2z");
    const badgeConv = root.querySelector("#rc-badge-conv");
    const badgeS2z  = root.querySelector("#rc-badge-s2z");
    const kpiBar    = root.querySelector("#rc-inspector");

    const sigmaMap = {
      balanced: DATA.eight_schools_data.sigma_balanced,
      standard: DATA.eight_schools_data.sigma_standard,
      precise:  DATA.eight_schools_data.sigma_precise
    };

    const MODEL_STYLES = [
      { id: "centered_conv",     fam: "centered",     s2z: false, color: PAL.purple, label: "centered (conv)" },
      { id: "centered_s2z",      fam: "centered",     s2z: true,  color: PAL.purple, label: "centered (s2z)" },
      { id: "scaled_conv",       fam: "scaled",       s2z: false, color: PAL.teal,   label: "scaled (conv)" },
      { id: "scaled_s2z",        fam: "scaled",       s2z: true,  color: PAL.teal,   label: "scaled (s2z)" },
      { id: "non_centered_conv", fam: "non_centered", s2z: false, color: PAL.blue,   label: "non_centered (conv)" },
      { id: "non_centered_s2z",  fam: "non_centered", s2z: true,  color: PAL.blue,   label: "non_centered (s2z)" }
    ];

    root.querySelectorAll("[data-rc-regime]").forEach(btn => {
      btn.addEventListener("click", () => {
        regime = btn.getAttribute("data-rc-regime");
        root.querySelectorAll("[data-rc-regime]").forEach(b => b.classList.toggle("active", b === btn));
        render();
      });
    });

    root.querySelectorAll("[data-rc-metric]").forEach(btn => {
      btn.addEventListener("click", () => {
        curveMetric = btn.getAttribute("data-rc-metric");
        root.querySelectorAll("[data-rc-metric]").forEach(b => b.classList.toggle("active", b === btn));
        render();
      });
    });

    root.querySelectorAll("[data-rc-fam]").forEach(btn => {
      btn.addEventListener("click", () => {
        familyPair = btn.getAttribute("data-rc-fam");
        root.querySelectorAll("[data-rc-fam]").forEach(b => b.classList.toggle("active", b === btn));
        render();
      });
    });

    root.querySelectorAll("[data-rc-axes]").forEach(btn => {
      btn.addEventListener("click", () => {
        scatterAxes = btn.getAttribute("data-rc-axes");
        root.querySelectorAll("[data-rc-axes]").forEach(b => b.classList.toggle("active", b === btn));
        render();
      });
    });

    function drawCurves() {
      const { ctx, w, h } = setupCanvas(cCurves, 265);
      const padL = 56, padR = 18, padT = 14, padB = 64;
      const pw = w - padL - padR, ph = h - padT - padB;

      const nGrid = 68;
      const logMin = Math.log10(0.18), logMax = Math.log10(28.0);
      const taus = [];
      for (let i = 0; i < nGrid; i++) {
        taus.push(Math.pow(10, logMin + (i / (nGrid - 1)) * (logMax - logMin)));
      }

      const sig = sigmaMap[regime];
      const series = {};
      let yMin = Infinity, yMax = -Infinity;

      MODEL_STYLES.forEach(ms => {
        const arr = new Float64Array(nGrid);
        for (let i = 0; i < nGrid; i++) {
          const { G, Gloc } = eightSchoolsMatrices(ms.id, taus[i], sig, 5.0);
          const m = precisionMetrics(Gloc);
          let val = 0;
          if (curveMetric === "maxCorr") val = m.maxCorr + (ms.fam === "non_centered" ? 0.004 : 0);
          else if (curveMetric === "mi") val = Math.log10(m.mi + 1e-5);
          else if (curveMetric === "cond") val = Math.log10(m.cond);
          else if (curveMetric === "etaInfo") val = Math.log10(G[0][0]);
          arr[i] = val;
          if (val < yMin) yMin = val;
          if (val > yMax) yMax = val;
        }
        series[ms.id] = arr;
      });

      if (curveMetric === "maxCorr") { yMin = 0.0; yMax = 1.03; }
      else { const span = Math.max(0.4, yMax - yMin); yMin -= 0.06 * span; yMax += 0.08 * span; }

      const xPx = t => padL + ((Math.log10(t) - logMin) / (logMax - logMin)) * pw;
      const yPx = v => padT + ph - ((v - yMin) / (yMax - yMin)) * ph;

      ctx.strokeStyle = PAL.grid;
      ctx.lineWidth = 0.8;
      const xTicks = [0.25, 0.5, 1, 2, 5, 10, 25].map(tk => {
        const xp = xPx(tk);
        ctx.beginPath(); ctx.moveTo(xp, padT); ctx.lineTo(xp, padT + ph); ctx.stroke();
        return { px: xp, label: String(tk) };
      });
      const yTicks = [];
      for (let g = 0; g <= 4; g++) {
        const v = yMin + (g / 4) * (yMax - yMin);
        const yp = yPx(v);
        ctx.beginPath(); ctx.moveTo(padL, yp); ctx.lineTo(padL + pw, yp); ctx.stroke();
        yTicks.push({ py: yp, label: v.toFixed(2) });
      }

      MODEL_STYLES.forEach(ms => {
        const isFocus = ms.fam === familyPair;
        ctx.strokeStyle = ms.color;
        ctx.globalAlpha = isFocus ? 1.0 : 0.35;
        ctx.lineWidth = isFocus ? 2.6 : 1.5;
        ctx.setLineDash(ms.s2z ? [] : [6, 4]);
        ctx.beginPath();
        for (let i = 0; i < nGrid; i++) {
          const xp = xPx(taus[i]), yp = yPx(series[ms.id][i]);
          if (i === 0) ctx.moveTo(xp, yp); else ctx.lineTo(xp, yp);
        }
        ctx.stroke();
      });
      ctx.globalAlpha = 1.0;
      ctx.setLineDash([]);

      const cx = xPx(cursorTau);
      ctx.strokeStyle = PAL.navy;
      ctx.lineWidth = 1.2;
      ctx.setLineDash([3, 3]);
      ctx.beginPath(); ctx.moveTo(cx, padT); ctx.lineTo(cx, padT + ph); ctx.stroke();
      ctx.setLineDash([]);

      const yAxisTitle = {
        maxCorr: "Max |corr| given τ",
        mi: "log₁₀(Mutual info + 10⁻⁵)",
        cond: "log₁₀ κ(P_loc)",
        etaInfo: "log₁₀ Ḡ_{η,η}(τ)"
      }[curveMetric];
      drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, null, yAxisTitle, h);

      ctx.fillStyle = PAL.text;
      ctx.font = `700 12px ${FONT_SANS}`;
      ctx.textAlign = "center";
      ctx.fillText("Between-school SD τ (log scale; click or drag vertical cursor)", padL + pw / 2, padT + ph + 32);

      // Bottom legend matching theme_blog.R (legend.position = "bottom")
      const colW = Math.floor(pw / 3);
      MODEL_STYLES.forEach((ms, idx) => {
        const row = Math.floor(idx / 3);
        const col = idx % 3;
        const lx = padL + col * colW + 8;
        const ly = padT + ph + 45 + row * 13;
        ctx.strokeStyle = ms.color;
        ctx.lineWidth = ms.fam === familyPair ? 2.4 : 1.5;
        ctx.setLineDash(ms.s2z ? [] : [5, 3]);
        ctx.beginPath(); ctx.moveTo(lx, ly); ctx.lineTo(lx + 18, ly); ctx.stroke();
        ctx.setLineDash([]);
        ctx.fillStyle = ms.fam === familyPair ? PAL.text : PAL.textLight;
        ctx.font = `${ms.fam === familyPair ? "700" : "400"} 11px ${FONT_SANS}`;
        ctx.textAlign = "left";
        ctx.fillText(ms.label, lx + 23, ly + 3.5);
      });

      cCurves._curveMeta = { padL, pw, logMin, logMax };
    }

    function drawScatter(canvas, mId, accentColor) {
      const dObj = DATA.eight_schools_draws[regime][mId];
      const { ctx, w, h } = setupCanvas(canvas, 235);
      const padL = 48, padR = 16, padT = 12, padB = 38;
      const pw = w - padL - padR, ph = h - padT - padB;

      let xs, ys, xlab, ylab;
      if (scatterAxes === "tau_loc") {
        xs = dObj.loc; ys = dObj.log_tau;
        xlab = `${dObj.loc_label} (population mean)`; ylab = "log(τ)";
      } else if (scatterAxes === "loc_eff1") {
        xs = dObj.loc; ys = dObj.eff1;
        xlab = dObj.loc_label; ylab = dObj.eff1_label;
      } else {
        xs = dObj.eff1; ys = dObj.log_tau;
        xlab = dObj.eff1_label; ylab = "log(τ)";
      }

      let xMin = Math.min(...xs), xMax = Math.max(...xs);
      let yMin = Math.min(...ys), yMax = Math.max(...ys);
      const dx = Math.max(0.2, xMax - xMin), dy = Math.max(0.2, yMax - yMin);
      xMin -= 0.08 * dx; xMax += 0.08 * dx;
      yMin -= 0.08 * dy; yMax += 0.08 * dy;

      const xPx = v => padL + ((v - xMin) / (xMax - xMin)) * pw;
      const yPx = v => padT + ph - ((v - yMin) / (yMax - yMin)) * ph;

      ctx.strokeStyle = PAL.grid;
      ctx.lineWidth = 0.8;
      const xTicks = [], yTicks = [];
      for (let g = 0; g <= 3; g++) {
        const xv = xMin + (g / 3) * (xMax - xMin);
        const yv = yMin + (g / 3) * (yMax - yMin);
        ctx.beginPath();
        ctx.moveTo(xPx(xv), padT); ctx.lineTo(xPx(xv), padT + ph);
        ctx.moveTo(padL, yPx(yv)); ctx.lineTo(padL + pw, yPx(yv));
        ctx.stroke();
        xTicks.push({ px: xPx(xv), label: xv.toFixed(1) });
        yTicks.push({ py: yPx(yv), label: yv.toFixed(1) });
      }

      const n = xs.length;
      let mx = 0, my = 0;
      for (let i = 0; i < n; i++) { mx += xs[i]; my += ys[i]; }
      mx /= n; my /= n;
      let cov = 0, vx = 0, vy = 0;
      for (let i = 0; i < n; i++) {
        cov += (xs[i] - mx) * (ys[i] - my);
        vx += (xs[i] - mx) ** 2;
        vy += (ys[i] - my) ** 2;
      }
      const rPair = cov / Math.sqrt(Math.max(1e-18, vx * vy));

      ctx.fillStyle = accentColor;
      ctx.globalAlpha = 0.5;
      for (let i = 0; i < n; i++) {
        if (dObj.div[i]) continue;
        ctx.beginPath();
        ctx.arc(xPx(xs[i]), yPx(ys[i]), 2.5, 0, 2 * Math.PI);
        ctx.fill();
      }
      ctx.globalAlpha = 0.95;
      ctx.fillStyle = PAL.red;
      ctx.strokeStyle = PAL.codeBg;
      ctx.lineWidth = 0.8;
      for (let i = 0; i < n; i++) {
        if (!dObj.div[i]) continue;
        ctx.beginPath();
        ctx.arc(xPx(xs[i]), yPx(ys[i]), 3.8, 0, 2 * Math.PI);
        ctx.fill();
        ctx.stroke();
      }
      ctx.globalAlpha = 1.0;

      drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, xlab, ylab, h);

      ctx.textAlign = "right";
      ctx.font = `11px ${FONT_SANS}`;
      ctx.fillStyle = PAL.textLight;
      ctx.fillText(`sample r = ${rPair >= 0 ? "+" : ""}${rPair.toFixed(3)}`, w - padR - 4, padT + 13);
    }

    function findMcmcRow(reg, mod) {
      return DATA.eight_schools_mcmc.find(r => r.regime === reg && r.model === mod);
    }

    function render() {
      drawCurves();
      const convId = `${familyPair}_conv`;
      const s2zId  = `${familyPair}_s2z`;
      titleConv.textContent = `${convId} (${regime})`;
      titleS2z.textContent  = `${s2zId} (${regime})`;

      drawScatter(cScatConv, convId, PAL.navy);
      drawScatter(cScatS2z,  s2zId,  PAL.teal);

      const rC = findMcmcRow(regime, convId);
      const rS = findMcmcRow(regime, s2zId);
      if (rC && rS) {
        badgeConv.textContent = `(μ ESS/1k = ${rC.mu_ess_per_1k_grad.toFixed(1)}, div = ${rC.divergences})`;
        badgeS2z.textContent  = `(μ ESS/1k = ${rS.mu_ess_per_1k_grad.toFixed(1)}, div = ${rS.divergences})`;

        const sig = sigmaMap[regime];
        const mC = precisionMetrics(eightSchoolsMatrices(convId, cursorTau, sig, 5.0).Gloc);
        const mS = precisionMetrics(eightSchoolsMatrices(s2zId, cursorTau, sig, 5.0).Gloc);
        kpiBar.innerHTML =
          `<span><strong>At τ = ${cursorTau.toFixed(2)}:</strong> ${convId} max|ρ| = ${mC.maxCorr.toFixed(4)} vs ${s2zId} max|ρ| = ${mS.maxCorr < 1e-12 ? "0.0000" : mS.maxCorr.toFixed(4)}</span>` +
          `<span><strong>Full MCMC max|ρ|:</strong> ${rC.post_full_max_abs_corr.toFixed(3)} → ${rS.post_full_max_abs_corr.toFixed(3)}</span>`;
      }
    }

    let dragging = false;
    function updateCursor(ev) {
      const meta = cCurves._curveMeta;
      if (!meta) return;
      const rect = cCurves.getBoundingClientRect();
      const x = Math.max(meta.padL, Math.min(meta.padL + meta.pw, ev.clientX - rect.left));
      const logT = meta.logMin + ((x - meta.padL) / meta.pw) * (meta.logMax - meta.logMin);
      cursorTau = Math.pow(10, logT);
      render();
    }
    cCurves.addEventListener("mousedown", ev => { dragging = true; updateCursor(ev); });
    window.addEventListener("mouseup", () => { dragging = false; });
    cCurves.addEventListener("mousemove", ev => { if (dragging) updateCursor(ev); });

    window.addEventListener("resize", render);
    render();
  }

  // =========================================================================
  // FIGURE 4: Crossed Multi-Block GLM Loewner Dominance
  // =========================================================================
  function initBrmsLoewner() {
    const root = document.getElementById("viz-brms-loewner");
    if (!root) return;

    const G1 = 5, M1 = 2, G2 = 4;
    const H1 = helmertBasis(G1), H2 = helmertBasis(G2);
    const E = zeros(14, 11);
    for (let g = 0; g < G1; g++) {
      for (let r = 0; r < G1 - 1; r++) {
        E[2 * g][2 * r] = H1[g][r];
        E[2 * g + 1][2 * r + 1] = H1[g][r];
      }
    }
    for (let g = 0; g < G2; g++) {
      for (let r = 0; r < G2 - 1; r++) {
        E[10 + g][8 + r] = H2[g][r];
      }
    }
    const ET = transpose(E);

    const sImb = root.querySelector("#bl-imb");
    const sPrior = root.querySelector("#bl-prior");
    const sPrec = root.querySelector("#bl-prec");
    const vImb = root.querySelector("#bl-imb-val");
    const vPrior = root.querySelector("#bl-prior-val");
    const vPrec = root.querySelector("#bl-prec-val");
    const foot = root.querySelector("#bl-footer");

    let weightMode = "gaussian";
    root.querySelectorAll("[data-bl-wmode]").forEach(btn => {
      btn.addEventListener("click", () => {
        weightMode = btn.getAttribute("data-bl-wmode");
        root.querySelectorAll("[data-bl-wmode]").forEach(b => b.classList.toggle("active", b === btn));
        render();
      });
    });

    const cEig = root.querySelector("#bl-canvas-eig");
    const cCan = root.querySelector("#bl-canvas-cancorr");

    function sqrtSym2x2(A) {
      const evs = symEigenvalues(A);
      const a = A[0][0], b = A[0][1], d = A[1][1];
      const ang = 0.5 * Math.atan2(2 * b, a - d);
      const c = Math.cos(ang), s = Math.sin(ang);
      const l1 = Math.sqrt(Math.max(evs[0], 1e-12)), l2 = Math.sqrt(Math.max(evs[1], 1e-12));
      return [
        [c * c * l1 + s * s * l2, c * s * (l1 - l2)],
        [c * s * (l1 - l2), s * s * l1 + c * c * l2]
      ];
    }

    function render() {
      const imb = parseFloat(sImb.value);
      const s0Log = parseFloat(sPrior.value);
      const s0 = s0Log > 1.75 ? Infinity : Math.pow(10, s0Log);
      const obsPrec = Math.pow(10, parseFloat(sPrec.value));

      vImb.textContent = imb.toFixed(2);
      vPrior.textContent = !isFinite(s0) ? "Flat (∞)" : s0.toFixed(2);
      vPrec.textContent = obsPrec.toFixed(2);

      const Alik = zeros(2, 2);
      const Bconv = zeros(2, 14);
      const Dlik = zeros(14, 14);

      for (let g1 = 0; g1 < G1; g1++) {
        for (let g2 = 0; g2 < G2; g2++) {
          const cellMult = (1 - imb) * 1.0 + imb * (0.2 + 2.4 * Math.pow((g1 + 0.5) / G1, 1.8) * ((g2 + 1) / G2));
          const xShift = imb * 0.65 * ((g1 - 2) / 2.0);
          for (const sgn of [-1, 1]) {
            const x = sgn + xShift;
            let w = obsPrec * cellMult;
            if (weightMode === "bernoulli") {
              const eta = 0.4 + 0.7 * x + (imb > 0 ? 0.5 * (g1 - 2) / G1 : 0);
              const p = 1.0 / (1.0 + Math.exp(-eta));
              w = obsPrec * cellMult * (4.0 * p * (1.0 - p));
              if (imb === 0) {
                const pSym = 1.0 / (1.0 + Math.exp(-0.7 * sgn));
                w = obsPrec * 4.0 * pSym * (1.0 - pSym);
              }
            }
            const xvec = [1.0, x];
            for (let a = 0; a < 2; a++) {
              for (let b = 0; b < 2; b++) Alik[a][b] += w * xvec[a] * xvec[b];
            }
            const zIdx = [2 * g1, 2 * g1 + 1, 10 + g2];
            const zVal = [1.0, x, 1.0];
            for (let a = 0; a < 2; a++) {
              for (let k = 0; k < 3; k++) Bconv[a][zIdx[k]] += w * xvec[a] * zVal[k];
            }
            for (let k1 = 0; k1 < 3; k1++) {
              for (let k2 = 0; k2 < 3; k2++) {
                Dlik[zIdx[k1]][zIdx[k2]] += w * zVal[k1] * zVal[k2];
              }
            }
          }
        }
      }

      const Sig1 = [[0.8, -0.3], [-0.3, 0.5]];
      const Q1 = invertSPD(Sig1);
      const sig2 = 0.6;
      const Q2 = 1.0 / sig2;
      const Hprior = zeros(14, 14);
      for (let g = 0; g < G1; g++) {
        Hprior[2 * g][2 * g] = Q1[0][0];
        Hprior[2 * g][2 * g + 1] = Q1[0][1];
        Hprior[2 * g + 1][2 * g] = Q1[1][0];
        Hprior[2 * g + 1][2 * g + 1] = Q1[1][1];
      }
      for (let g = 0; g < G2; g++) Hprior[10 + g][10 + g] = Q2;

      const Dconv = matAdd(Dlik, Hprior, 1, 1);
      const Ds2z = matMul(ET, matMul(Dconv, E));
      const Bs2z = matMul(Bconv, E);

      const DconvInv = invertSPD(Dconv);
      const Ds2zInv  = invertSPD(Ds2z);

      const InflConv = matMul(Bconv, matMul(DconvInv, transpose(Bconv)));
      const InflS2z  = matMul(Bs2z,  matMul(Ds2zInv,  transpose(Bs2z)));
      const Gap = matAdd(InflConv, InflS2z, 1.0, -1.0);
      const gapEigs = symEigenvalues(Gap);

      const Lam0 = !isFinite(s0) ? zeros(2, 2) : eye(2, 1.0 / (s0 * s0));
      let VthetaInv = zeros(2, 2);
      if (isFinite(s0)) {
        const Vth = [
          [s0 * s0 + Sig1[0][0] / G1 + sig2 / G2, Sig1[0][1] / G1],
          [Sig1[1][0] / G1, s0 * s0 + Sig1[1][1] / G1]
        ];
        VthetaInv = invertSPD(Vth);
      }
      const Aconv = matAdd(Alik, Lam0, 1, 1);
      const As2z  = matAdd(Alik, VthetaInv, 1, 1);

      const AcInvSqrt = sqrtSym2x2(invertSPD(Aconv));
      const AsInvSqrt = sqrtSym2x2(invertSPD(As2z));
      const r2Conv = symEigenvalues(matMul(AcInvSqrt, matMul(InflConv, AcInvSqrt)));
      const r2S2z  = symEigenvalues(matMul(AsInvSqrt, matMul(InflS2z,  AsInvSqrt)));
      const canConv = r2Conv.map(v => Math.sqrt(Math.max(0, Math.min(1, v))));
      const canS2z  = r2S2z.map(v => Math.sqrt(Math.max(0, Math.min(1, v))));

      const PfullConv = zeros(16, 16);
      const PfullS2z  = zeros(13, 13);
      for (let i = 0; i < 2; i++) {
        for (let j = 0; j < 2; j++) {
          PfullConv[i][j] = Aconv[i][j];
          PfullS2z[i][j]  = As2z[i][j];
        }
        for (let k = 0; k < 14; k++) PfullConv[i][2 + k] = PfullConv[2 + k][i] = Bconv[i][k];
        for (let k = 0; k < 11; k++) PfullS2z[i][2 + k]  = PfullS2z[2 + k][i]  = Bs2z[i][k];
      }
      for (let i = 0; i < 14; i++) for (let j = 0; j < 14; j++) PfullConv[2 + i][2 + j] = Dconv[i][j];
      for (let i = 0; i < 11; i++) for (let j = 0; j < 11; j++) PfullS2z[2 + i][2 + j]  = Ds2z[i][j];

      const miConv = precisionMetrics(PfullConv).mi;
      const miS2z  = precisionMetrics(PfullS2z).mi;

      const DlikS2z = matMul(ET, matMul(Dlik, E));
      let crossMax = 0;
      for (let a = 0; a < 2; a++) for (let k = 0; k < 11; k++) crossMax = Math.max(crossMax, Math.abs(Bs2z[a][k]));
      for (let k1 = 0; k1 < 8; k1++) for (let k2 = 8; k2 < 11; k2++) crossMax = Math.max(crossMax, Math.abs(DlikS2z[k1][k2]));

      // Left Canvas: Loewner Gap Eigenvalues
      {
        const { ctx, w, h } = setupCanvas(cEig, 225);
        const padL = 64, padR = 18, padT = 20, padB = 38;
        const pw = w - padL - padR, ph = h - padT - padB;
        const maxEv = Math.max(gapEigs[0] * 1.18, 0.5);

        ctx.strokeStyle = PAL.grid;
        ctx.lineWidth = 0.8;
        const yTicks = [];
        for (let g = 0; g <= 4; g++) {
          const v = (g / 4) * maxEv;
          const yp = padT + ph - (g / 4) * ph;
          ctx.beginPath(); ctx.moveTo(padL, yp); ctx.lineTo(padL + pw, yp); ctx.stroke();
          yTicks.push({ py: yp, label: fmtNum(v, 2) });
        }

        const bw = Math.min(68, pw / 4.5);
        const xTicks = [];
        gapEigs.forEach((ev, idx) => {
          const val = Math.max(0, ev);
          const bh = (val / maxEv) * ph;
          const gx = padL + (idx + 0.5) * (pw / 2);
          const bx = gx - bw / 2;
          const by = padT + ph - bh;
          ctx.fillStyle = PAL.teal;
          ctx.fillRect(bx, by, bw, Math.max(2, bh));
          ctx.fillStyle = PAL.text;
          ctx.font = `700 11px ${FONT_SANS}`;
          ctx.textAlign = "center";
          ctx.fillText(`+${fmtNum(val, 3)}`, gx, by - 5);
          xTicks.push({ px: gx, label: `λ_${idx + 1}(ΔI_eff)` });
        });
        drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, null, "Information gain", h);
      }

      // Right Canvas: Canonical Correlations
      {
        const { ctx, w, h } = setupCanvas(cCan, 225);
        const padL = 48, padR = 18, padT = 20, padB = 38;
        const pw = w - padL - padR, ph = h - padT - padB;

        ctx.strokeStyle = PAL.grid;
        ctx.lineWidth = 0.8;
        const yTicks = [];
        for (let g = 0; g <= 4; g++) {
          const v = g / 4;
          const yp = padT + ph - v * ph;
          ctx.beginPath(); ctx.moveTo(padL, yp); ctx.lineTo(padL + pw, yp); ctx.stroke();
          yTicks.push({ py: yp, label: v.toFixed(2) });
        }

        const grpW = pw / 2;
        const bw = Math.min(42, grpW * 0.28);
        const xTicks = [];
        [0, 1].forEach(idx => {
          const gx = padL + (idx + 0.5) * grpW;
          const hc = canConv[idx] * ph;
          const hs = canS2z[idx] * ph;

          ctx.fillStyle = PAL.red;
          ctx.fillRect(gx - bw - 4, padT + ph - hc, bw, Math.max(2, hc));
          ctx.fillStyle = PAL.teal;
          ctx.fillRect(gx + 4, padT + ph - hs, bw, Math.max(2, hs));

          ctx.font = `700 10.5px ${FONT_SANS}`;
          ctx.textAlign = "center";
          ctx.fillStyle = PAL.red;
          ctx.fillText(canConv[idx].toFixed(3), gx - bw / 2 - 4, padT + ph - hc - 5);
          ctx.fillStyle = PAL.teal;
          ctx.fillText(canS2z[idx] < 1e-10 ? "0.000" : canS2z[idx].toFixed(3), gx + bw / 2 + 4, padT + ph - hs - 5);

          xTicks.push({ px: gx, label: `ρ_${idx + 1} (red = conv, teal = s2z)` });
        });
        drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, null, "Canonical ρ", h);
      }

      foot.innerHTML =
        `<span><strong>Likelihood shift nullity:</strong> 3 → 0</span>` +
        `<span><strong>Max |I_lik cross-entry|:</strong> ${crossMax < 1e-11 ? "0.0000 (Cox–Reid exact)" : fmtNum(crossMax, 3)}</span>` +
        `<span><strong>Joint MI:</strong> ${miConv.toFixed(2)} → ${miS2z.toFixed(2)} nats</span>`;
    }

    [sImb, sPrior, sPrec].forEach(el => el.addEventListener("input", render));
    window.addEventListener("resize", render);
    render();
  }

  // =========================================================================
  // FIGURE 5: Four Hierarchical Extensions Empirical Bake-Off
  // =========================================================================
  function initBrmsBakeoff() {
    const root = document.getElementById("viz-brms-bakeoff");
    if (!root || !window.S2Z_PAPER_DATA) return;

    const rows = window.S2Z_PAPER_DATA.brms_benchmarks;
    const LABELS = {
      Ex1_Gaussian_Correlated_Slopes:        "1. Correlated Slopes (K = 2)",
      Ex2_Bernoulli_Logistic_Prior_Explicit: "2. Bernoulli + Logistic(0,1) Prior",
      Ex3_Crossed_Multifactor_Matheron:      "3. Crossed Two-Factor (G₁ = 8, G₂ = 6)",
      Ex4_Student_t_Group_Effects:           "4. Student-t Group Effects (ν = 4)"
    };

    let metric = "b_ess";
    let selectedIdx = 2;

    const canvas = root.querySelector("#bb-canvas");
    const detail = root.querySelector("#bb-detail");

    root.querySelectorAll("[data-bb-metric]").forEach(btn => {
      btn.addEventListener("click", () => {
        metric = btn.getAttribute("data-bb-metric");
        root.querySelectorAll("[data-bb-metric]").forEach(b => b.classList.toggle("active", b === btn));
        render();
      });
    });

    function getPair(r) {
      const nDraws = 6000.0;
      if (metric === "b_ess")     return { c: r.conv_med_b_ess_1kgrad,  s: r.s2z_med_b_ess_1kgrad,  unit: "Median population ESS per 1,000 gradients (higher is better)" };
      if (metric === "min_ess")   return { c: r.conv_min_native_ess_1kgrad, s: r.s2z_min_native_ess_1kgrad, unit: "Minimum native ESS per 1,000 gradients (higher is better)" };
      if (metric === "lf_per_dr") return { c: r.conv_leapfrog / nDraws, s: r.s2z_leapfrog / nDraws, unit: "Mean leapfrog steps per draw across 6,000 draws (lower is better)" };
      if (metric === "leapfrog")  return { c: r.conv_leapfrog / 1000.0, s: r.s2z_leapfrog / 1000.0, unit: "Total leapfrog steps × 10³ across 6,000 draws (lower is better)" };
      return { c: r.conv_sampled_mi, s: r.s2z_sampled_mi, unit: "Sampled Gaussian mutual information in nats (lower is better)" };
    }

    function render() {
      const { ctx, w, h } = setupCanvas(canvas, 292);
      const padL = 250, padR = 115, padT = 14, padB = 68;
      const pw = Math.max(120, w - padL - padR), ph = h - padT - padB;

      const pairs = rows.map(getPair);
      let maxVal = 0;
      pairs.forEach(p => { maxVal = Math.max(maxVal, p.c, p.s); });
      maxVal *= 1.12;

      ctx.strokeStyle = PAL.grid;
      ctx.lineWidth = 0.8;
      const xTicks = [];
      for (let g = 0; g <= 4; g++) {
        const xp = padL + (g / 4) * pw;
        ctx.beginPath(); ctx.moveTo(xp, padT); ctx.lineTo(xp, padT + ph); ctx.stroke();
        xTicks.push({ px: xp, label: fmtNum((g / 4) * maxVal, 1) });
      }

      const rowH = ph / rows.length;
      const barH = Math.min(16, rowH * 0.32);

      rows.forEach((r, idx) => {
        const yc = padT + (idx + 0.5) * rowH;
        const p = pairs[idx];
        const wc = (p.c / maxVal) * pw;
        const ws = (p.s / maxVal) * pw;

        if (idx === selectedIdx) {
          ctx.fillStyle = "rgba(13,125,108,0.07)";
          ctx.fillRect(padL, padT + idx * rowH + 2, pw + padR - 8, rowH - 4);
        }

        ctx.fillStyle = idx === selectedIdx ? PAL.text : PAL.textLight;
        ctx.font = `${idx === selectedIdx ? "700" : "400"} 11.5px ${FONT_SANS}`;
        ctx.textAlign = "right";
        ctx.fillText(LABELS[r.example] || r.example, padL - 10, yc + 4);

        ctx.fillStyle = PAL.red;
        ctx.fillRect(padL, yc - barH - 1.5, Math.max(2, wc), barH);
        ctx.font = `700 10.5px ${FONT_SANS}`;
        ctx.textAlign = "left";
        ctx.fillText(`conv: ${fmtNum(p.c, 2)}`, padL + wc + 6, yc - 3.5);

        ctx.fillStyle = PAL.teal;
        ctx.fillRect(padL, yc + 1.5, Math.max(2, ws), barH);
        ctx.fillText(`s2z: ${fmtNum(p.s, 2)}`, padL + ws + 6, yc + barH - 1);
      });

      drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, null, null, null, h);

      ctx.fillStyle = PAL.text;
      ctx.font = `700 12px ${FONT_SANS}`;
      ctx.textAlign = "center";
      ctx.fillText(pairs[0].unit, padL + pw / 2, padT + ph + 34);

      // Bottom legend matching theme_blog.R
      const legX = padL + pw / 2 - 145;
      const legY = padT + ph + 55;
      ctx.fillStyle = PAL.red; ctx.fillRect(legX, legY - 9, 12, 10);
      ctx.fillStyle = PAL.textLight; ctx.font = `11px ${FONT_SANS}`; ctx.textAlign = "left";
      ctx.fillText("Conventional", legX + 17, legY);
      ctx.fillStyle = PAL.teal; ctx.fillRect(legX + 120, legY - 9, 12, 10);
      ctx.fillStyle = PAL.textLight;
      ctx.fillText("Sum-to-zero (S2Z)", legX + 137, legY);

      const sel = rows[selectedIdx];
      const lfRatio = (sel.conv_leapfrog / sel.s2z_leapfrog).toFixed(1);
      const essRatio = (sel.s2z_med_b_ess_1kgrad / sel.conv_med_b_ess_1kgrad).toFixed(1);
      const lfPerC = (sel.conv_leapfrog / 6000).toFixed(1);
      const lfPerS = (sel.s2z_leapfrog / 6000).toFixed(1);
      detail.innerHTML =
        `<span><strong>${LABELS[sel.example]}</strong></span>` +
        `<span><strong>Leapfrogs/draw:</strong> conv ${lfPerC} vs s2z ${lfPerS} (${lfRatio}× fewer)</span>` +
        `<span><strong>Pop ESS/1k:</strong> ${sel.conv_med_b_ess_1kgrad.toFixed(2)} → ${sel.s2z_med_b_ess_1kgrad.toFixed(2)} (${essRatio}×)</span>` +
        `<span><strong>Max |Δmean|/MCSE:</strong> ${sel.max_public_mcse_z.toFixed(2)}</span>`;

      canvas._bbRowH = { padT, rowH, n: rows.length };
    }

    canvas.addEventListener("click", ev => {
      const m = canvas._bbRowH;
      if (!m) return;
      const rect = canvas.getBoundingClientRect();
      const idx = Math.floor((ev.clientY - rect.top - m.padT) / m.rowH);
      if (idx >= 0 && idx < m.n) { selectedIdx = idx; render(); }
    });

    window.addEventListener("resize", render);
    render();
  }

  // =========================================================================
  // FIGURE 6: Group-Varying Standard Deviations & Louis Identity
  // =========================================================================
  function initVaryingSds() {
    const root = document.getElementById("viz-varying-sds");
    if (!root) return;

    const J = 6;
    const H = helmertBasis(J);
    const HT = transpose(H);
    const nj = [4, 7, 12, 18, 25, 34];
    const zetaTemplate = [0.85, -0.65, 0.50, -0.75, 0.45];

    const sLam = root.querySelector("#vsd-lam");
    const sHet = root.querySelector("#vsd-het");
    const sSig = root.querySelector("#vsd-sig");
    const sS0  = root.querySelector("#vsd-s0");

    const vLam = root.querySelector("#vsd-lam-val");
    const vHet = root.querySelector("#vsd-het-val");
    const vSig = root.querySelector("#vsd-sig-val");
    const vS0  = root.querySelector("#vsd-s0-val");

    const cLocConv = root.querySelector("#vsd-c-loc-conv");
    const cLocS2z  = root.querySelector("#vsd-c-loc-s2z");
    const cSdConv  = root.querySelector("#vsd-c-sd-conv");
    const cSdS2z   = root.querySelector("#vsd-c-sd-s2z");

    const bLocConv = root.querySelector("#vsd-b-loc-conv");
    const bLocS2z  = root.querySelector("#vsd-b-loc-s2z");
    const bSdConv  = root.querySelector("#vsd-b-sd-conv");
    const bSdS2z   = root.querySelector("#vsd-b-sd-s2z");

    const inspector = root.querySelector("#vsd-inspector");

    function drawMiniCorr(canvas, R, labels) {
      const n = R.length;
      const { ctx, w, h } = setupCanvas(canvas, 195);
      const padL = 40, padT = 10, padR = 10, padB = 12;
      const side = Math.min(w - padL - padR, h - padT - padB);
      const ox = padL + Math.floor((w - padL - padR - side) / 2);
      const oy = padT;
      const cell = side / n;

      for (let i = 0; i < n; i++) {
        for (let j = 0; j < n; j++) {
          ctx.fillStyle = i === j ? PAL.grid : divergingColor(R[i][j]);
          ctx.fillRect(ox + j * cell, oy + i * cell, Math.ceil(cell), Math.ceil(cell));
          ctx.strokeStyle = PAL.grid;
          ctx.lineWidth = 0.6;
          ctx.strokeRect(ox + j * cell, oy + i * cell, cell, cell);
        }
      }
      ctx.strokeStyle = PAL.textLight;
      ctx.lineWidth = 0.9;
      ctx.strokeRect(ox, oy, side, side);

      ctx.strokeStyle = PAL.navy;
      ctx.lineWidth = 1.1;
      ctx.beginPath();
      ctx.moveTo(ox + cell, oy); ctx.lineTo(ox + cell, oy + side);
      ctx.moveTo(ox, oy + cell); ctx.lineTo(ox + side, oy + cell);
      ctx.stroke();

      ctx.fillStyle = PAL.textLight;
      ctx.font = `10.5px ${FONT_SANS}`;
      ctx.textAlign = "right";
      for (let i = 0; i < n; i++) {
        if (i <= 1 || i === n - 1) ctx.fillText(labels[i], ox - 5, oy + (i + 0.68) * cell);
      }
    }

    function render() {
      const lam = parseFloat(sLam.value);
      const het = parseFloat(sHet.value);
      const sig = Math.pow(10, parseFloat(sSig.value));
      const s0  = Math.pow(10, parseFloat(sS0.value));

      vLam.textContent = lam.toFixed(2);
      vHet.textContent = het.toFixed(2);
      vSig.textContent = sig.toFixed(2);
      vS0.textContent  = s0.toFixed(2);

      const muGamma = Math.log(2.0), sGamma = 0.5, sLambda = 0.25;
      const zeta = zetaTemplate.map(v => het * v);
      const zc = new Float64Array(J);
      for (let j = 0; j < J; j++) {
        for (let k = 0; k < J - 1; k++) zc[j] += H[j][k] * zeta[k];
      }

      const w = nj.map(n => n / (sig * sig));
      const wSum = w.reduce((a, b) => a + b, 0);
      const q0 = 1.0 / (s0 * s0);
      const qj = new Float64Array(J);
      let qSum = 0;
      for (let j = 0; j < J; j++) {
        qj[j] = Math.exp(-2.0 * (muGamma + lam * zc[j]));
        qSum += qj[j];
      }
      const P = q0 + qSum;
      const pi0 = q0 / P;
      const piv = Array.from(qj, v => v / P);

      const GlocConv = zeros(J + 1, J + 1);
      GlocConv[0][0] = wSum + q0;
      for (let j = 0; j < J; j++) {
        GlocConv[0][1 + j] = GlocConv[1 + j][0] = w[j];
        GlocConv[1 + j][1 + j] = w[j] + qj[j];
      }

      const Minner = zeros(J, J);
      for (let i = 0; i < J; i++) {
        for (let j = 0; j < J; j++) {
          Minner[i][j] = (i === j ? w[i] + qj[i] : 0) - (qj[i] * qj[j]) / P;
        }
      }
      const HM = matMul(HT, matMul(Minner, H));
      const GlocS2z = zeros(J, J);
      GlocS2z[0][0] = wSum + (q0 * qSum) / P;
      for (let k = 0; k < J - 1; k++) {
        let cross = 0;
        for (let j = 0; j < J; j++) cross += (w[j] + pi0 * qj[j]) * H[j][k];
        GlocS2z[0][1 + k] = GlocS2z[1 + k][0] = cross;
        for (let l = 0; l < J - 1; l++) GlocS2z[1 + k][1 + l] = HM[k][l];
      }

      const GsdConv = zeros(J + 2, J + 2);
      GsdConv[0][0] = 1.0 / (sGamma * sGamma) + 2 * J;
      let sumZ = 0, sumZ2 = 0;
      for (let j = 0; j < J; j++) { sumZ += zc[j]; sumZ2 += zc[j] * zc[j]; }
      GsdConv[0][J + 1] = GsdConv[J + 1][0] = 2 * sumZ;
      GsdConv[J + 1][J + 1] = 1.0 / (sLambda * sLambda) + 2 * sumZ2;
      for (let j = 0; j < J; j++) {
        GsdConv[0][1 + j] = GsdConv[1 + j][0] = 2 * lam;
        GsdConv[1 + j][1 + j] = 1.0 + 2 * lam * lam;
        GsdConv[1 + j][J + 1] = GsdConv[J + 1][1 + j] = 2 * lam * zc[j];
      }

      const Iell = zeros(J, J);
      for (let i = 0; i < J; i++) {
        for (let j = 0; j < J; j++) {
          Iell[i][j] = (i === j ? 2.0 - 4.0 * piv[i] : 0) + 2.0 * piv[i] * piv[j];
        }
      }
      const Jell = zeros(J, J + 1);
      for (let i = 0; i < J; i++) {
        Jell[i][0] = 1.0;
        for (let k = 0; k < J - 1; k++) Jell[i][1 + k] = lam * H[i][k];
        Jell[i][J] = zc[i];
      }
      const GsdS2z = matMul(transpose(Jell), matMul(Iell, Jell));
      const Vgam = sGamma * sGamma + (lam * lam) / J;
      GsdS2z[0][0] += 1.0 / Vgam;
      for (let k = 0; k < J - 1; k++) GsdS2z[1 + k][1 + k] += 1.0;
      GsdS2z[J][J] += 1.0 / (sLambda * sLambda) + (sGamma * sGamma - (lam * lam) / J) / (J * Vgam * Vgam);

      const mLC = precisionMetrics(GlocConv);
      const mLS = precisionMetrics(GlocS2z);
      const mSC = precisionMetrics(GsdConv);
      const mSS = precisionMetrics(GsdS2z);

      drawMiniCorr(cLocConv, mLC.R, ["α", "a₁", "a₂", "a₃", "a₄", "a₅", "a₆"]);
      drawMiniCorr(cLocS2z,  mLS.R, ["θ", "h₁", "h₂", "h₃", "h₄", "h₅"]);
      drawMiniCorr(cSdConv,  mSC.R, ["γ", "z₁", "z₂", "z₃", "z₄", "z₅", "z₆", "λ_ω"]);
      drawMiniCorr(cSdS2z,   mSS.R, ["γ_s", "ζ₁", "ζ₂", "ζ₃", "ζ₄", "ζ₅", "λ_ω"]);

      bLocConv.textContent = `(max|ρ| = ${mLC.maxCorr.toFixed(3)}, κ = ${fmtNum(mLC.cond, 1)})`;
      bLocS2z.textContent  = `(max|ρ| = ${mLS.maxCorr.toFixed(3)}, κ = ${fmtNum(mLS.cond, 1)})`;
      bSdConv.textContent  = `(max|ρ| = ${mSC.maxCorr.toFixed(3)}, MI = ${mSC.mi.toFixed(3)})`;
      bSdS2z.textContent   = `(max|ρ| = ${mSS.maxCorr < 1e-12 ? "0.000" : mSS.maxCorr.toFixed(3)}, MI = ${mSS.mi < 1e-10 ? "0.000" : mSS.mi.toFixed(3)})`;

      inspector.innerHTML =
        `<span><strong>Group counts:</strong> n = (4, 7, 12, 18, 25, 34)</span>` +
        `<span><strong>Location MI:</strong> ${mLC.mi.toFixed(2)} → ${mLS.mi.toFixed(2)} nats</span>` +
        `<span><strong>Log-SD MI:</strong> ${mSC.mi.toFixed(3)} → ${mSS.mi < 1e-10 ? "0.000 (diagonal at ζ = 0)" : mSS.mi.toFixed(3)} nats</span>`;
    }

    [sLam, sHet, sSig, sS0].forEach(el => el.addEventListener("input", render));
    window.addEventListener("resize", render);
    render();
  }

  // =========================================================================
  // FIGURE 7: Frequentist Modes & Laplace vs Bayesian Typical Set
  // =========================================================================
  function initTypicalSetEvidence() {
    const root = document.getElementById("viz-typical-set");
    const tsData = window.S2Z_TYPICAL_SET_DATA;
    if (!root || !tsData) return;

    const btns = Array.from(root.querySelectorAll("[data-ts-case]"));
    const cLeft = root.querySelector("#ts-canvas-left");
    const cRight = root.querySelector("#ts-canvas-right");
    const sLeft = root.querySelector("#ts-strip-left");
    const sRight = root.querySelector("#ts-strip-right");
    const detail = root.querySelector("#ts-detail");

    let activeCase = "eight_schools";
    try {
      const qCase = new URLSearchParams(window.location.search).get("ts_case");
      if (qCase && tsData[qCase]) {
        activeCase = qCase;
        btns.forEach(b => b.classList.toggle("active", b.getAttribute("data-ts-case") === qCase));
      }
    } catch (_) {}

    function drawDiamond(ctx, x, y, r, fill, stroke) {
      ctx.beginPath();
      ctx.moveTo(x, y - r);
      ctx.lineTo(x + r, y);
      ctx.lineTo(x, y + r);
      ctx.lineTo(x - r, y);
      ctx.closePath();
      ctx.fillStyle = fill;
      ctx.fill();
      if (stroke) {
        ctx.strokeStyle = stroke;
        ctx.lineWidth = 1.4;
        ctx.stroke();
      }
    }

    function drawIntervalBar(ctx, x0, x1, xm, y, col, label, labelAbove) {
      ctx.strokeStyle = col;
      ctx.lineWidth = 2.4;
      ctx.beginPath();
      ctx.moveTo(x0, y);
      ctx.lineTo(x1, y);
      ctx.moveTo(x0, y - 4.5);
      ctx.lineTo(x0, y + 4.5);
      ctx.moveTo(x1, y - 4.5);
      ctx.lineTo(x1, y + 4.5);
      ctx.stroke();
      ctx.fillStyle = col;
      ctx.beginPath();
      ctx.arc(xm, y, 3.6, 0, Math.PI * 2);
      ctx.fill();
      if (label) {
        ctx.font = `700 10.5px ${FONT_SANS}`;
        ctx.textAlign = "left";
        ctx.fillText(label, Math.min(x0, xm) + 2, labelAbove ? y - 8 : y + 14);
      }
    }

    function drawGrid(ctx, padL, padT, pw, ph, xTicks, yTicks) {
      ctx.strokeStyle = PAL.grid;
      ctx.lineWidth = 0.8;
      xTicks.forEach(t => {
        ctx.beginPath();
        ctx.moveTo(t.px, padT);
        ctx.lineTo(t.px, padT + ph);
        ctx.stroke();
      });
      yTicks.forEach(t => {
        ctx.beginPath();
        ctx.moveTo(padL, t.py);
        ctx.lineTo(padL + pw, t.py);
        ctx.stroke();
      });
    }

    function renderEightSchools() {
      const d = tsData.eight_schools;
      sLeft.textContent = "1D Scale: Density p(τ | y) vs Volume-Weighted p(log τ | y)";
      sRight.textContent = "School 1 (q₁, τ): CmdStan S2Z vs REML Plug-In EB";

      // Left panel
      {
        const { ctx, w, h } = setupCanvas(cLeft, 275);
        const padL = 48, padR = 16, padT = 16, padB = 40;
        const pw = w - padL - padR, ph = h - padT - padB;
        const xMax = 16.0, yMax = 1.08;
        const sx = v => padL + (v / xMax) * pw;
        const sy = v => padT + ph - (v / yMax) * ph;

        const xTicks = [0, 4, 8, 12, 16].map(v => ({ px: sx(v), label: String(v) }));
        const yTicks = [0, 0.5, 1.0].map(v => ({ py: sy(v), label: v.toFixed(1) }));
        drawGrid(ctx, padL, padT, pw, ph, xTicks, yTicks);

        // Shaded 90% typical-set band under p(log tau | y)
        ctx.fillStyle = "rgba(13, 125, 108, 0.14)";
        ctx.beginPath();
        let started = false;
        for (let i = 0; i < d.tau_x.length; i++) {
          const tx = d.tau_x[i];
          if (tx >= d.tau_ci[0] && tx <= d.tau_ci[2]) {
            if (!started) {
              ctx.moveTo(sx(tx), sy(0));
              started = true;
            }
            ctx.lineTo(sx(tx), sy(d.p_logtau[i]));
          }
        }
        ctx.lineTo(sx(d.tau_ci[2]), sy(0));
        ctx.closePath();
        ctx.fill();

        // Red dashed curve: p(tau | y) peaking at tau = 0
        ctx.strokeStyle = PAL.red;
        ctx.lineWidth = 2.1;
        ctx.setLineDash([5, 4]);
        ctx.beginPath();
        d.tau_x.forEach((tx, i) => {
          if (i === 0) ctx.moveTo(sx(tx), sy(d.p_tau[i]));
          else ctx.lineTo(sx(tx), sy(d.p_tau[i]));
        });
        ctx.stroke();
        ctx.setLineDash([]);

        // Teal solid curve: volume-weighted p(log tau | y) = tau * p(tau | y)
        ctx.strokeStyle = PAL.teal;
        ctx.lineWidth = 2.4;
        ctx.beginPath();
        d.tau_x.forEach((tx, i) => {
          if (i === 0) ctx.moveTo(sx(tx), sy(d.p_logtau[i]));
          else ctx.lineTo(sx(tx), sy(d.p_logtau[i]));
        });
        ctx.stroke();

        // Red pin at tau_REML = tau_MLE = 0
        drawDiamond(ctx, sx(0.05), sy(1.0), 5.5, PAL.red, "#fff");

        // Teal vertical marker at E[tau | y] = 3.60
        ctx.strokeStyle = PAL.teal;
        ctx.lineWidth = 1.3;
        ctx.setLineDash([3, 3]);
        ctx.beginPath();
        ctx.moveTo(sx(d.tau_mean), padT + 6);
        ctx.lineTo(sx(d.tau_mean), padT + ph);
        ctx.stroke();
        ctx.setLineDash([]);

        drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, "Between-school SD τ", "Scaled density", h);

        // Clean legend top-right
        const lx = padL + pw - 196, ly = padT + 14;
        ctx.fillStyle = "rgba(250,251,252,0.90)";
        ctx.fillRect(lx - 6, ly - 11, 198, 52);
        ctx.strokeStyle = PAL.grid;
        ctx.strokeRect(lx - 6, ly - 11, 198, 52);

        ctx.strokeStyle = PAL.red; ctx.lineWidth = 2.0; ctx.setLineDash([5, 3]);
        ctx.beginPath(); ctx.moveTo(lx, ly - 3); ctx.lineTo(lx + 18, ly - 3); ctx.stroke();
        ctx.setLineDash([]);
        ctx.fillStyle = PAL.text; ctx.font = `10.5px ${FONT_SANS}`; ctx.textAlign = "left";
        ctx.fillText("p(τ | y) & REML mode (τ̂ = 0)", lx + 24, ly);

        ctx.strokeStyle = PAL.teal; ctx.lineWidth = 2.3;
        ctx.beginPath(); ctx.moveTo(lx, ly + 15); ctx.lineTo(lx + 18, ly + 15); ctx.stroke();
        ctx.fillText(`τ p(τ | y) typical set (E[τ]=${d.tau_mean})`, lx + 24, ly + 18);

        ctx.fillStyle = PAL.textLight; ctx.font = `10px ${FONT_SANS}`;
        ctx.fillText(`Only ${(100 * d.prob_lt_01).toFixed(1)}% mass at τ < 0.1`, lx + 24, ly + 34);
      }

      // Right panel: (q1, tau) scatter vs REML EB plug-in
      {
        const { ctx, w, h } = setupCanvas(cRight, 275);
        const padL = 46, padR = 16, padT = 16, padB = 40;
        const pw = w - padL - padR, ph = h - padT - padB;
        const xMin = -12, xMax = 34, yMin = -2.2, yMax = 18.5;
        const sx = v => padL + ((v - xMin) / (xMax - xMin)) * pw;
        const sy = v => padT + ph - ((v - yMin) / (yMax - yMin)) * ph;

        const xTicks = [-10, 0, 10, 20, 30].map(v => ({ px: sx(v), label: String(v) }));
        const yTicks = [0, 5, 10, 15].map(v => ({ py: sy(v), label: String(v) }));
        drawGrid(ctx, padL, padT, pw, ph, xTicks, yTicks);

        // Red boundary floor at tau = 0
        ctx.strokeStyle = "rgba(203, 36, 49, 0.45)";
        ctx.lineWidth = 1.2;
        ctx.setLineDash([4, 3]);
        ctx.beginPath();
        ctx.moveTo(padL, sy(0));
        ctx.lineTo(padL + pw, sy(0));
        ctx.stroke();
        ctx.setLineDash([]);

        // CmdStan non_centered_s2z draws
        ctx.fillStyle = "rgba(13, 125, 108, 0.46)";
        for (let i = 0; i < d.draws_q1.length; i++) {
          const qv = d.draws_q1[i], tv = d.draws_tau[i];
          if (qv < xMin || qv > xMax || tv > yMax) continue;
          ctx.beginPath();
          ctx.arc(sx(qv), sy(tv), 2.5, 0, Math.PI * 2);
          ctx.fill();
        }

        // Bayesian 90% q1 interval bar near top
        drawIntervalBar(
          ctx, sx(d.bayes_q1_ci[0]), sx(d.bayes_q1_ci[2]), sx(d.bayes_q1_mean),
          padT + 16, PAL.teal,
          `CmdStan S2Z 90%: [${d.bayes_q1_ci[0]}, ${d.bayes_q1_ci[2]}]`, false
        );

        // Frequentist REML plug-in EB 90% bar on tau = 0 floor
        drawIntervalBar(
          ctx, sx(d.eb_q1_ci[0]), sx(d.eb_q1_ci[1]), sx(d.eb_q1),
          sy(0), PAL.red, null, true
        );
        drawDiamond(ctx, sx(d.eb_q1), sy(0), 5.5, PAL.red, "#fff");
        ctx.fillStyle = PAL.red;
        ctx.font = `700 10.5px ${FONT_SANS}`;
        ctx.textAlign = "center";
        ctx.fillText(`REML/EB (τ̂=0): ${d.eb_q1} [${d.eb_q1_ci[0]}, ${d.eb_q1_ci[1]}]`, sx(11.0), sy(0) + 15);

        drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, "School 1 effect q₁ (y₁ = 28 ± 15)", "Between-school SD τ", h);
      }

      detail.innerHTML =
        `<span><strong>Frequentist (stats::optimize REML/MLE):</strong> Cochran Q = 4.71 (df = 7) → τ̂ = 0.000; School 1 EB = 7.69 [0.99, 14.38]</span>` +
        `<span><strong>Bayesian (CmdStan 2.40.0 non_centered_s2z, 0 div):</strong> E[τ|y] = 3.60, 90% τ ∈ [0.24, 9.84]; School 1 = 6.12 [−1.55, 15.82]</span>`;
    }

    function renderMixedJ9() {
      const d = tsData.mixed_j9;
      sLeft.textContent = "Sparse Group 5 (n₅ = 1): lmer Plug-In EB vs CmdStan partial_s2z";
      sRight.textContent = "Joint (α₅, τ) Draws: CmdStan partial_s2z vs lmer ML / REML";

      // Left panel: Group 5 marginal posterior vs lmer plug-in EB Gaussian
      {
        const { ctx, w, h } = setupCanvas(cLeft, 275);
        const padL = 48, padR = 16, padT = 16, padB = 40;
        const pw = w - padL - padR, ph = h - padT - padB;
        const xMin = -4.5, xMax = 8.5;
        const yMax = Math.max(...d.dens_eb) * 1.12;
        const sx = v => padL + ((v - xMin) / (xMax - xMin)) * pw;
        const sy = v => padT + ph - (v / yMax) * ph;

        const xTicks = [-4, -2, 0, 2, 4, 6, 8].map(v => ({ px: sx(v), label: String(v) }));
        const yTicks = [0, 0.3, 0.6].map(v => ({ py: sy(v), label: v.toFixed(1) }));
        drawGrid(ctx, padL, padT, pw, ph, xTicks, yTicks);

        // Teal shaded CmdStan partial_s2z density
        ctx.fillStyle = "rgba(13, 125, 108, 0.18)";
        ctx.beginPath();
        ctx.moveTo(sx(d.g5_grid[0]), sy(0));
        d.g5_grid.forEach((gx, i) => ctx.lineTo(sx(gx), sy(d.dens_bayes[i])));
        ctx.lineTo(sx(d.g5_grid[d.g5_grid.length - 1]), sy(0));
        ctx.closePath();
        ctx.fill();

        ctx.strokeStyle = PAL.teal;
        ctx.lineWidth = 2.4;
        ctx.beginPath();
        d.g5_grid.forEach((gx, i) => {
          if (i === 0) ctx.moveTo(sx(gx), sy(d.dens_bayes[i]));
          else ctx.lineTo(sx(gx), sy(d.dens_bayes[i]));
        });
        ctx.stroke();

        // Red dashed lmer plug-in EB bell curve (narrow spike!)
        ctx.strokeStyle = PAL.red;
        ctx.lineWidth = 2.1;
        ctx.setLineDash([5, 4]);
        ctx.beginPath();
        d.g5_grid.forEach((gx, i) => {
          if (i === 0) ctx.moveTo(sx(gx), sy(d.dens_eb[i]));
          else ctx.lineTo(sx(gx), sy(d.dens_eb[i]));
        });
        ctx.stroke();
        ctx.setLineDash([]);

        drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, "Group 5 intercept α₅ (n₅ = 1, y₅ = −6.69)", "Posterior / EB density", h);

        const lx = padL + 8, ly = padT + 14;
        ctx.fillStyle = "rgba(250,251,252,0.92)";
        ctx.fillRect(lx - 4, ly - 11, 206, 38);
        ctx.strokeStyle = PAL.grid;
        ctx.strokeRect(lx - 4, ly - 11, 206, 38);

        ctx.strokeStyle = PAL.red; ctx.lineWidth = 2.0; ctx.setLineDash([5, 3]);
        ctx.beginPath(); ctx.moveTo(lx, ly - 3); ctx.lineTo(lx + 16, ly - 3); ctx.stroke();
        ctx.setLineDash([]);
        ctx.fillStyle = PAL.text; ctx.font = `10.5px ${FONT_SANS}`; ctx.textAlign = "left";
        ctx.fillText(`lmer EB 90%: [${d.eb_ci[0]}, ${d.eb_ci[1]}]`, lx + 22, ly);

        ctx.strokeStyle = PAL.teal; ctx.lineWidth = 2.3;
        ctx.beginPath(); ctx.moveTo(lx, ly + 15); ctx.lineTo(lx + 16, ly + 15); ctx.stroke();
        ctx.fillText(`partial_s2z 90%: [${d.bayes_g5_ci[0]}, ${d.bayes_g5_ci[2]}]`, lx + 22, ly + 18);
      }

      // Right panel: (alpha_5, tau) scatter vs lmer ML=0 and REML=0.374
      {
        const { ctx, w, h } = setupCanvas(cRight, 275);
        const padL = 46, padR = 16, padT = 16, padB = 40;
        const pw = w - padL - padR, ph = h - padT - padB;
        const xMin = -4.5, xMax = 9.4, yMin = -0.35, yMax = 4.6;
        const sx = v => padL + ((v - xMin) / (xMax - xMin)) * pw;
        const sy = v => padT + ph - ((v - yMin) / (yMax - yMin)) * ph;

        const xTicks = [-4, -2, 0, 2, 4, 6, 8].map(v => ({ px: sx(v), label: String(v) }));
        const yTicks = [0, 1, 2, 3, 4].map(v => ({ py: sy(v), label: String(v) }));
        drawGrid(ctx, padL, padT, pw, ph, xTicks, yTicks);

        // CmdStan partial_s2z draws
        ctx.fillStyle = "rgba(13, 125, 108, 0.45)";
        for (let i = 0; i < d.draws_g5.length; i++) {
          const gv = d.draws_g5[i], tv = d.draws_tau[i];
          if (gv < xMin || gv > xMax || tv > yMax) continue;
          ctx.beginPath();
          ctx.arc(sx(gv), sy(tv), 2.5, 0, Math.PI * 2);
          ctx.fill();
        }

        // lmer REML 90% profile CI on tau (vertical red bar) + EB horizontal bar
        ctx.strokeStyle = PAL.red;
        ctx.lineWidth = 2.2;
        ctx.beginPath();
        ctx.moveTo(sx(d.blup_g5), sy(d.lmer_prof_ci[0]));
        ctx.lineTo(sx(d.blup_g5), sy(d.lmer_prof_ci[1]));
        ctx.moveTo(sx(d.eb_ci[0]), sy(d.lmer_reml_tau));
        ctx.lineTo(sx(d.eb_ci[1]), sy(d.lmer_reml_tau));
        ctx.stroke();

        drawDiamond(ctx, sx(d.blup_g5), sy(d.lmer_reml_tau), 5.5, PAL.red, "#fff");
        drawDiamond(ctx, sx(2.63), sy(0.0), 4.8, PAL.gold, "#fff");

        ctx.fillStyle = PAL.red;
        ctx.font = `700 10.5px ${FONT_SANS}`;
        ctx.textAlign = "left";
        ctx.fillText(`lmer REML (τ̂ = ${d.lmer_reml_tau})`, sx(d.eb_ci[1]) + 6, sy(d.lmer_reml_tau) + 3);
        ctx.fillStyle = PAL.gold;
        ctx.fillText("lmer ML: τ̂ = 0 (singular)", sx(2.63) + 7, sy(0) + 4);

        drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, "Group 5 intercept α₅", "Between-group SD τ", h);
      }

      detail.innerHTML =
        `<span><strong>lme4::lmer 2.0.6 (Section 4.3, J = 9):</strong> ML τ̂ = 0.000 (singular); REML τ̂ = 0.374 (90% prof [0, 1.19]), α₅ EB = 2.62 [1.69, 3.54]</span>` +
        `<span><strong>CmdStan 2.40.0 partial_s2z (0 div):</strong> E[τ|y] = 1.26 [0.10, 3.42]; α₅ = 2.45 [−0.64, 5.14] (3.1× wider)</span>`;
    }

    function renderVaryingSlopes() {
      const d = tsData.varying_slopes;
      sLeft.textContent = `100 lme4::lmer REML Fits (ρ_true = −0.50): ${d.n_singular}/100 Singular`;
      sRight.textContent = "Seed 1002 Joint (τ_slope, ρ): CmdStan S2Z vs lmer Wall";

      // Left panel: Histogram of 100 lmer REML correlation estimates vs CmdStan density
      {
        const { ctx, w, h } = setupCanvas(cLeft, 275);
        const padL = 46, padR = 16, padT = 16, padB = 40;
        const pw = w - padL - padR, ph = h - padT - padB;
        const nBins = 16;
        const counts = new Array(nBins).fill(0);
        const singCounts = new Array(nBins).fill(0);
        d.lmer_cors.forEach((c, idx) => {
          let b = Math.floor(((c + 1.0) / 2.0) * nBins);
          if (b < 0) b = 0;
          if (b >= nBins) b = nBins - 1;
          counts[b]++;
          if (d.lmer_sing[idx]) singCounts[b]++;
        });
        const yMax = Math.max(30, Math.max(...counts) + 4);
        const sx = v => padL + ((v + 1.0) / 2.0) * pw;
        const sy = v => padT + ph - (v / yMax) * ph;

        const xTicks = [-1.0, -0.5, 0.0, 0.5, 1.0].map(v => ({ px: sx(v), label: v.toFixed(1) }));
        const yTicks = [0, 10, 20, 30].map(v => ({ py: sy(v), label: String(v) }));
        drawGrid(ctx, padL, padT, pw, ph, xTicks, yTicks);

        const bw = pw / nBins;
        for (let b = 0; b < nBins; b++) {
          if (counts[b] === 0) continue;
          const bx = padL + b * bw + 1;
          const totH = ph - (sy(counts[b]) - padT);
          const singH = ph - (sy(singCounts[b]) - padT);
          ctx.fillStyle = "rgba(106, 115, 125, 0.42)";
          ctx.fillRect(bx, sy(counts[b]), bw - 2, totH);
          if (singCounts[b] > 0) {
            ctx.fillStyle = PAL.red;
            ctx.fillRect(bx, sy(singCounts[b]), bw - 2, singH);
          }
        }

        // Overlay scaled CmdStan S2Z density p(rho | y) from seed 1002
        const maxD = Math.max(...d.rho_dens);
        const scaleD = (yMax * 0.62) / maxD;
        ctx.strokeStyle = PAL.teal;
        ctx.lineWidth = 2.4;
        ctx.beginPath();
        d.rho_grid.forEach((rx, i) => {
          const py = sy(d.rho_dens[i] * scaleD);
          if (i === 0) ctx.moveTo(sx(rx), py);
          else ctx.lineTo(sx(rx), py);
        });
        ctx.stroke();

        // Blue dashed line at true rho = -0.50
        ctx.strokeStyle = PAL.blue;
        ctx.lineWidth = 1.5;
        ctx.setLineDash([4, 3]);
        ctx.beginPath();
        ctx.moveTo(sx(d.true_rho), padT);
        ctx.lineTo(sx(d.true_rho), padT + ph);
        ctx.stroke();
        ctx.setLineDash([]);

        drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, "Intercept–slope correlation ρ", "lmer replications (of 100)", h);

        const lx = padL + pw - 210, ly = padT + 14;
        ctx.fillStyle = "rgba(250,251,252,0.92)";
        ctx.fillRect(lx - 4, ly - 11, 206, 52);
        ctx.strokeStyle = PAL.grid;
        ctx.strokeRect(lx - 4, ly - 11, 206, 52);

        ctx.fillStyle = PAL.red; ctx.fillRect(lx, ly - 8, 12, 9);
        ctx.fillStyle = PAL.text; ctx.font = `10.5px ${FONT_SANS}`; ctx.textAlign = "left";
        ctx.fillText(`lmer singular fits (${d.n_singular}/100 runs)`, lx + 18, ly);

        ctx.strokeStyle = PAL.teal; ctx.lineWidth = 2.3;
        ctx.beginPath(); ctx.moveTo(lx, ly + 13); ctx.lineTo(lx + 14, ly + 13); ctx.stroke();
        ctx.fillText("CmdStan S2Z p(ρ | y) (Seed 1002)", lx + 18, ly + 16);

        ctx.strokeStyle = PAL.blue; ctx.lineWidth = 1.5; ctx.setLineDash([4, 3]);
        ctx.beginPath(); ctx.moveTo(lx, ly + 30); ctx.lineTo(lx + 14, ly + 30); ctx.stroke();
        ctx.setLineDash([]);
        ctx.fillText("True data-generating ρ = −0.50", lx + 18, ly + 33);
      }

      // Right panel: Seed 1002 (tau_slope, rho) CmdStan draws vs lmer -1.000 floor
      {
        const { ctx, w, h } = setupCanvas(cRight, 275);
        const padL = 46, padR = 16, padT = 16, padB = 40;
        const pw = w - padL - padR, ph = h - padT - padB;
        const xMin = 0.0, xMax = 1.25, yMin = -1.24, yMax = 1.08;
        const sx = v => padL + ((v - xMin) / (xMax - xMin)) * pw;
        const sy = v => padT + ph - ((v - yMin) / (yMax - yMin)) * ph;

        const xTicks = [0.0, 0.3, 0.6, 0.9, 1.2].map(v => ({ px: sx(v), label: v.toFixed(1) }));
        const yTicks = [-1.0, -0.5, 0.0, 0.5, 1.0].map(v => ({ py: sy(v), label: v.toFixed(1) }));
        drawGrid(ctx, padL, padT, pw, ph, xTicks, yTicks);

        // Singular walls rho = +-1
        ctx.strokeStyle = "rgba(203, 36, 49, 0.50)";
        ctx.lineWidth = 1.2;
        ctx.setLineDash([4, 3]);
        [1.0, -1.0].forEach(wall => {
          ctx.beginPath();
          ctx.moveTo(padL, sy(wall));
          ctx.lineTo(padL + pw, sy(wall));
          ctx.stroke();
        });
        ctx.setLineDash([]);

        // CmdStan S2Z draws
        ctx.fillStyle = "rgba(13, 125, 108, 0.46)";
        for (let i = 0; i < d.draws_tau_slp.length; i++) {
          const tx = d.draws_tau_slp[i], rv = d.draws_rho[i];
          if (tx > xMax) continue;
          ctx.beginPath();
          ctx.arc(sx(tx), sy(rv), 2.5, 0, Math.PI * 2);
          ctx.fill();
        }

        // True value blue crosshair (0.40, -0.50)
        const tx0 = sx(d.true_tau_slp), ty0 = sy(d.true_rho);
        ctx.strokeStyle = PAL.blue;
        ctx.lineWidth = 2.0;
        ctx.beginPath();
        ctx.moveTo(tx0 - 6.5, ty0); ctx.lineTo(tx0 + 6.5, ty0);
        ctx.moveTo(tx0, ty0 - 6.5); ctx.lineTo(tx0, ty0 + 6.5);
        ctx.stroke();
        ctx.fillStyle = PAL.blue;
        ctx.font = `700 10.5px ${FONT_SANS}`;
        ctx.textAlign = "left";
        ctx.fillText("Truth (0.40, −0.50)", sx(0.76), sy(0.84));
        ctx.strokeStyle = "rgba(3, 102, 214, 0.55)";
        ctx.lineWidth = 1.0;
        ctx.beginPath();
        ctx.moveTo(sx(0.75), sy(0.80));
        ctx.lineTo(tx0 + 6, ty0 + 4);
        ctx.stroke();

        // lmer singular estimate at (0.432, -1.000)
        const lmerT = d.lmer_seed_tau_slp !== undefined ? d.lmer_seed_tau_slp : d.lmer_1001_tau_slp;
        const lmerR = d.lmer_seed_rho !== undefined ? d.lmer_seed_rho : d.lmer_1001_rho;
        drawDiamond(ctx, sx(lmerT), sy(lmerR), 5.8, PAL.red, "#fff");
        ctx.fillStyle = PAL.red;
        ctx.font = `700 10.5px ${FONT_SANS}`;
        ctx.textAlign = "center";
        ctx.fillText("lmer REML: ρ̂ = −1.000 (singular)", sx(0.62), sy(-1.0) + 15);

        drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, "Random-slope SD τ_slope", "Correlation ρ", h);
      }

      detail.innerHTML =
        `<span><strong>lme4::lmer 2.0.6 (J = 10, REML):</strong> Singular boundary fit in 46/100 runs; Seed 1002 hits ρ̂ = −1.000, τ̂_slp = 0.432 (true ρ = −0.50)</span>` +
        `<span><strong>CmdStan 2.40.0 non_centered_s2z (0 div):</strong> Interior typical set E[ρ|y] = ${d.bayes_rho_mean.toFixed(2)}, 90% ρ ∈ [${d.bayes_rho_ci[0].toFixed(2)}, +${d.bayes_rho_ci[2].toFixed(2)}]</span>`;
    }

    function renderBinaryGlm() {
      const d = tsData.binary_glm;
      sLeft.textContent = "Small-Cluster Binary Integrand: Exact Skewed Curve vs Laplace";
      sRight.textContent = "30 Replications (J = 100, n_j = 3): glmer Laplace vs Exact AGHQ";

      // Left panel: Skewed cluster integrand vs Laplace bell curve
      {
        const { ctx, w, h } = setupCanvas(cLeft, 275);
        const padL = 48, padR = 16, padT = 16, padB = 40;
        const pw = w - padL - padR, ph = h - padT - padB;
        const xMin = d.a_grid[0], xMax = d.a_grid[d.a_grid.length - 1], yMax = 1.08;
        const sx = v => padL + ((v - xMin) / (xMax - xMin)) * pw;
        const sy = v => padT + ph - (v / yMax) * ph;

        const xTicks = [-2, 0, 2, 4, 6].map(v => ({ px: sx(v), label: String(v) }));
        const yTicks = [0, 0.5, 1.0].map(v => ({ py: sy(v), label: v.toFixed(1) }));
        drawGrid(ctx, padL, padT, pw, ph, xTicks, yTicks);

        // Teal shaded exact integrand
        ctx.fillStyle = "rgba(13, 125, 108, 0.16)";
        ctx.beginPath();
        ctx.moveTo(sx(d.a_grid[0]), sy(0));
        d.a_grid.forEach((ax, i) => ctx.lineTo(sx(ax), sy(d.g_exact[i])));
        ctx.lineTo(sx(d.a_grid[d.a_grid.length - 1]), sy(0));
        ctx.closePath();
        ctx.fill();

        ctx.strokeStyle = PAL.teal;
        ctx.lineWidth = 2.4;
        ctx.beginPath();
        d.a_grid.forEach((ax, i) => {
          if (i === 0) ctx.moveTo(sx(ax), sy(d.g_exact[i]));
          else ctx.lineTo(sx(ax), sy(d.g_exact[i]));
        });
        ctx.stroke();

        // Red dashed Laplace Gaussian curve
        ctx.strokeStyle = PAL.red;
        ctx.lineWidth = 2.1;
        ctx.setLineDash([5, 4]);
        ctx.beginPath();
        d.a_grid.forEach((ax, i) => {
          if (i === 0) ctx.moveTo(sx(ax), sy(d.g_lap[i]));
          else ctx.lineTo(sx(ax), sy(d.g_lap[i]));
        });
        ctx.stroke();
        ctx.setLineDash([]);

        // Mode a_hat vs exact mean E[a | y]
        ctx.strokeStyle = PAL.red;
        ctx.lineWidth = 1.2;
        ctx.beginPath();
        ctx.moveTo(sx(d.a_hat), sy(1.0));
        ctx.lineTo(sx(d.a_hat), sy(0));
        ctx.stroke();

        ctx.strokeStyle = PAL.teal;
        ctx.lineWidth = 1.4;
        ctx.setLineDash([3, 3]);
        ctx.beginPath();
        ctx.moveTo(sx(d.a_mean_exact), padT + 10);
        ctx.lineTo(sx(d.a_mean_exact), sy(0));
        ctx.stroke();
        ctx.setLineDash([]);

        drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, "Cluster random effect a_j (log-odds)", "Scaled p(y_j | a_j) p(a_j | τ)", h);

        const lx = padL + 8, ly = padT + 14;
        ctx.fillStyle = "rgba(250,251,252,0.92)";
        ctx.fillRect(lx - 4, ly - 11, 188, 38);
        ctx.strokeStyle = PAL.grid;
        ctx.strokeRect(lx - 4, ly - 11, 188, 38);

        ctx.strokeStyle = PAL.teal; ctx.lineWidth = 2.3;
        ctx.beginPath(); ctx.moveTo(lx, ly - 3); ctx.lineTo(lx + 16, ly - 3); ctx.stroke();
        ctx.fillStyle = PAL.text; ctx.font = `10.5px ${FONT_SANS}`; ctx.textAlign = "left";
        ctx.fillText(`Exact skewed (E[a]=${d.a_mean_exact.toFixed(2)})`, lx + 22, ly);

        ctx.strokeStyle = PAL.red; ctx.lineWidth = 2.0; ctx.setLineDash([5, 3]);
        ctx.beginPath(); ctx.moveTo(lx, ly + 15); ctx.lineTo(lx + 16, ly + 15); ctx.stroke();
        ctx.setLineDash([]);
        ctx.fillText(`Laplace bell (â=${d.a_hat.toFixed(2)})`, lx + 22, ly + 18);
      }

      // Right panel: 30-rep paired comparison Laplace (nAGQ=1) vs Exact AGHQ (nAGQ=25) + Seed 4001 CmdStan CI
      {
        const { ctx, w, h } = setupCanvas(cRight, 275);
        const padL = 48, padR = 16, padT = 16, padB = 40;
        const pw = w - padL - padR, ph = h - padT - padB;
        const lo = 0.20, hi = 2.05;
        const sx = v => padL + ((v - lo) / (hi - lo)) * pw;
        const sy = v => padT + ph - ((v - lo) / (hi - lo)) * ph;

        const ticks = [0.4, 0.8, 1.2, 1.6, 2.0];
        const xTicks = ticks.map(v => ({ px: sx(v), label: v.toFixed(1) }));
        const yTicks = ticks.map(v => ({ py: sy(v), label: v.toFixed(1) }));
        drawGrid(ctx, padL, padT, pw, ph, xTicks, yTicks);

        // 45-degree parity line y = x
        ctx.strokeStyle = PAL.textLight;
        ctx.lineWidth = 1.2;
        ctx.setLineDash([4, 4]);
        ctx.beginPath();
        ctx.moveTo(sx(lo), sy(lo));
        ctx.lineTo(sx(hi), sy(hi));
        ctx.stroke();
        ctx.setLineDash([]);

        // CmdStan S2Z 90% posterior interval on Seed 4001 at x = seed4001_agq
        const x4001 = sx(d.seed4001_agq);
        ctx.strokeStyle = PAL.teal;
        ctx.lineWidth = 2.6;
        ctx.beginPath();
        ctx.moveTo(x4001, sy(d.seed4001_bayes_ci[0]));
        ctx.lineTo(x4001, sy(d.seed4001_bayes_ci[2]));
        ctx.moveTo(x4001 - 4.5, sy(d.seed4001_bayes_ci[0]));
        ctx.lineTo(x4001 + 4.5, sy(d.seed4001_bayes_ci[0]));
        ctx.moveTo(x4001 - 4.5, sy(d.seed4001_bayes_ci[2]));
        ctx.lineTo(x4001 + 4.5, sy(d.seed4001_bayes_ci[2]));
        ctx.stroke();
        ctx.fillStyle = PAL.teal;
        ctx.beginPath();
        ctx.arc(x4001, sy(d.seed4001_bayes_mean), 4.0, 0, Math.PI * 2);
        ctx.fill();

        // 30 paired glmer points (Laplace < AGHQ in 28/30 runs!)
        for (let i = 0; i < d.agq_taus.length; i++) {
          const ax = d.agq_taus[i], ly = d.lap_taus[i];
          if (ax < lo || ly < lo) continue;
          ctx.fillStyle = "rgba(203, 36, 49, 0.72)";
          ctx.beginPath();
          ctx.arc(sx(ax), sy(ly), 3.4, 0, Math.PI * 2);
          ctx.fill();
        }
        drawDiamond(ctx, sx(d.seed4001_agq), sy(d.seed4001_lap), 5.4, PAL.red, "#fff");

        ctx.fillStyle = PAL.red;
        ctx.font = `700 10.5px ${FONT_SANS}`;
        ctx.textAlign = "left";
        ctx.fillText("28/30 Laplace τ̂ below AGHQ", sx(0.96), sy(0.50));
        ctx.fillStyle = PAL.teal;
        ctx.fillText(`Seed 4001 S2Z 90%: [${d.seed4001_bayes_ci[0].toFixed(2)}, ${d.seed4001_bayes_ci[2].toFixed(2)}]`, sx(0.28), sy(1.82));

        drawBlogAxes(ctx, padL, padT, pw, ph, xTicks, yTicks, "Exact marginal MLE τ̂ (glmer nAGQ = 25)", "Laplace τ̂ (glmer nAGQ = 1)", h);
      }

      detail.innerHTML =
        `<span><strong>lme4::glmer 2.0.6 (nAGQ = 1 Laplace):</strong> τ̂_Laplace < τ̂_AGHQ25 in 28/30 runs (median 0.916 vs 1.039); nAGQ > 1 unsupported for slopes/crossed</span>` +
        `<span><strong>Seed 4001:</strong> glmer Laplace τ̂ = 0.822 vs CmdStan 2.40.0 S2Z (0 div) E[τ|y] = 0.929, 90% [0.30, 1.51]</span>`;
    }

    function render() {
      if (activeCase === "eight_schools") renderEightSchools();
      else if (activeCase === "mixed_j9") renderMixedJ9();
      else if (activeCase === "varying_slopes") renderVaryingSlopes();
      else renderBinaryGlm();
    }

    btns.forEach(btn => {
      btn.addEventListener("click", () => {
        btns.forEach(b => b.classList.remove("active"));
        btn.classList.add("active");
        activeCase = btn.getAttribute("data-ts-case");
        render();
      });
    });

    window.addEventListener("resize", render);
    render();
  }

  document.addEventListener("DOMContentLoaded", function () {
    initRidgeGeometry();
    initSixHeatmaps();
    initRegimeCrossover();
    initBrmsLoewner();
    initBrmsBakeoff();
    initVaryingSds();
    initTypicalSetEvidence();
  });
})();
