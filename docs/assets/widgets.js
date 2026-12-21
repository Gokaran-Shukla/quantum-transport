/* Topic widgets for Quantum Transport Mastery: one function per ":::widget name args" block.
 * Each receives (element, argString). All physics is computed in the page (no server). */
(function () {
  "use strict";
  const W = (window.QWidgets = window.QWidgets || {});
  const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
  const css = (v) => getComputedStyle(document.documentElement).getPropertyValue(v).trim();
  const PI = Math.PI;
  const COLORS = ["#3b6fd8", "#e2552e", "#2aa36b", "#9b59b6", "#d6a21a", "#16a2b8", "#c2185b"];
  function head(el, title, sub) {
    el.innerHTML = `<div class="w-head"><span class="w-tag">Interactive</span><b>${title}</b></div>${sub ? `<div class="muted small">${sub}</div>` : ""}<div class="w-body"></div>`;
    return el.querySelector(".w-body");
  }
  function canvas(parent, w, h) {
    const c = document.createElement("canvas"); c.className = "w-canvas"; c.style.maxWidth = w + "px"; c.style.aspectRatio = `${w} / ${h}`;
    parent.appendChild(c);
    const ctx = c.getContext("2d");
    const fit = () => { const dpr = window.devicePixelRatio || 1, cw = c.clientWidth || w; c.width = cw * dpr; c.height = (cw * h / w) * dpr; ctx.setTransform(dpr * cw / w, 0, 0, dpr * cw / w, 0, 0); };
    fit();
    return { c, ctx, fit, w, h };
  }
  function bars(values, labels, opts = {}) {
    const max = opts.max || Math.max(...values, 1e-9);
    return `<div class="cm-hist">${values.map((v, i) => `<div class="hb"><div class="hb-col"><div class="hb-bar" style="height:${(v / max) * 100}%;${opts.color ? "background:" + opts.color : ""}"></div></div><div class="hb-v">${opts.fmt ? opts.fmt(v) : (v * 100).toFixed(1) + "%"}</div><div class="hb-k">${labels[i]}</div></div>`).join("")}</div>`;
  }
  /* sliders: defs = [[key, label, min, max, step, value, fmt?], ...]; returns {get(), el} */
  function sliders(parent, defs, onchange) {
    const box = document.createElement("div"); box.className = "w-sliders";
    defs.forEach(([k, lab, mn, mx, st, val]) => {
      const r = document.createElement("div"); r.className = "w-row";
      r.innerHTML = `<span class="w-lab">${lab}</span><input type="range" data-k="${k}" min="${mn}" max="${mx}" step="${st}" value="${val}"><span class="w-val" data-v="${k}"></span>`;
      box.appendChild(r);
    });
    parent.appendChild(box);
    const get = () => { const o = {}; box.querySelectorAll("input").forEach((i) => (o[i.dataset.k] = +i.value)); return o; };
    const show = () => { const v = get(); defs.forEach(([k, , , , st, , fmt]) => { box.querySelector(`[data-v="${k}"]`).textContent = fmt ? fmt(v[k]) : (+v[k]).toFixed(Math.max(0, -Math.floor(Math.log10(+st || 1)))); }); };
    box.querySelectorAll("input").forEach((i) => i.addEventListener("input", () => { show(); onchange(); }));
    show();
    return { get, box, set: (k, v) => { box.querySelector(`[data-k="${k}"]`).value = v; show(); } };
  }
  /* line plot.  spec = {xlim:[a,b], ylim:[c,d], xlabel, ylabel, series:[{x:[],y:[],color,dash,width,label,fill,points}], vlines:[{x,color,label}], hlines, logy} */
  function plot(cv, spec) {
    const c = cv.ctx, Wd = cv.w, Ht = cv.h, L = 56, R = 12, T = 14, B = 34;
    const ink = css("--ink") || "#222", muted = css("--muted") || "#888", line = css("--line") || "#ddd";
    c.clearRect(0, 0, Wd, Ht);
    const [x0, x1] = spec.xlim, [y0, y1] = spec.ylim;
    const ly = spec.logy;
    const fy = (y) => (ly ? Math.log10(Math.max(y, 1e-300)) : y);
    const Y0 = fy(y0), Y1 = fy(y1);
    const px = (x) => L + ((x - x0) / (x1 - x0)) * (Wd - L - R);
    const py = (y) => T + (1 - (fy(y) - Y0) / (Y1 - Y0)) * (Ht - T - B);
    c.strokeStyle = line; c.lineWidth = 1; c.font = "11px system-ui"; c.fillStyle = muted;
    const nice = (a, b, n) => { const span = b - a, st = Math.pow(10, Math.floor(Math.log10(span / n))); const m = span / st / n; const step = st * (m > 5 ? 10 : m > 2 ? 5 : m > 1 ? 2 : 1); const out = []; for (let v = Math.ceil(a / step) * step; v <= b + 1e-9 * step; v += step) out.push(+v.toFixed(10)); return out; };
    const fmt = (v) => (Math.abs(v) >= 1e4 || (Math.abs(v) < 1e-3 && v !== 0) ? v.toExponential(0) : +v.toPrecision(4) + "");
    nice(x0, x1, 6).forEach((v) => { c.beginPath(); c.moveTo(px(v), T); c.lineTo(px(v), Ht - B); c.stroke(); c.fillText(fmt(v), px(v) - 10, Ht - B + 14); });
    c.textAlign = "right";
    if (ly) { for (let e = Math.ceil(Y0); e <= Y1; e++) { c.beginPath(); c.moveTo(L, py(10 ** e)); c.lineTo(Wd - R, py(10 ** e)); c.stroke(); c.fillText("1e" + e, L - 4, py(10 ** e) + 4); } }
    else nice(y0, y1, 5).forEach((v) => { c.beginPath(); c.moveTo(L, py(v)); c.lineTo(Wd - R, py(v)); c.stroke(); c.fillText(fmt(v), L - 4, py(v) + 4); });
    c.textAlign = "left";
    c.strokeStyle = ink; c.beginPath(); c.moveTo(L, T); c.lineTo(L, Ht - B); c.lineTo(Wd - R, Ht - B); c.stroke();
    c.fillStyle = ink; c.font = "12px system-ui";
    if (spec.xlabel) c.fillText(spec.xlabel, (L + Wd - R) / 2 - c.measureText(spec.xlabel).width / 2, Ht - 6);
    if (spec.ylabel) { c.save(); c.translate(11, (T + Ht - B) / 2 + c.measureText(spec.ylabel).width / 2); c.rotate(-PI / 2); c.fillText(spec.ylabel, 0, 0); c.restore(); }
    c.save(); c.beginPath(); c.rect(L, T - 2, Wd - L - R, Ht - T - B + 4); c.clip();
    (spec.vlines || []).forEach((v) => { c.strokeStyle = v.color || muted; c.setLineDash([4, 3]); c.beginPath(); c.moveTo(px(v.x), T); c.lineTo(px(v.x), Ht - B); c.stroke(); c.setLineDash([]); if (v.label) { c.fillStyle = v.color || muted; c.fillText(v.label, px(v.x) + 3, T + 12); } });
    (spec.hlines || []).forEach((v) => { c.strokeStyle = v.color || muted; c.setLineDash([4, 3]); c.beginPath(); c.moveTo(L, py(v.y)); c.lineTo(Wd - R, py(v.y)); c.stroke(); c.setLineDash([]); if (v.label) { c.fillStyle = v.color || muted; c.fillText(v.label, Wd - R - c.measureText(v.label).width - 2, py(v.y) - 3); } });
    (spec.series || []).forEach((s, k) => {
      const col = s.color || COLORS[k % COLORS.length];
      if (s.points) { c.fillStyle = col; s.x.forEach((x, i) => { if (isFinite(s.y[i])) { c.beginPath(); c.arc(px(x), py(s.y[i]), s.r || 2.5, 0, 2 * PI); c.fill(); } }); return; }
      c.strokeStyle = col; c.lineWidth = s.width || 2; c.setLineDash(s.dash || []);
      c.beginPath(); let started = false;
      s.x.forEach((x, i) => { const y = s.y[i]; if (!isFinite(y)) { started = false; return; } if (!started) { c.moveTo(px(x), py(y)); started = true; } else c.lineTo(px(x), py(y)); });
      c.stroke(); c.setLineDash([]);
      if (s.fill) { c.globalAlpha = 0.15; c.fillStyle = col; c.lineTo(px(s.x[s.x.length - 1]), py(ly ? y0 : Math.max(y0, 0))); c.lineTo(px(s.x[0]), py(ly ? y0 : Math.max(y0, 0))); c.fill(); c.globalAlpha = 1; }
    });
    c.restore();
    let ly0 = T + 4; c.font = "11px system-ui";
    (spec.series || []).forEach((s, k) => { if (!s.label) return; const col = s.color || COLORS[k % COLORS.length]; c.fillStyle = col; c.fillRect(Wd - R - 130, ly0, 12, 3); c.fillStyle = ink; c.fillText(s.label, Wd - R - 114, ly0 + 5); ly0 += 14; });
    return { px, py };
  }
  const linspace = (a, b, n) => Array.from({ length: n }, (_, i) => a + ((b - a) * i) / (n - 1));
  const fermi = (E, mu, kT) => (kT <= 0 ? (E < mu ? 1 : E > mu ? 0 : 0.5) : 1 / (Math.exp(Math.max(-700, Math.min(700, (E - mu) / kT))) + 1));
  const trapz = (y, x) => { let s = 0; for (let i = 1; i < x.length; i++) s += 0.5 * (y[i] + y[i - 1]) * (x[i] - x[i - 1]); return s; };
  /* complex numbers as [re, im] */
  const C = {
    add: (a, b) => [a[0] + b[0], a[1] + b[1]], sub: (a, b) => [a[0] - b[0], a[1] - b[1]],
    mul: (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]],
    div: (a, b) => { const d = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d]; },
    scale: (a, s) => [a[0] * s, a[1] * s], abs2: (a) => a[0] * a[0] + a[1] * a[1],
    sqrt: (a) => { const r = Math.hypot(a[0], a[1]); const re = Math.sqrt((r + a[0]) / 2), im = Math.sign(a[1] || 1) * Math.sqrt(Math.max(0, (r - a[0]) / 2)); return [re, im]; },
    exp: (a) => [Math.exp(a[0]) * Math.cos(a[1]), Math.exp(a[0]) * Math.sin(a[1])],
  };
  /* retarded surface Green's function of a semi-infinite chain (on-site e0, hopping t) */
  function gsurf(E, e0, t) {
    const z = [E - e0, 1e-9], s = C.sqrt(C.sub(C.mul(z, z), [4 * t * t, 0]));
    let g = C.scale(C.sub(z, s), 1 / (2 * t * t));
    if (g[1] > 0 || (Math.abs(g[1]) < 1e-12 && Math.hypot(g[0], g[1]) > 1 / Math.abs(t) + 1e-9)) g = C.scale(C.add(z, s), 1 / (2 * t * t));
    return g;
  }
  /* transmission through a chain of on-site energies eps (hopping t) between ideal leads (hopping t, on-site 0):
     G_1N by forward recursion; T = Gamma_L Gamma_R |G_1N|^2 */
  function chainT(E, eps, t, tc) {
    tc = tc === undefined ? t : tc;
    const sig = C.scale(gsurf(E, 0, t), tc * tc), gam = -2 * sig[1];
    const N = eps.length;
    let gl = C.div([1, 0], C.sub([E - eps[0], 1e-12], sig));
    if (N === 1) { gl = C.div([1, 0], C.sub(C.sub([E - eps[0], 1e-12], sig), sig)); return gam * gam * C.abs2(gl); }
    let G1n = gl;
    for (let i = 1; i < N; i++) {
      let d = C.sub([E - eps[i], 1e-12], C.scale(gl, t * t));
      if (i === N - 1) d = C.sub(d, sig);
      const gi = C.div([1, 0], d);
      G1n = C.scale(C.mul(G1n, gi), -t);
      gl = gi;
    }
    return Math.max(0, Math.min(1, gam * gam * C.abs2(G1n)));
  }
  W._util = { head, canvas, bars, esc, css, sliders, plot, linspace, fermi, trapz, C, gsurf, chainT, COLORS };
  const redraw = (cvs, draw) => { document.addEventListener("cu-theme", draw); window.addEventListener("resize", () => { cvs.forEach((c) => c.fit()); draw(); }); };

  /* ================================================================== Part I · Foundations */
  W.scales = function (el) {
    const b = head(el, "Which transport regime is my device in?",
      "Set the device length L, the elastic mean free path ℓ (set by disorder), the phase-coherence length ℓ_φ (set by inelastic scattering, which grows as temperature falls) and the Fermi wavelength. The diagram places L among the length scales and names the regime.");
    const s = sliders(b, [["L", "device length L (nm)", 0, 4, 0.01, 2, (v) => (10 ** v).toFixed(v < 1 ? 1 : 0)], ["lm", "mean free path ℓ (nm)", 0, 4, 0.01, 2.3, (v) => (10 ** v).toFixed(v < 1 ? 1 : 0)],
      ["lphi", "phase-coherence length ℓ_φ (nm)", 0, 4.5, 0.01, 3, (v) => (10 ** v).toFixed(v < 1 ? 1 : 0)], ["lf", "Fermi wavelength λ_F (nm)", -0.5, 2, 0.01, 0, (v) => (10 ** v).toFixed(2)]], draw);
    const cv = canvas(b, 620, 150), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function draw() {
      const v = s.get(), c = cv.ctx, ink = css("--ink"); c.clearRect(0, 0, 620, 150);
      const px = (lg) => 30 + ((lg + 0.5) / 5) * 560;
      c.strokeStyle = ink; c.beginPath(); c.moveTo(30, 100); c.lineTo(590, 100); c.stroke(); c.font = "11px system-ui"; c.fillStyle = ink;
      for (let e = 0; e <= 4; e++) { c.fillText(["1 nm", "10 nm", "100 nm", "1 μm", "10 μm"][e], px(e) - 14, 118); c.beginPath(); c.moveTo(px(e), 96); c.lineTo(px(e), 104); c.stroke(); }
      const mark = (lg, lab, col, y) => { c.fillStyle = col; c.beginPath(); c.arc(px(lg), 100, 6, 0, 2 * PI); c.fill(); c.fillText(lab, px(lg) - 10, y); };
      mark(v.lf, "λ_F", COLORS[3], 85); mark(v.lm, "ℓ", COLORS[1], 70); mark(v.lphi, "ℓ_φ", COLORS[2], 55);
      c.fillStyle = COLORS[0]; c.fillRect(30, 30, px(v.L) - 30, 8); c.fillText("device length L", 34, 24);
      const L = 10 ** v.L, lm = 10 ** v.lm, lp = 10 ** v.lphi, lf = 10 ** v.lf;
      let reg;
      if (L < lm && L < lp) reg = "<b>Ballistic and phase coherent.</b> Electrons cross without scattering: conductance is quantised in units of 2e²/h per open channel (Landauer, Modules 06–07). Number of channels ≈ 2W/λ_F for a strip of width W.";
      else if (L < lp) reg = "<b>Diffusive but phase coherent (mesoscopic).</b> Many elastic collisions, but electrons keep their phase across the sample: weak localisation, universal conductance fluctuations of order e²/h, Aharonov–Bohm oscillations (Module 12).";
      else if (lm < lp) reg = "<b>Diffusive, incoherent beyond ℓ_φ.</b> The sample behaves as a classical series of coherent boxes of size ℓ_φ: Ohm's law G = σW/L holds, with quantum corrections of relative size ~ ℓ_φ/L·(e²/h)/G.";
      else reg = "<b>Classical (Boltzmann) transport.</b> Phase is lost faster than momentum: semiclassical kinetic theory with a scattering time τ = ℓ/v_F applies.";
      if (lm < lf) reg += " <br><b>Warning:</b> ℓ < λ_F violates the Ioffe–Regel criterion k_Fℓ > 1: the metal is a bad metal or an Anderson insulator (Modules 12, 33).";
      out.innerHTML = reg + `<br>k_Fℓ = ${(2 * PI * lm / lf).toFixed(1)} · L/ℓ = ${(L / lm).toFixed(2)} · L/ℓ_φ = ${(L / lp).toFixed(2)}`;
    }
    redraw([cv], draw); draw();
  };

  W.barrier = function (el) {
    const b = head(el, "Transmission through a rectangular barrier",
      "An electron of energy E meets a barrier of height V₀ and width a (effective mass m* = m_e). Below the barrier it tunnels with T ≈ 16(E/V₀)(1−E/V₀)e^{−2κa}; above, T oscillates with resonances when ka = nπ.");
    const s = sliders(b, [["V0", "barrier height V₀ (eV)", 0.1, 3, 0.05, 1], ["a", "width a (nm)", 0.1, 3, 0.05, 1], ["m", "effective mass m*/m_e", 0.05, 1, 0.01, 1]], draw);
    const cv = canvas(b, 620, 280), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const hb2m = 0.0380998; // hbar^2/(2 m_e) in eV nm^2
    function T(E, V0, a, m) {
      const c = hb2m / m;
      if (Math.abs(E - V0) < 1e-9) E += 1e-9;
      if (E < V0) { const k = Math.sqrt(E / c), q = Math.sqrt((V0 - E) / c); const sh = Math.sinh(q * a); return 1 / (1 + (V0 * V0 * sh * sh) / (4 * E * (V0 - E))); }
      const k2 = Math.sqrt((E - V0) / c), sn = Math.sin(k2 * a); return 1 / (1 + (V0 * V0 * sn * sn) / (4 * E * (E - V0)));
    }
    function draw() {
      const v = s.get(), E = linspace(0.001, 3 * v.V0, 500);
      plot(cv, { xlim: [0, 3 * v.V0], ylim: [0, 1.05], xlabel: "energy E (eV)", ylabel: "transmission T", series: [{ x: E, y: E.map((e) => T(e, v.V0, v.a, v.m)) }], vlines: [{ x: v.V0, label: "E = V₀" }] });
      const kap = Math.sqrt(v.V0 / 2 / (hb2m / v.m));
      out.innerHTML = `At E = V₀/2: T = ${T(v.V0 / 2, v.V0, v.a, v.m).toExponential(3)}, decay constant κ = ${kap.toFixed(2)} nm⁻¹, so T falls by e^{2κ·0.1 nm} = ${Math.exp(0.2 * kap).toFixed(2)}× per extra 0.1 nm. This exponential sensitivity is why STM resolves single atoms and why a 1 nm MgO barrier changes resistance by orders of magnitude.`;
    }
    redraw([cv], draw); draw();
  };

  W.bands1d = function (el, args) {
    const b = head(el, "Tight-binding bands and density of states",
      "Choose a 1D model. The left panel shows the bands E(k) across the Brillouin zone, the right the density of states, which has van Hove singularities (1/√ divergences) at every band edge in 1D.");
    b.innerHTML = `<div class="w-row">model <select class="bd-m"><option value="chain">monatomic chain (ε, t)</option><option value="dimer">diatomic chain (ε_A ≠ ε_B)</option><option value="ssh">SSH chain (v, w)</option><option value="nnn">chain with next-nearest hopping t'</option></select></div>`;
    const s = sliders(b, [["p1", "parameter 1", -2, 2, 0.01, 1], ["p2", "parameter 2", -2, 2, 0.01, 0.5]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-grid2"; b.appendChild(wrap);
    const c1 = canvas(wrap, 360, 280), c2 = canvas(wrap, 260, 280), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const msel = b.querySelector(".bd-m"); if (args) msel.value = args.trim();
    msel.addEventListener("change", draw);
    function bandsAt(m, k, p1, p2) {
      if (m === "chain") return [p2 - 2 * p1 * Math.cos(k)];
      if (m === "nnn") return [-2 * p1 * Math.cos(k) - 2 * p2 * Math.cos(2 * k)];
      if (m === "dimer") { const d = p2 / 2, h = 2 * Math.abs(p1) * Math.abs(Math.cos(k / 2)); const r = Math.sqrt(d * d + h * h); return [-r, r]; }
      const r = Math.sqrt(p1 * p1 + p2 * p2 + 2 * p1 * p2 * Math.cos(k)); return [-r, r];
    }
    function draw() {
      const m = msel.value, v = s.get();
      const labs = { chain: ["hopping t", "on-site ε"], nnn: ["hopping t", "next-nearest t'"], dimer: ["hopping t", "ε_A − ε_B"], ssh: ["intracell v", "intercell w"] }[m];
      b.querySelectorAll(".w-lab")[0].textContent = labs[0]; b.querySelectorAll(".w-lab")[1].textContent = labs[1];
      const ks = linspace(-PI, PI, 301), nb = bandsAt(m, 0, v.p1, v.p2).length;
      const series = []; let lo = 1e9, hi = -1e9;
      for (let n = 0; n < nb; n++) { const y = ks.map((k) => bandsAt(m, k, v.p1, v.p2)[n]); series.push({ x: ks, y }); lo = Math.min(lo, ...y); hi = Math.max(hi, ...y); }
      const pad = 0.3 + 0.05 * (hi - lo); plot(c1, { xlim: [-PI, PI], ylim: [lo - pad, hi + pad], xlabel: "k (π/a units: ±π at the zone edge)", ylabel: "E", series });
      const Eg = linspace(lo - pad, hi + pad, 400), dos = Eg.map(() => 0), M = 4000, eta = 0.02 * (hi - lo + 0.1);
      for (let i = 0; i < M; i++) { const k = -PI + (2 * PI * (i + 0.5)) / M; bandsAt(m, k, v.p1, v.p2).forEach((e) => { const j = Math.round(((e - Eg[0]) / (Eg[399] - Eg[0])) * 399); if (j >= 0 && j < 400) dos[j] += 1; }); }
      const sm = dos.map((_, i) => { let s2 = 0, w = 0; for (let j = Math.max(0, i - 3); j <= Math.min(399, i + 3); j++) { s2 += dos[j]; w++; } return s2 / w; });
      const norm = Math.max(...sm);
      plot(c2, { xlim: [0, 1.05], ylim: [lo - pad, hi + pad], xlabel: "DOS (arb.)", series: [{ x: sm.map((d) => d / norm), y: Eg, fill: false }] });
      let msg = "";
      if (m === "chain") msg = `Band from ${(v.p2 - 2 * Math.abs(v.p1)).toFixed(2)} to ${(v.p2 + 2 * Math.abs(v.p1)).toFixed(2)}: bandwidth 4|t|. Group velocity v = (1/ħ)dE/dk = 2t sin k vanishes at the band edges, where the DOS diverges.`;
      if (m === "dimer") msg = `Two sites per cell fold the band; a gap |ε_A − ε_B| = ${Math.abs(v.p2).toFixed(2)} opens at the zone edge k = ±π (the doubled cell has its zone edge at ±π/2 in the original units).`;
      if (m === "ssh") msg = `Gap 2|v − w| = ${(2 * Math.abs(v.p1 - v.p2)).toFixed(2)}. The bulk bands only depend on |v| and |w| symmetrically, but the winding number is 1 for |w| > |v| and 0 otherwise: a finite chain then has zero-energy end states (Module 13).`;
      if (m === "nnn") msg = `t' breaks particle–hole symmetry: the band is no longer symmetric about its centre${Math.abs(v.p2) > Math.abs(v.p1) / 4 ? ", and for |t'| > |t|/4 the band has extra extrema (a double-well dispersion with four Fermi points)" : ""}.`;
      out.innerHTML = msg;
    }
    redraw([c1, c2], draw); draw();
  };

  W.fermiwindow = function (el) {
    const b = head(el, "The bias window",
      "Current flows only from states filled in one lead and empty in the other: the window f_L(E) − f_R(E). Move the bias and temperature and watch the window that the transmission T(E) is integrated over.");
    const s = sliders(b, [["V", "bias eV (eV)", 0, 0.5, 0.005, 0.2], ["kT", "temperature k_BT (meV)", 0.5, 60, 0.5, 10], ["e0", "level position ε₀ (eV)", -0.4, 0.4, 0.005, 0.15], ["g", "level width Γ (meV)", 1, 100, 1, 20]], draw);
    const cv = canvas(b, 620, 280), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function draw() {
      const v = s.get(), kT = v.kT / 1000, G = v.g / 1000, E = linspace(-0.5, 0.5, 800);
      const fL = E.map((e) => fermi(e, v.V / 2, kT)), fR = E.map((e) => fermi(e, -v.V / 2, kT)), win = E.map((_, i) => fL[i] - fR[i]);
      const T = E.map((e) => (G * G / 4) / ((e - v.e0) ** 2 + G * G / 4));
      plot(cv, { xlim: [-0.5, 0.5], ylim: [0, 1.05], xlabel: "E (eV), μ = 0 at zero bias", series: [{ x: E, y: fL, label: "f_L" }, { x: E, y: fR, label: "f_R" }, { x: E, y: win, label: "f_L − f_R", fill: true }, { x: E, y: T, label: "T(E)", color: "#9b59b6" }], vlines: [{ x: v.V / 2, label: "μ_L" }, { x: -v.V / 2, label: "μ_R" }] });
      const I = trapz(E.map((_, i) => T[i] * win[i]), E);
      out.innerHTML = `I = (2e/h) ∫ T(E)[f_L − f_R] dE = <b>${(77.48 * I).toFixed(3)} μA</b> (2e/h = 77.48 μA/V). The level ${Math.abs(v.e0) < v.V / 2 ? "<b>is inside</b> the bias window: current flows" : "is <b>outside</b> the window: only its tail contributes (and thermal smearing)"}. The maximum current through one level of width Γ is (2e/h)·πΓ/2 = ${(77.48 * PI * G / 2).toFixed(2)} μA.`;
    }
    redraw([cv], draw); draw();
  };

  /* ================================================================== Part II · Coherent transport */
  W.hubbarddimer = function (el) {
    const b = head(el, "The Hubbard dimer: two electrons on two sites",
      "Exact two-electron spectrum versus U/t: the triplet (E = 0, three states), the ionic antisymmetric state (E = U), and two singlets E± = (U ± √(U² + 16t²))/2. Below: the ground state's weight on covalent (one electron per site) and ionic (both on one site) configurations, the double occupancy, and the Hartree–Fock energies.");
    const s = sliders(b, [["U", "U/t", 0, 20, 0.1, 4]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-grid2"; b.appendChild(wrap);
    const c1 = canvas(wrap, 360, 270), c2 = canvas(wrap, 260, 270), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function draw() {
      const U0 = s.get().U, U = linspace(0, 20, 201), sq = (u) => Math.sqrt(u * u + 16);
      plot(c1, { xlim: [0, 20], ylim: [-4.5, 22], xlabel: "U/t", ylabel: "E/t", series: [
        { x: U, y: U.map((u) => (u - sq(u)) / 2), label: "singlet ground state", color: "#3b6fd8" }, { x: U, y: U.map(() => 0), label: "triplet (×3)", color: "#2aa36b" },
        { x: U, y: U, label: "ionic (antisymmetric)", color: "#9b59b6" }, { x: U, y: U.map((u) => (u + sq(u)) / 2), label: "upper singlet", color: "#d6a21a" },
        { x: U, y: U.map((u) => u / 2 - 2), label: "restricted HF", color: "#e2552e", dash: [5, 4] }], vlines: [{ x: U0 }] });
      // ground state = a (cov) + b (ion); tan(2 theta) = 4t/U ; ionic weight = (1 - U/sqrt(U^2+16))/2
      const ion = 0.5 * (1 - U0 / sq(U0)), cov = 1 - ion;
      c2.ctx.clearRect(0, 0, 260, 270);
      c2.ctx.fillStyle = css("--ink"); c2.ctx.font = "12px system-ui";
      const bar = (y, w, col, lab) => { c2.ctx.fillStyle = col; c2.ctx.fillRect(20, y, 220 * w, 26); c2.ctx.fillStyle = css("--ink"); c2.ctx.fillText(`${lab}: ${(100 * w).toFixed(1)} %`, 20, y - 6); };
      bar(40, cov, "#3b6fd8", "covalent |↑,↓⟩ − |↓,↑⟩"); bar(110, ion, "#e2552e", "ionic |↑↓,0⟩ + |0,↑↓⟩"); bar(180, ion / 2, "#9b59b6", "double occupancy ⟨n↑n↓⟩ per site");
      const E0 = (U0 - sq(U0)) / 2;
      out.innerHTML = `At U = ${U0.toFixed(1)}t: E₀ = <b>${E0.toFixed(4)}t</b>; singlet–triplet gap J = ${(-E0).toFixed(4)}t (large-U estimate 4t²/U = ${U0 > 0 ? (4 / U0).toFixed(4) : "∞"}t). Restricted Hartree–Fock gives U/2 − 2t = ${(U0 / 2 - 2).toFixed(3)}t, ${U0 / 2 - 2 > E0 + 1e-9 ? "too high by " + (U0 / 2 - 2 - E0).toFixed(3) + "t" : "exact"}; unrestricted HF ${U0 > 2 ? "breaks spin symmetry for U > 2t and gives −2t²/U = " + (-2 / U0).toFixed(3) + "t, capturing only half of the superexchange" : "coincides with RHF (no symmetry breaking for U < 2t)"}. As U grows, double occupancy is suppressed and the electrons localise one per site: the seed of the Mott insulator.`;
    }
    redraw([c1, c2], draw); draw();
  };

  W.hofstadter = function (el) {
    const b = head(el, "The Hofstadter butterfly",
      "Spectrum of the square-lattice tight-binding model with flux φ = p/q flux quanta per plaquette (Harper's equation, all q ≤ q_max). Each rational φ splits the band into q subbands; the slider highlights one flux.");
    const s = sliders(b, [["qmax", "largest denominator q_max", 5, 45, 1, 25], ["phi", "highlighted flux φ", 0, 1, 0.001, 0.333]], draw);
    const cv = canvas(b, 620, 420), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const gcd = (a, c) => (c ? gcd(c, a % c) : a);
    function harper(p, q, k) { // q x q tridiagonal (with corners) eigenvalues by Jacobi on real symmetric (use k=0 or pi/q for band edges)
      const n = q, A = Array.from({ length: n }, () => new Float64Array(n));
      for (let m = 0; m < n; m++) { A[m][m] = 2 * Math.cos(2 * PI * p * m / q + k); if (n > 1) { A[m][(m + 1) % n] += 1; A[(m + 1) % n][m] += 1; } }
      if (n === 1) return [A[0][0] + 2 * Math.cos(k)];
      if (n === 2) { A[0][1] = 2 * Math.cos(k); A[1][0] = A[0][1]; }
      for (let sw = 0; sw < 40; sw++) { let off = 0; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += A[i][j] * A[i][j]; if (off < 1e-16) break;
        for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) { if (Math.abs(A[i][j]) < 1e-14) continue; const th = (A[j][j] - A[i][i]) / (2 * A[i][j]), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(1 + t * t), sn = t * c;
          for (let r = 0; r < n; r++) { const ai = A[r][i], aj = A[r][j]; A[r][i] = c * ai - sn * aj; A[r][j] = sn * ai + c * aj; } for (let r = 0; r < n; r++) { const ai = A[i][r], aj = A[j][r]; A[i][r] = c * ai - sn * aj; A[j][r] = sn * ai + c * aj; } } }
      return Array.from({ length: n }, (_, i) => A[i][i]);
    }
    function draw() {
      const v = s.get(), ctx = cv.ctx, W2 = 620, H2 = 420, px = (f) => 40 + f * (W2 - 60), py = (e) => 15 + ((4 - e) / 8) * (H2 - 50);
      ctx.clearRect(0, 0, W2, H2); ctx.fillStyle = css("--ink"); ctx.font = "11px system-ui";
      ctx.fillText("φ = 0", 30, H2 - 12); ctx.fillText("φ = 1", W2 - 30, H2 - 12); ctx.fillText("E = +4t", 2, 18); ctx.fillText("E = −4t", 2, H2 - 35); ctx.fillText("flux per plaquette φ = Φ/Φ₀", W2 / 2 - 70, H2 - 12);
      ctx.fillStyle = "#3b6fd8";
      for (let q = 1; q <= v.qmax; q++) for (let p = 0; p <= q; p++) { if (gcd(p, q) !== 1) continue; const f = p / q;
        const e1 = harper(p, q, 0), e2 = harper(p, q, PI / q); e1.sort((a, c) => a - c); e2.sort((a, c) => a - c);
        for (let i = 0; i < q; i++) { const lo = Math.min(e1[i], e2[i]), hi = Math.max(e1[i], e2[i]); ctx.fillRect(px(f) - 0.6, py(hi), 1.2, Math.max(0.8, py(lo) - py(hi))); } }
      // highlight nearest rational with q <= qmax
      let best = [0, 1], bd = 9; for (let q = 1; q <= v.qmax; q++) for (let p = 0; p <= q; p++) { const d = Math.abs(p / q - v.phi); if (d < bd - 1e-12) { bd = d; best = [p, q]; } }
      const g = gcd(best[0], best[1]) || 1, P = best[0] / g, Q = best[1] / g;
      ctx.strokeStyle = "#e2552e"; ctx.beginPath(); ctx.moveTo(px(P / Q), 15); ctx.lineTo(px(P / Q), H2 - 35); ctx.stroke();
      out.innerHTML = `Highlighted φ = ${P}/${Q}: the band splits into <b>${Q}</b> subbands (for even Q the two central subbands touch at E = 0). Near φ = 0 the subbands are Landau levels with spacing ħω_c = 4πtφ. The pattern is self-similar: zooming into any region reveals smaller copies of the whole butterfly. Each gap carries a quantised Hall conductance (TKNN 1982).`;
    }
    redraw([cv], draw); draw();
  };

  W.drude = function (el) {
    const b = head(el, "Optical conductivity and the sum rule",
      "Re σ(ω) of a metal: a Drude peak of weight Z (coherent quasiparticles, scattering rate 1/τ) plus an interband or Hubbard-band feature at ħω₀ holding the remaining weight 1 − Z. The total spectral weight is fixed by the f-sum rule; correlations move weight from the Drude peak to high energy.");
    const s = sliders(b, [["g", "scattering rate ħ/τ (eV)", 0.005, 0.5, 0.005, 0.05], ["Z", "Drude fraction Z", 0, 1, 0.01, 1], ["w0", "incoherent feature ħω₀ (eV)", 0.5, 4, 0.05, 2], ["gw", "its width (eV)", 0.1, 2, 0.05, 0.8]], draw);
    const cv = canvas(b, 620, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function draw() {
      const v = s.get(), w = linspace(0.001, 5, 600), wp2 = 1;  // total weight normalised to pi/2 * wp2
      const drude = w.map((x) => v.Z * wp2 * v.g / (x * x + v.g * v.g));
      const lor = w.map((x) => (1 - v.Z) * wp2 * (v.gw * x * x) / ((x * x - v.w0 * v.w0) ** 2 + (x * v.gw) ** 2));
      const tot = w.map((_, i) => drude[i] + lor[i]);
      const ymax = Math.min(Math.max(...tot) * 1.1, 25);
      plot(cv, { xlim: [0, 5], ylim: [0, ymax], xlabel: "ħω (eV)", ylabel: "Re σ(ω) (arb.)", series: [{ x: w, y: tot, label: "total", fill: true }, { x: w, y: drude, label: "Drude (coherent)", dash: [5, 3] }, { x: w, y: lor, label: "incoherent / interband", dash: [2, 3] }] });
      const sw = trapz(tot, w) / (PI / 2);
      out.innerHTML = `Integrated weight up to 5 eV: ${(100 * sw).toFixed(1)} % of the sum rule (the rest lies in the tails). DC conductivity σ(0) ∝ Z/(ħ/τ) = ${(v.Z / v.g).toFixed(1)}. Narrowing the Drude peak (smaller ħ/τ) raises σ(0) at constant weight. Lowering Z mimics a correlated metal: the quasiparticle (Drude) weight shrinks by Z ≈ m_b/m*, and the missing weight appears at the scale of U (Module 33). At Z = 0 the material is a Mott insulator with no Drude peak at all.`;
    }
    redraw([cv], draw); draw();
  };

  W.fano = function (el) {
    const b = head(el, "Fano resonances",
      "Left: the Fano line shape T₀(ε + q)²/(ε² + 1) for asymmetry parameter q. Right: an exact lattice example — a chain with a side-coupled level ε_d (hopping τ to the chain), and optionally a direct level embedded in series, giving interference between paths.");
    const s = sliders(b, [["q", "Fano parameter q", -5, 5, 0.05, 1], ["ed", "side level ε_d (units of t)", -1.8, 1.8, 0.01, 0.3], ["tau", "side coupling τ", 0.02, 1, 0.01, 0.3], ["U", "series impurity U on the same site", -2, 2, 0.05, 0]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-grid2"; b.appendChild(wrap);
    const c1 = canvas(wrap, 320, 250), c2 = canvas(wrap, 320, 250), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function draw() {
      const v = s.get(), e = linspace(-10, 10, 600);
      const F = e.map((x) => (x + v.q) ** 2 / (x * x + 1) / (1 + v.q * v.q));
      plot(c1, { xlim: [-10, 10], ylim: [0, 1.05], xlabel: "ε = (E − E_r)/(Γ/2)", ylabel: "T/T_max", series: [{ x: e, y: F }] });
      const E = linspace(-1.99, 1.99, 800), T = E.map((x) => { const Ueff = v.U + (v.tau * v.tau) / (x - v.ed); return (4 - x * x) / (4 - x * x + Ueff * Ueff); });
      plot(c2, { xlim: [-2, 2], ylim: [0, 1.05], xlabel: "E (units of t)", ylabel: "T(E)", series: [{ x: E, y: T, color: "#e2552e" }], vlines: [{ x: v.ed, label: "ε_d" }] });
      const zero = v.ed - (v.U !== 0 ? (v.tau * v.tau) / v.U : 0);
      out.innerHTML = `q → ±∞: Breit–Wigner peak; q = 0: symmetric antiresonance; |q| ≈ 1: strongly asymmetric. In the lattice model, T vanishes exactly at E = ε_d (the side branch acts as an infinite barrier there), and the dip width is set by τ²/(2t sin k). ${v.U !== 0 ? `With a series impurity U, perfect transmission (U_eff = 0) also occurs at E = ε_d − τ²/U = ${zero.toFixed(3)}: a peak next to the dip, the hallmark Fano shape.` : "Add a series impurity U to see a peak appear next to the dip."}`;
    }
    redraw([c1, c2], draw); draw();
  };

  W.impurityspec = function (el) {
    const b = head(el, "An impurity in a chain: LDOS, bound states and the T-matrix",
      "Local density of states on the impurity site (red) and on a site n sites away (blue) for a chain with hopping t = 1 and an impurity of strength U. Outside the band |E| < 2 the T-matrix has a pole: a bound state at E_b = sgn(U)√(U² + 4), shown as a spike (broadened by η).");
    const s = sliders(b, [["U", "impurity strength U (units of t)", -4, 4, 0.05, 1.5], ["n", "distance of the second site n", 1, 10, 1, 3], ["eta", "broadening η", 0.01, 0.2, 0.01, 0.03]], draw);
    const cv = canvas(b, 620, 280), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function G0(E, eta, n) { // G0_{0n}(z) for the infinite chain: e^{i k |n|} / (2 i t sin k) -> lambda^|n| / sqrt(z-2)sqrt(z+2)
      const z = [E, eta], s1 = C.sqrt(C.sub(z, [2, 0])), s2 = C.sqrt(C.add(z, [2, 0])), den = C.mul(s1, s2);
      const lam = C.scale(C.sub(z, den), 0.5); // root with |lambda| < 1 (decaying), lambda = (z - sqrt(z^2-4))/2
      let p = [1, 0]; for (let i = 0; i < n; i++) p = C.mul(p, lam);
      return C.div(p, den);
    }
    function draw() {
      const v = s.get(), E = linspace(-4.5, 4.5, 900);
      const imp = [], far = [];
      E.forEach((e) => {
        const g00 = G0(e, v.eta, 0), g0n = G0(e, v.eta, v.n);
        const T = C.div([v.U, 0], C.sub([1, 0], C.scale(g00, v.U)));
        const Gii = C.add(g00, C.mul(C.mul(g00, T), g00)), Gnn = C.add(g00, C.mul(C.mul(g0n, T), g0n));
        imp.push(-Gii[1] / PI); far.push(-Gnn[1] / PI);
      });
      const ymax = Math.min(1.5, Math.max(...imp, ...far) * 1.05);
      plot(cv, { xlim: [-4.5, 4.5], ylim: [0, ymax], xlabel: "E (units of t)", ylabel: "LDOS ρ(E)", series: [{ x: E, y: imp, label: "impurity site", color: "#e2552e" }, { x: E, y: far, label: `site n = ${v.n}`, color: "#3b6fd8" }], vlines: [{ x: -2 }, { x: 2 }] });
      const Eb = Math.sign(v.U) * Math.sqrt(v.U * v.U + 4), w = Math.abs(v.U) / Math.sqrt(v.U * v.U + 4);
      out.innerHTML = v.U === 0 ? "No impurity: the LDOS is the clean 1D form 1/(π√(4 − E²)) with van Hove singularities at the band edges." : `Bound state at E_b = <b>${Eb.toFixed(3)}t</b> with weight ${w.toFixed(3)} on the impurity site (it decays as |λ|^{2n} with λ = ${(Math.abs(Eb) - Math.sqrt(Eb * Eb - 4)) / 2 > 0 ? ((Math.abs(Eb) - Math.sqrt(Eb * Eb - 4)) / 2).toFixed(3) : "0"} per site). In 1D any U ≠ 0 binds a state. Inside the band, Friedel oscillations make the LDOS at distance n oscillate with energy (period set by 2k_F·n). The spectral weight taken by the bound state is removed from the band, so the sum rule ∫ρ dE = 1 holds on every site.`;
    }
    redraw([cv], draw); draw();
  };

  W.negflevel = function (el) {
    const b = head(el, "A level out of equilibrium: spectral function and occupation",
      "One level ε₀ coupled to two leads at μ_L = +V/2 and μ_R = −V/2. The spectral function A(E) (grey) is split into the part filled from the left lead A_L f_L and from the right lead A_R f_R. Their ratio to A is the nonequilibrium distribution −iG<(E)/A(E): a weighted average of the two Fermi functions with two steps.");
    const s = sliders(b, [["e0", "level ε₀ (eV)", -0.5, 0.5, 0.01, 0.05], ["V", "bias V (V)", 0, 1, 0.01, 0.4], ["gL", "Γ_L (meV)", 1, 100, 1, 60], ["gR", "Γ_R (meV)", 1, 100, 1, 20], ["kT", "k_BT (meV)", 1, 50, 1, 5]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-grid2"; b.appendChild(wrap);
    const c1 = canvas(wrap, 320, 260), c2 = canvas(wrap, 320, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function draw() {
      const v = s.get(), gL = v.gL / 1000, gR = v.gR / 1000, G = gL + gR, kT = v.kT / 1000, E = linspace(-0.8, 0.8, 1200);
      const A = E.map((e) => G / ((e - v.e0) ** 2 + G * G / 4)), fL = E.map((e) => fermi(e, v.V / 2, kT)), fR = E.map((e) => fermi(e, -v.V / 2, kT));
      const nL = A.map((a, i) => (a * gL / G) * fL[i]), nR = A.map((a, i) => (a * gR / G) * fR[i]);
      const ymax = Math.max(...A) * 1.05;
      plot(c1, { xlim: [-0.8, 0.8], ylim: [0, ymax], xlabel: "E (eV)", ylabel: "spectral densities (1/eV)", series: [{ x: E, y: A, color: "#999", label: "A(E)" }, { x: E, y: nL, label: "A_L f_L", fill: true }, { x: E, y: nR, label: "A_R f_R", fill: true }], vlines: [{ x: v.V / 2, label: "μ_L" }, { x: -v.V / 2, label: "μ_R" }] });
      const fneq = E.map((_, i) => (gL * fL[i] + gR * fR[i]) / G);
      plot(c2, { xlim: [-0.8, 0.8], ylim: [0, 1.05], xlabel: "E (eV)", ylabel: "occupation function", series: [{ x: E, y: fneq, label: "−iG</A", color: "#e2552e" }, { x: E, y: fL, label: "f_L", dash: [4, 3] }, { x: E, y: fR, label: "f_R", dash: [4, 3] }] });
      const n = trapz(E.map((_, i) => nL[i] + nR[i]), E) / (2 * PI), I = 77.48 * trapz(E.map((e, i) => (gL * gR / ((e - v.e0) ** 2 + G * G / 4)) * (fL[i] - fR[i])), E);
      out.innerHTML = `Occupation per spin n = <b>${n.toFixed(3)}</b> (within the window: n → Γ_L/Γ = ${(gL / G).toFixed(2)} for a level deep inside it). Current (both spins) I = <b>${I.toFixed(2)} μA</b>; saturation value (2e/ħ)Γ_LΓ_R/Γ = ${(2 * PI * 77.48 * gL * gR / G).toFixed(2)} μA. Between μ_R and μ_L the distribution sits at Γ_L/Γ: a two-step, nonequilibrium distribution that no temperature can describe.`;
    }
    redraw([c1, c2], draw); draw();
  };

  W.fet = function (el) {
    const b = head(el, "The ballistic transistor: top-of-barrier model",
      "A 1D (nanowire) channel with one subband. Electrons above the barrier top E_top cross ballistically: I = (2ek_BT/h)[ln(1 + e^{(μ_S−E_top)/k_BT}) − ln(1 + e^{(μ_D−E_top)/k_BT})], with E_top = E₀ − α_G eV_G − δ eV_D (gate efficiency α_G, drain-induced barrier lowering δ). Left: transfer curve on a log scale; right: output curves.");
    const s = sliders(b, [["aG", "gate efficiency α_G", 0.3, 1, 0.01, 1], ["dibl", "DIBL δ", 0, 0.3, 0.005, 0.02], ["T", "temperature (K)", 4, 400, 1, 300], ["VD", "V_DS for the transfer curve (V)", 0.05, 1, 0.01, 0.5]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-grid2"; b.appendChild(wrap);
    const c1 = canvas(wrap, 320, 260), c2 = canvas(wrap, 320, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const lg = (x) => (x > 30 ? x : Math.log1p(Math.exp(x)));
    function I(VG, VD, v) { const kT = 8.617e-5 * v.T, Et = 0.4 - v.aG * VG - v.dibl * VD; return 77.48 * kT * (lg((0 - Et) / kT) - lg((-VD - Et) / kT)); } // uA
    function draw() {
      const v = s.get(), VG = linspace(-0.2, 0.8, 200), Ig = VG.map((g) => Math.max(I(g, v.VD, v), 1e-12));
      plot(c1, { xlim: [-0.2, 0.8], ylim: [1e-8, 100], logy: true, xlabel: "V_G (V)", ylabel: "I_D (μA)", series: [{ x: VG, y: Ig }] });
      const VD = linspace(0, 1, 120), ser = [0.3, 0.45, 0.6, 0.75].map((g, k) => ({ x: VD, y: VD.map((d) => I(g, d, v)), label: `V_G = ${g}` , color: COLORS[k] }));
      plot(c2, { xlim: [0, 1], ylim: [0, Math.max(...ser[3].y) * 1.1 + 0.01], xlabel: "V_DS (V)", ylabel: "I_D (μA)", series: ser });
      const kT = 8.617e-5 * v.T, Smin = 1000 * Math.LN10 * kT / v.aG;
      const ion = I(0.8, v.VD, v), ioff = I(0.0, v.VD, v);
      out.innerHTML = `Subthreshold swing S = ln(10)k_BT/(eα_G) = <b>${Smin.toFixed(1)} mV/decade</b> (60 mV/dec at 300 K is the floor for α_G = 1). On/off ratio between V_G = 0.8 and 0 V: ${(ion / ioff).toExponential(1)}. DIBL shifts the transfer curve left as V_DS rises and makes the output curves keep rising instead of saturating. Cooling sharpens the switch (S ∝ T), which is why cryogenic CMOS switches faster. Self-consistent charge (quantum capacitance) lowers α_G above threshold; the NEGF–Poisson project below includes it.`;
    }
    redraw([c1, c2], draw); draw();
  };

  W.heg = function (el) {
    const b = head(el, "The homogeneous electron gas",
      "Energy per electron of jellium versus the density parameter r_s (bohr): kinetic 1.105/r_s², exchange −0.458/r_s and Perdew–Zunger correlation (a fit to Ceperley–Alder quantum Monte Carlo). Slide r_s to read the components and compare with real metals.");
    const s = sliders(b, [["rs", "r_s (bohr)", 0.5, 10, 0.01, 3.93]], draw);
    const cv = canvas(b, 620, 280), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const ec = (r) => (r >= 1 ? -0.1423 / (1 + 1.0529 * Math.sqrt(r) + 0.3334 * r) : 0.0311 * Math.log(r) - 0.048 + 0.002 * r * Math.log(r) - 0.0116 * r);
    const metals = [["Al", 2.07], ["Cu", 2.67], ["Na", 3.93], ["K", 4.86], ["Cs", 5.62]];
    function draw() {
      const r0 = s.get().rs, rs = linspace(0.8, 10, 400);
      const t = rs.map((r) => 1.105 / (r * r)), x = rs.map((r) => -0.458 / r), c = rs.map(ec), tot = rs.map((r, i) => t[i] + x[i] + c[i]);
      plot(cv, { xlim: [0.8, 10], ylim: [-0.6, 0.6], xlabel: "r_s (bohr)", ylabel: "energy per electron (Ha)", series: [{ x: rs, y: t, label: "kinetic" }, { x: rs, y: x, label: "exchange" }, { x: rs, y: c, label: "correlation" }, { x: rs, y: tot, label: "total", width: 3, color: "#222" }], vlines: [{ x: r0 }].concat(metals.map(([n, r]) => ({ x: r, label: n, color: "#aaa" }))) });
      const T = 1.105 / r0 / r0, X = -0.458 / r0, Cc = ec(r0);
      out.innerHTML = `At r_s = ${r0.toFixed(2)}: kinetic ${(27.211 * T).toFixed(2)} eV, exchange ${(27.211 * X).toFixed(2)} eV, correlation ${(27.211 * Cc).toFixed(2)} eV per electron. Correlation is ${(100 * Math.abs(Cc / (T + X + Cc))).toFixed(0)} % of the total here — small, yet comparable to bond energies. The total has its minimum near r_s ≈ 4.2, close to the alkali metals; real metals with ions (Al, Cu) are denser because of the ion cores. At large r_s, exchange and correlation dominate and the gas eventually crystallises (Wigner crystal, r_s ≈ 86 in 3D).`;
    }
    redraw([cv], draw); draw();
  };

  /* symmetric tridiagonal eigen-solver (implicit QL, Numerical Recipes tqli); d diag, e off-diag (e[0] unused) */
  function tqli(d0, e0) {
    const n = d0.length, d = d0.slice(), e = e0.slice(), z = Array.from({ length: n }, (_, i) => { const r = new Float64Array(n); r[i] = 1; return r; });
    for (let i = 1; i < n; i++) e[i - 1] = e[i]; e[n - 1] = 0;
    for (let l = 0; l < n; l++) { let iter = 0, m;
      do { for (m = l; m < n - 1; m++) { const dd = Math.abs(d[m]) + Math.abs(d[m + 1]); if (Math.abs(e[m]) <= 1e-15 * dd) break; }
        if (m !== l) { if (iter++ === 60) break; let g = (d[l + 1] - d[l]) / (2 * e[l]), r = Math.hypot(g, 1); g = d[m] - d[l] + e[l] / (g + (g >= 0 ? Math.abs(r) : -Math.abs(r)));
          let s = 1, c = 1, p = 0, i;
          for (i = m - 1; i >= l; i--) { let f = s * e[i]; const b = c * e[i]; r = Math.hypot(f, g); e[i + 1] = r; if (r === 0) { d[i + 1] -= p; e[m] = 0; break; }
            s = f / r; c = g / r; g = d[i + 1] - p; r = (d[i] - g) * s + 2 * c * b; p = s * r; d[i + 1] = g + p; g = c * r - b;
            for (let k = 0; k < n; k++) { f = z[k][i + 1]; z[k][i + 1] = s * z[k][i] + c * f; z[k][i] = c * z[k][i] - s * f; } }
          if (r === 0 && i >= l) continue; d[l] -= p; e[l] = g; e[m] = 0; } } while (m !== l); }
    const idx = d.map((v, i) => i).sort((a, b) => d[a] - d[b]);
    return { w: idx.map((i) => d[i]), v: idx.map((i) => z.map((row) => row[i])) };
  }
  W._util.tqli = tqli;
  W.kssolver = function (el) {
    const b = head(el, "A Kohn–Sham calculation you can watch",
      "A 1D atom with soft-Coulomb nucleus −Z/√(x²+1) and N electrons (closed shells), solved self-consistently: build v_s = v + v_H + v_xc, diagonalise, fill the lowest orbitals, mix the density, repeat. Choose the functional and watch the density converge.");
    b.innerHTML = `<div class="w-row">functional <select class="ks-f"><option value="h">Hartree only (no xc)</option><option value="x" selected>simple local exchange</option><option value="sic">exact-exchange-like (−v_H/N self-interaction removal)</option></select>
      <button class="btn small ks-go">▶ run SCF</button></div>`;
    const s = sliders(b, [["Z", "nuclear charge Z", 1, 6, 1, 2], ["N", "electrons N (even)", 2, 6, 2, 2], ["mix", "density mixing α", 0.05, 1, 0.05, 0.3]], () => {});
    const wrap = document.createElement("div"); wrap.className = "w-grid2"; b.appendChild(wrap);
    const c1 = canvas(wrap, 320, 260), c2 = canvas(wrap, 320, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const M = 141, L = 10, x = linspace(-L, L, M), dx = x[1] - x[0];
    const K = x.map((xi) => x.map((xj) => 1 / Math.sqrt((xi - xj) ** 2 + 1)));
    let timer = null;
    function run() {
      if (timer) { clearInterval(timer); timer = null; }
      const v = s.get(), f = b.querySelector(".ks-f").value, Z = v.Z, N = v.N, nocc = N / 2;
      const vext = x.map((xi) => -Z / Math.sqrt(xi * xi + 1));
      let n = x.map(() => N / (2 * L)), it = 0, hist = [];
      function step() {
        const vH = x.map((_, i) => { let a = 0; for (let j = 0; j < M; j++) a += K[i][j] * n[j]; return a * dx; });
        const vxc = n.map((ni, i) => (f === "h" ? 0 : f === "x" ? -ni : -vH[i] / N));
        const d = x.map((_, i) => 1 / (dx * dx) + vext[i] + vH[i] + vxc[i]), e = x.map(() => -0.5 / (dx * dx));
        const { w, v: V } = tqli(d, e);
        const nn = x.map((_, i) => { let a = 0; for (let k = 0; k < nocc; k++) a += 2 * V[k][i] * V[k][i] / dx; return a; });
        const err = Math.sqrt(nn.reduce((a, q, i) => a + (q - n[i]) ** 2, 0) * dx);
        n = n.map((q, i) => (1 - v.mix) * q + v.mix * nn[i]); it++; hist.push(Math.max(err, 1e-12));
        plot(c1, { xlim: [-L, L], ylim: [-Z - 0.5, Math.max(1.5, Math.max(...n) * 1.2)], xlabel: "x (bohr)", series: [{ x, y: n, label: "density n(x)", width: 3 }, { x, y: x.map((_, i) => vext[i] + vH[i] + vxc[i]), label: "v_s(x)" }, { x, y: vext, label: "v_ext", dash: [4, 3] }] });
        plot(c2, { xlim: [1, Math.max(10, hist.length)], ylim: [1e-8, 10], logy: true, xlabel: "SCF iteration", ylabel: "density change", series: [{ x: hist.map((_, i) => i + 1), y: hist, points: true, r: 3 }, { x: hist.map((_, i) => i + 1), y: hist }] });
        out.innerHTML = `iteration ${it}: ‖n_out − n_in‖ = ${err.toExponential(2)}; occupied eigenvalues ${w.slice(0, nocc).map((q) => q.toFixed(4)).join(", ")} Ha. ${f === "h" ? "Without exchange-correlation each electron repels itself: the orbitals are too high and the density too spread out." : f === "x" ? "A local functional removes part of the self-interaction; its potential decays too fast far from the atom, so the HOMO is too shallow." : "Removing v_H/N mimics exact exchange for a closed shell: the potential gets the correct −1/|x| tail and the HOMO deepens."} Try α = 1 with N = 6: plain substitution can oscillate — the reason DFT codes use Pulay/Broyden mixing.`;
        if (err < 1e-8 || it > 200) { clearInterval(timer); timer = null; }
      }
      timer = setInterval(step, 120);
    }
    b.querySelector(".ks-go").onclick = run;
    redraw([c1, c2], () => {}); run();
  };

  W.enhancement = function (el) {
    const b = head(el, "Exchange enhancement factors",
      "GGA exchange energy density = LDA × F_x(s), with reduced gradient s = |∇n|/(2k_F n). Compare the enhancement factors of common functionals, and see where real systems sit: s < 1 in the valence region of solids, s ≈ 1–3 in bonds and surfaces, s → ∞ in density tails.");
    const s = sliders(b, [["s0", "reduced gradient s", 0, 5, 0.01, 1]], draw);
    const cv = canvas(b, 620, 270), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const kap = 0.804;
    const F = { "LDA": () => 1, "PBE": (x) => 1 + kap - kap / (1 + 0.21951 * x * x / kap), "PBEsol": (x) => 1 + kap - kap / (1 + (10 / 81) * x * x / kap), "RPBE": (x) => 1 + kap * (1 - Math.exp(-0.21951 * x * x / kap)) };
    function draw() {
      const s0 = s.get().s0, xs = linspace(0, 5, 300);
      plot(cv, { xlim: [0, 5], ylim: [0.9, 1.9], xlabel: "reduced gradient s", ylabel: "F_x(s)", series: Object.entries(F).map(([k, f]) => ({ x: xs, y: xs.map(f), label: k })), vlines: [{ x: s0 }], hlines: [{ y: 1.804, label: "Lieb–Oxford bound (1 + κ)" }] });
      out.innerHTML = `At s = ${s0.toFixed(2)}: ` + Object.entries(F).map(([k, f]) => `${k} ${f(s0).toFixed(3)}`).join(" · ") + `. PBEsol uses the gradient-expansion coefficient μ = 10/81 (better for slowly varying densities and lattice constants); RPBE saturates faster (better adsorption energies). For the hydrogen atom s ranges from 0.38 at the nucleus to ∞ in the tail, and PBE recovers 98 % of the exact exchange energy against 86 % for LDA.`;
    }
    redraw([cv], draw); draw();
  };

  function jacobiEig(Ain) { // real symmetric eigenvalues (small matrices)
    const n = Ain.length, A = Ain.map((r) => Float64Array.from(r));
    for (let sw = 0; sw < 60; sw++) { let off = 0; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += A[i][j] * A[i][j]; if (off < 1e-20) break;
      for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) { if (Math.abs(A[p][q]) < 1e-14) continue; const th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s2 = t * c;
        for (let k = 0; k < n; k++) { const a1 = A[k][p], a2 = A[k][q]; A[k][p] = c * a1 - s2 * a2; A[k][q] = s2 * a1 + c * a2; } for (let k = 0; k < n; k++) { const a1 = A[p][k], a2 = A[q][k]; A[p][k] = c * a1 - s2 * a2; A[q][k] = s2 * a1 + c * a2; } } }
    return A.map((r, i) => r[i]).sort((a, b) => a - b);
  }
  W._util.jacobiEig = jacobiEig;
  W.pwconv = function (el) {
    const b = head(el, "Plane-wave convergence and why pseudopotentials are smooth",
      "A 1D crystal (lattice constant 3 bohr) of Gaussian wells −V₀exp(−x²/2σ²). The lowest band energy at k = 0 is computed with all plane waves below a cutoff. Narrow (σ small, 'hard') wells — like a bare nucleus — need many plane waves; smoothing the well, as a pseudopotential does, makes convergence fast.");
    const s = sliders(b, [["sig", "well width σ (bohr)", 0.08, 1, 0.01, 0.6], ["V0", "depth V₀ (Ha)", 0.5, 20, 0.5, 2]], draw);
    const cv = canvas(b, 620, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const a = 3;
    function E0(sig, V0, nG) { // G = 2 pi m / a, m = -nG..nG ; V(G) = -V0 sig sqrt(2 pi)/a exp(-G^2 sig^2 /2)
      const ms = []; for (let m = -nG; m <= nG; m++) ms.push(m);
      const H = ms.map((m) => ms.map((m2) => { const g = (2 * PI * (m - m2)) / a; return -V0 * sig * Math.sqrt(2 * PI) / a * Math.exp(-g * g * sig * sig / 2) + (m === m2 ? 0.5 * (2 * PI * m / a) ** 2 : 0); }));
      return jacobiEig(H)[0];
    }
    function draw() {
      const v = s.get(), ns = [1, 2, 3, 4, 6, 8, 10, 13, 16, 20];
      const Es = ns.map((n) => E0(v.sig, v.V0, n)), ref = E0(v.sig, v.V0, 26);
      const ecut = ns.map((n) => 0.5 * (2 * PI * n / a) ** 2), err = Es.map((e) => Math.max(e - ref, 1e-12));
      plot(cv, { xlim: [0, Math.max(...ecut)], ylim: [1e-10, 10], logy: true, xlabel: "cutoff E_cut (Ha)", ylabel: "error of lowest band (Ha)", series: [{ x: ecut, y: err, points: true, r: 4 }, { x: ecut, y: err }], hlines: [{ y: 1e-3, label: "1 mHa" }] });
      const need = ecut.find((_, i) => err[i] < 1e-3);
      out.innerHTML = `Converged lowest band energy ≈ ${ref.toFixed(5)} Ha. Cutoff needed for 1 mHa accuracy: <b>${need ? need.toFixed(0) + " Ha" : "> " + Math.max(...ecut).toFixed(0) + " Ha"}</b>. The error falls like the Fourier transform of the potential, exp(−G²σ²/2): halving σ quadruples the required cutoff. Real nuclei (σ → 0 with a Coulomb singularity) make all-electron plane-wave calculations impractical, which is why every plane-wave code uses pseudopotentials or PAW.`;
    }
    redraw([cv], draw); draw();
  };

  function erfc(x) { const z = Math.abs(x), t = 1 / (1 + 0.5 * z); const r = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))))))))); return x >= 0 ? r : 2 - r; }
  W.smearing = function (el) {
    const b = head(el, "Smearing functions",
      "Occupation f(x) against x = (ε − μ)/σ for the four common schemes. Methfessel–Paxton overshoots above 1 and below 0; cold (Marzari–Vanderbilt) smearing is asymmetric but never negative. The right panel shows the error of a smeared band-energy integral for a free-electron-like 1D band as σ shrinks.");
    const s = sliders(b, [["sig", "smearing σ (eV) for the right panel marker", 0.01, 0.5, 0.01, 0.1]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-row"; b.appendChild(wrap);
    const c1 = canvas(wrap, 320, 250), c2 = canvas(wrap, 320, 250), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const fd = (x) => 1 / (Math.exp(x) + 1), ga = (x) => 0.5 * erfc(x), mp = (x) => 0.5 * erfc(x) - x * Math.exp(-x * x) / (2 * Math.sqrt(PI));
    const mv = (x) => { const y = x + 1 / Math.SQRT2; return 0.5 * erfc(y) + Math.exp(-y * y) / Math.sqrt(2 * PI); };
    const fns = [["Fermi–Dirac", fd], ["Gaussian", ga], ["Methfessel–Paxton 1", mp], ["cold (MV)", mv]];
    // energy of states eps in [-1,1] eV (flat DOS times eps^2 weight to make it nontrivial), mu = 0.2
    function Eerr(f, sg) { const n = 4000; let e = 0, e0 = 0; for (let i = 0; i < n; i++) { const x = -1 + 2 * (i + 0.5) / n, g = 1 + x * x; e += g * x * f((x - 0.2) / sg); e0 += g * x * (x < 0.2 ? 1 : 0); } return Math.abs(e - e0) * 2 / n; }
    function draw() {
      const xs = linspace(-4, 4, 300);
      plot(c1, { xlim: [-4, 4], ylim: [-0.15, 1.15], xlabel: "x = (ε − μ)/σ", ylabel: "f(x)", series: fns.map(([n, f]) => ({ x: xs, y: xs.map(f), label: n })) });
      const sgs = linspace(Math.log10(0.01), Math.log10(0.5), 25).map((t) => 10 ** t);
      plot(c2, { xlim: [0.01, 0.5], ylim: [1e-9, 1], logy: true, xlabel: "σ (eV)", ylabel: "|E(σ) − E(0)|", series: fns.map(([n, f]) => ({ x: sgs, y: sgs.map((g) => Math.max(Eerr(f, g), 1e-12)), label: n })), vlines: [{ x: s.get().sig }] });
      const g = s.get().sig;
      out.innerHTML = `At σ = ${g.toFixed(2)} eV the band-energy errors are: ` + fns.map(([n, f]) => `${n} ${Eerr(f, g).toExponential(1)}`).join(", ") + ". Methfessel–Paxton and cold smearing cancel the leading σ² error, so a larger σ (and a coarser k-grid) gives the same accuracy.";
    }
    redraw([c1, c2], draw); draw();
  };

  W.wannierinterp = function (el) {
    const b = head(el, "Wannier interpolation from a coarse k-grid",
      "Bands of a 1D crystal of Gaussian wells (a = 3 bohr, σ = 0.6) computed exactly (line) and on a coarse grid of N_k points (dots). The coarse values are Fourier transformed into hoppings h(R) (right, log scale) and summed back at every k (dashed). Deeper wells give more localised Wannier functions, faster-decaying hoppings and a better interpolation.");
    const s = sliders(b, [["Nk", "coarse grid N_k", 3, 16, 1, 6], ["V0", "well depth V₀ (Ha)", 0.3, 6, 0.1, 2], ["band", "band index", 1, 3, 1, 1]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-row"; b.appendChild(wrap);
    const c1 = canvas(wrap, 340, 250), c2 = canvas(wrap, 300, 250), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const a = 3, sg = 0.6, nG = 7;
    function band(k, V0, n) { const ms = []; for (let m = -nG; m <= nG; m++) ms.push(m);
      const H = ms.map((m) => ms.map((m2) => { const g = 2 * PI * (m - m2) / a; return -V0 * sg * Math.sqrt(2 * PI) / a * Math.exp(-g * g * sg * sg / 2) + (m === m2 ? 0.5 * (k + 2 * PI * m / a) ** 2 : 0); }));
      return W._util.jacobiEig(H)[n - 1]; }
    function draw() {
      const v = s.get(), Nk = Math.round(v.Nk), n = Math.round(v.band);
      const kc = [], ec = []; for (let j = 0; j < Nk; j++) { let k = 2 * PI * j / (Nk * a); if (k > PI / a + 1e-9) k -= 2 * PI / a; kc.push(k); ec.push(band(k, v.V0, n)); }
      const half = Math.floor(Nk / 2), Rs = [], hR = [], wt = [];
      for (let R = -half; R <= half; R++) { let re = 0; for (let j = 0; j < Nk; j++) re += Math.cos(kc[j] * R * a) * ec[j]; Rs.push(R); hR.push(re / Nk); wt.push(Nk % 2 === 0 && Math.abs(R) === half ? 0.5 : 1); }
      const kf = linspace(-PI / a, PI / a, 121), ex = kf.map((k) => band(k, v.V0, n)), ip = kf.map((k) => Rs.reduce((acc, R, i) => acc + wt[i] * hR[i] * Math.cos(k * R * a), 0));
      const lo = Math.min(...ex, ...ip), hi = Math.max(...ex, ...ip), pad = 0.08 * (hi - lo) + 1e-3;
      plot(c1, { xlim: [-PI / a, PI / a], ylim: [lo - pad, hi + pad], xlabel: "k (bohr⁻¹)", ylabel: "E (Ha)", series: [{ x: kf, y: ex, label: "exact" }, { x: kf, y: ip, dash: [5, 4], label: "interpolated" }, { x: kc, y: ec, points: true, r: 4, noline: true }] });
      const pos = Rs.filter((R) => R >= 0), hp = pos.map((R) => Math.max(Math.abs(hR[Rs.indexOf(R)]), 1e-12));
      plot(c2, { xlim: [0, Math.max(1, half)], ylim: [1e-8, 10], logy: true, xlabel: "R (cells)", ylabel: "|h(R)| (Ha)", series: [{ x: pos, y: hp, points: true, r: 4 }] });
      const err = Math.max(...ex.map((e, i) => Math.abs(e - ip[i])));
      out.innerHTML = `Largest interpolation error: <b>${err.toExponential(1)} Ha</b> (${(err * 27211).toFixed(err * 27211 < 10 ? 2 : 0)} meV). The nearest-neighbour hopping is ${Math.abs(hR[Rs.indexOf(1)] || 0).toExponential(2)} Ha; each further neighbour is smaller by roughly ${hp.length > 2 && hp[1] > 0 ? (hp[1] / Math.max(hp[2], 1e-12)).toFixed(0) : "–"}×.`;
    }
    redraw([c1, c2], draw); draw();
  };

  W.scflevel = function (el) {
    const b = head(el, "A self-consistent level: charging and rectification",
      "One spin-degenerate level ε₀ above E_F between wide-band leads, with bias split μ_L = +V/2, μ_R = −V/2. The level moves with its own charge, ε = ε₀ + U(n − n₀) + (½ − η)V, where η is the fraction of the bias dropped at the left contact. The solid curve is self-consistent; the dashed one ignores charging (U = 0). Make the contacts asymmetric and turn on U to see the I–V curve rectify.");
    const s = sliders(b, [["e0", "level ε₀ (eV)", 0, 1.5, 0.05, 0.5], ["gL", "Γ_L (eV)", 0.005, 0.2, 0.005, 0.1], ["gR", "Γ_R (eV)", 0.005, 0.2, 0.005, 0.02], ["U", "charging energy U (eV)", 0, 2, 0.05, 1], ["eta", "η (bias drop at left contact)", 0, 1, 0.05, 0.5]], draw);
    const cv = canvas(b, 620, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const occ = (e, gL, gR, mL, mR) => { const g = gL + gR; return 2 * (gL * (0.5 + Math.atan(2 * (mL - e) / g) / PI) + gR * (0.5 + Math.atan(2 * (mR - e) / g) / PI)) / g; };
    const cur = (e, gL, gR, mL, mR) => { const g = gL + gR; return 77.48 * 2 * gL * gR / g * (Math.atan(2 * (mL - e) / g) - Math.atan(2 * (mR - e) / g)); }; // 2e/h = 77.48 uA/V
    function solveV(V, v, U) {
      const n0 = occ(v.e0, v.gL, v.gR, 0, 0); let n = n0, e = v.e0;
      for (let i = 0; i < 400; i++) { e = v.e0 + U * (n - n0) + (0.5 - v.eta) * V; const nn = occ(e, v.gL, v.gR, V / 2, -V / 2); if (Math.abs(nn - n) < 1e-9) break; n += 0.2 * (nn - n); }
      return cur(e, v.gL, v.gR, V / 2, -V / 2);
    }
    function draw() {
      const v = s.get(), Vs = linspace(-3, 3, 241);
      const I1 = Vs.map((V) => solveV(V, v, v.U)), I0 = Vs.map((V) => solveV(V, v, 0));
      const m = Math.max(...I1.map(Math.abs), ...I0.map(Math.abs), 1e-3);
      plot(cv, { xlim: [-3, 3], ylim: [-1.1 * m, 1.1 * m], xlabel: "bias V (V)", ylabel: "current I (μA)", series: [{ x: Vs, y: I1, label: "self-consistent" }, { x: Vs, y: I0, dash: [5, 4], label: "U = 0" }] });
      const ip = solveV(3, v, v.U), im = solveV(-3, v, v.U);
      out.innerHTML = `At ±3 V: I(+3 V) = ${ip.toFixed(2)} μA, I(−3 V) = ${im.toFixed(2)} μA, rectification ratio |I(+)/I(−)| = <b>${Math.abs(ip / im).toFixed(2)}</b>. The saturated current is (2e/ħ)·Γ_LΓ_R/Γ; charging shifts the bias at which the level enters the window, and that shift depends on which contact fills the level.`;
    }
    redraw([cv], draw); draw();
  };

  W.blochgruneisen = function (el) {
    const b = head(el, "Resistivity of a metal: Bloch–Grüneisen plus impurities",
      "ρ(T) = ρ₀ + A·4(T/Θ)⁵∫₀^{Θ/T} x⁵/[(eˣ−1)(1−e⁻ˣ)]dx, normalised so that ρ − ρ₀ → A·T/Θ at high T. The right panel shows the phonon part on log–log axes: slope 5 at low T, slope 1 at high T.");
    const s = sliders(b, [["th", "Bloch–Grüneisen temperature Θ (K)", 50, 600, 10, 300], ["r0", "residual resistivity ρ₀ (μΩ·cm)", 0, 5, 0.1, 0.5], ["A", "coupling A (μΩ·cm)", 1, 20, 0.5, 6]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-row"; b.appendChild(wrap);
    const c1 = canvas(wrap, 320, 250), c2 = canvas(wrap, 320, 250), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function F(T, th) { const X = th / T, n = 400; let sm = 0; for (let i = 0; i < n; i++) { const x = (i + 0.5) * X / n; sm += x ** 5 / (Math.expm1(x) * -Math.expm1(-x)); } return 4 * (T / th) ** 5 * sm * X / n; }
    function draw() {
      const v = s.get(), Ts = linspace(1, 600, 200), rho = Ts.map((T) => v.r0 + v.A * F(T, v.th));
      plot(c1, { xlim: [0, 600], ylim: [0, Math.max(...rho) * 1.05], xlabel: "T (K)", ylabel: "ρ (μΩ·cm)", series: [{ x: Ts, y: rho }], hlines: [{ y: v.r0, label: "ρ₀" }], vlines: [{ x: v.th, label: "Θ" }] });
      const Tl = linspace(Math.log10(2), Math.log10(2000), 120).map((t) => 10 ** t), rp = Tl.map((T) => v.A * F(T, v.th));
      plot(c2, { xlim: [Math.log10(2), Math.log10(2000)], ylim: [1e-8, 100], logy: true, xlabel: "log₁₀ T (K)", ylabel: "ρ − ρ₀ (μΩ·cm)", series: [{ x: Tl.map((T) => Math.log10(T)), y: rp }], vlines: [{ x: Math.log10(v.th), label: "Θ" }] });
      const r300 = v.r0 + v.A * F(300, v.th), r4 = v.r0 + v.A * F(4.2, v.th);
      out.innerHTML = `Residual resistance ratio ρ(300 K)/ρ(4.2 K) = <b>${(r300 / r4).toFixed(1)}</b>. At 10 K the phonon part is ${(v.A * F(10, v.th)).toExponential(1)} μΩ·cm, already far below a typical ρ₀: low-temperature resistivity measures disorder, high-temperature resistivity measures electron–phonon coupling.`;
    }
    redraw([c1, c2], draw); draw();
  };

  W.tiengordon = function (el) {
    const b = head(el, "Photon-assisted tunnelling through a resonant level",
      "A level 0.3 eV above E_F with Γ = 20 meV gives a conductance peak at V = 0.6 V (symmetric bias). An AC drive of amplitude α = eV_ac/ħΩ on one lead splits it into sidebands at V = 0.6 ± 2nħΩ/e with weights J_n(α)² (Tien–Gordon).");
    const s = sliders(b, [["alpha", "drive strength α = eV_ac/ħΩ", 0, 4, 0.05, 1.2], ["hw", "photon energy ħΩ (meV)", 10, 120, 5, 50]], draw);
    const cv = canvas(b, 620, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const J = (n, x) => { const m = 400; let sm = 0; for (let i = 0; i < m; i++) { const t = (i + 0.5) * PI / m; sm += Math.cos(n * t - x * Math.sin(t)); } return sm / m; };
    const e0 = 0.3, g = 0.02, I0 = (V) => (2 * 0.25 * g * g / g) * (Math.atan(2 * (V / 2 - e0) / g) - Math.atan(2 * (-V / 2 - e0) / g));
    function draw() {
      const v = s.get(), hw = v.hw / 1000, Vs = linspace(0, 1.2, 600), Js = []; for (let n = -12; n <= 12; n++) Js.push([n, J(n, v.alpha) ** 2]);
      const Iac = Vs.map((V) => Js.reduce((a, [n, w]) => a + w * I0(V + 2 * n * hw), 0)), dV = Vs[1] - Vs[0];
      const G0 = Vs.map((V) => (I0(V + dV / 2) - I0(V - dV / 2)) / dV), G1 = Vs.map((V, i) => (Js.reduce((a, [n, w]) => a + w * (I0(V + dV / 2 + 2 * n * hw) - I0(V - dV / 2 + 2 * n * hw)), 0)) / dV);
      plot(cv, { xlim: [0, 1.2], ylim: [0, Math.max(...G0) * 1.05], xlabel: "bias V (V)", ylabel: "dI/dV (arb.)", series: [{ x: Vs, y: G0, dash: [5, 4], label: "no drive" }, { x: Vs, y: G1, label: "with drive" }] });
      out.innerHTML = `Sideband weights: J₀² = ${Js[12][1].toFixed(3)}, J₁² = ${Js[13][1].toFixed(3)}, J₂² = ${Js[14][1].toFixed(3)}. The factor 2 in the sideband spacing comes from the symmetric bias: the level enters the window when V/2 = ε₀ ± nħΩ. At α ≈ 2.40 the central peak disappears (J₀ = 0).`;
    }
    redraw([cv], draw); draw();
  };

  W.sizeconsistency = function (el) {
    const b = head(el, "Size consistency: CID versus coupled cluster",
      "N identical, non-interacting two-electron fragments. Each has a reference and one double excitation (coupling K, energy 2Δ). Full CI and CCD give exactly N times the fragment correlation energy; CID, which cannot describe simultaneous excitations on different fragments, recovers a vanishing fraction as N grows.");
    const s = sliders(b, [["K", "coupling K (Ha)", 0.02, 0.5, 0.01, 0.15], ["D", "gap Δ (Ha)", 0.2, 2, 0.05, 0.6]], draw);
    const cv = canvas(b, 620, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function draw() {
      const v = s.get(), Ns = linspace(1, 200, 200), E1 = v.D - Math.sqrt(v.D * v.D + v.K * v.K);
      const frac = Ns.map((N) => (v.D - Math.sqrt(v.D * v.D + N * v.K * v.K)) / (N * E1));
      plot(cv, { xlim: [1, 200], ylim: [0, 1.05], xlabel: "number of fragments N", ylabel: "E_corr / exact", series: [{ x: Ns, y: Ns.map(() => 1), label: "CCD = FCI" }, { x: Ns, y: frac, label: "CID" }] });
      const n50 = Ns.find((N, i) => frac[i] < 0.5);
      out.innerHTML = `Fragment correlation energy E₁ = ${(E1 * 27.2114).toFixed(3)} eV. CID drops below half of the exact correlation energy at <b>N ≈ ${n50 ? n50.toFixed(0) : "> 200"}</b> fragments. For 100 water molecules this error would be several eV: the reason truncated CI is no longer used for large systems.`;
    }
    redraw([cv], draw); draw();
  };

  W.qibenzene = function (el) {
    const b = head(el, "Quantum interference in benzene",
      "Hückel benzene (β = −2.7 eV) with wide-band leads (broadening Γ) attached to atom 1 and to the ortho, meta or para atom. Meta connection puts both contacts on the same sublattice: the paths cancel at the gap centre and the transmission has an antiresonance.");
    const s = sliders(b, [["g", "lead broadening Γ (eV)", 0.02, 1.5, 0.01, 0.3], ["ef", "Fermi level E_F (eV)", -2, 2, 0.05, 0]], draw);
    const cv = canvas(b, 620, 270), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function Tcalc(E, j, g) { // solve (E - H - Sigma) x = e_j by complex Gaussian elimination; G_0j = x_0
      const n = 6, A = [];
      for (let r = 0; r < n; r++) { A.push([]); for (let c = 0; c < n; c++) A[r].push([(r === c ? E : 0) + (((Math.abs(r - c) === 1) || (Math.abs(r - c) === 5)) ? 2.7 : 0), 0]); A[r].push([r === j ? 1 : 0, 0]); }
      A[0][0][1] += g / 2; A[j][j][1] += g / 2;
      for (let c = 0; c < n; c++) { let p = c; for (let r = c + 1; r < n; r++) if (C.abs2(A[r][c]) > C.abs2(A[p][c])) p = r; [A[c], A[p]] = [A[p], A[c]];
        for (let r = c + 1; r < n; r++) { const f = C.div(A[r][c], A[c][c]); for (let k = c; k <= n; k++) A[r][k] = C.sub(A[r][k], C.mul(f, A[c][k])); } }
      const x = new Array(n);
      for (let r = n - 1; r >= 0; r--) { let acc = A[r][n]; for (let k = r + 1; k < n; k++) acc = C.sub(acc, C.mul(A[r][k], x[k])); x[r] = C.div(acc, A[r][r]); }
      return g * g * C.abs2(x[0]);
    }
    function draw() {
      const v = s.get(), Es = linspace(-7, 7, 561), cons = [["ortho", 1], ["meta", 2], ["para", 3]];
      plot(cv, { xlim: [-7, 7], ylim: [1e-6, 1.5], logy: true, xlabel: "energy E (eV)", ylabel: "transmission T(E)", series: cons.map(([nm, j]) => ({ x: Es, y: Es.map((E) => Math.max(Tcalc(E, j, v.g), 1e-12)), label: nm })), vlines: [{ x: v.ef, label: "E_F" }] });
      out.innerHTML = "At E_F: " + cons.map(([nm, j]) => `${nm} T = ${Tcalc(v.ef, j, v.g).toExponential(2)}`).join(", ") + ". Move E_F towards a molecular level and the meta suppression weakens: the zero sits exactly at the gap centre.";
    }
    redraw([cv], draw); draw();
  };

  W.coulombdiamond = function (el) {
    const b = head(el, "Coulomb diamonds of a spin-degenerate level",
      "Sequential-tunnelling dI/dV (colour, log scale) of a single orbital with charging energy U, versus gate voltage V_g (horizontal) and bias V (vertical, symmetric). Inside the white diamonds the charge is frozen. Make the couplings asymmetric to see the spin-degeneracy rectification: the edges become unequal in brightness for the two bias signs.");
    const s = sliders(b, [["U", "charging energy U (meV)", 2, 20, 0.5, 10], ["kT", "temperature k_BT (meV)", 0.05, 2, 0.05, 0.3], ["asym", "coupling asymmetry Γ_L/Γ_R", 0.1, 10, 0.1, 1]], draw);
    const cv = canvas(b, 620, 380), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const f = (x) => 1 / (1 + Math.exp(Math.max(-700, Math.min(700, x))));
    function current(V, Vg, v) {
      const gL = Math.sqrt(v.asym), gR = 1 / Math.sqrt(v.asym), a1 = -Vg, a2 = -Vg + v.U, kT = v.kT;
      const fL1 = f((a1 - V / 2) / kT), fR1 = f((a1 + V / 2) / kT), fL2 = f((a2 - V / 2) / kT), fR2 = f((a2 + V / 2) / kT);
      // states 0, 1 (either spin, combined weight), 2 ; rates
      const r01 = 2 * (gL * fL1 + gR * fR1), r10 = gL * (1 - fL1) + gR * (1 - fR1), r12 = gL * fL2 + gR * fR2, r21 = 2 * (gL * (1 - fL2) + gR * (1 - fR2));
      // detailed stationary: P1 = P0 r01/r10 ; P2 = P1 r12/r21
      let p0 = 1, p1 = r10 > 0 ? r01 / r10 : 1e12, p2 = r21 > 0 ? p1 * r12 / r21 : 1e12; const z = p0 + p1 + p2; p0 /= z; p1 /= z; p2 /= z;
      return 2 * gL * fL1 * p0 - gL * (1 - fL1) * p1 + gL * fL2 * p1 - 2 * gL * (1 - fL2) * p2;
    }
    function draw() {
      const v = s.get(), ctx = cv.ctx, W2 = 620, H2 = 380, L = 50, B = 36, nx = 150, ny = 110;
      const Vgmin = -0.6 * v.U, Vgmax = 1.6 * v.U, Vmax = 1.4 * v.U;
      ctx.clearRect(0, 0, W2, H2);
      const dx = (W2 - L - 10) / nx, dy = (H2 - B - 10) / ny; let gmax = 1e-12; const Gm = [];
      for (let i = 0; i < nx; i++) { Gm.push([]); const Vg = Vgmin + (i + 0.5) * (Vgmax - Vgmin) / nx;
        for (let j = 0; j < ny; j++) { const V = -Vmax + (j + 0.5) * 2 * Vmax / ny, h = 1e-3 * v.U; const g = (current(V + h, Vg, v) - current(V - h, Vg, v)) / (2 * h); Gm[i].push(g); gmax = Math.max(gmax, Math.abs(g)); } }
      for (let i = 0; i < nx; i++) for (let j = 0; j < ny; j++) { const t = Math.max(0, Math.min(1, 1 + Math.log10(Math.abs(Gm[i][j]) / gmax + 1e-12) / 2.2)); const r = Math.round(255 - 220 * t), gg = Math.round(255 - 170 * t), bb = Math.round(255 - 60 * t);
        ctx.fillStyle = `rgb(${r},${gg},${bb})`; ctx.fillRect(L + i * dx, 10 + (ny - 1 - j) * dy, dx + 0.6, dy + 0.6); }
      ctx.fillStyle = css("--ink"); ctx.font = "12px system-ui"; ctx.fillText("gate voltage V_g (meV)", W2 / 2 - 60, H2 - 6); ctx.save(); ctx.translate(14, H2 / 2 + 30); ctx.rotate(-PI / 2); ctx.fillText("bias V (meV)", 0, 0); ctx.restore();
      ctx.font = "11px system-ui"; [Vgmin, 0, v.U, Vgmax].forEach((x) => ctx.fillText(x.toFixed(1), L + (x - Vgmin) / (Vgmax - Vgmin) * (W2 - L - 10) - 8, H2 - 22));
      [-Vmax, 0, Vmax].forEach((y) => ctx.fillText(y.toFixed(1), 18, 10 + (1 - (y + Vmax) / (2 * Vmax)) * (H2 - B - 10) + 4));
      const Ip = current(1.2 * v.U, 0.5 * v.U, v), Im = current(-1.2 * v.U, 0.5 * v.U, v);
      out.innerHTML = `Diamond height = U = ${v.U.toFixed(1)} meV (zero-bias peaks at V_g = 0 and V_g = U). At V = ±1.2U in the middle of the diamond, |I(+)/I(−)| = <b>${Math.abs(Ip / Im).toFixed(2)}</b>; asymmetric coupling plus spin degeneracy makes the current rectify.`;
    }
    redraw([cv], draw); draw();
  };

  W.kondo = function (el) {
    const b = head(el, "Kondo effect in a quantum dot",
      "Linear conductance of a spin-½ dot in its Kondo valley versus temperature. T_K from Haldane's formula k_BT_K = √(UΓ/2)·exp[πε_d(ε_d+U)/(2ΓU)]; G(T) from the universal NRG-fitted form G₀[1 + (2^{1/s}−1)(T/T_K)²]^{−s}, s = 0.22. Lowering the temperature below T_K lifts the Coulomb blockade up to the unitary limit 2e²/h.");
    const s = sliders(b, [["U", "charging energy U (meV)", 0.5, 5, 0.1, 2], ["G", "level width Γ (meV)", 0.05, 1, 0.01, 0.3], ["x", "gate position ε_d/U (−0.5 = valley centre)", -0.95, -0.05, 0.01, -0.5], ["asym", "coupling asymmetry Γ_L/Γ_R", 0.05, 1, 0.01, 1]], draw);
    const cv = canvas(b, 620, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const kB = 0.08617; // meV per K
    const TK = (U, G, e) => Math.sqrt(U * G / 2) * Math.exp(Math.PI * e * (e + U) / (2 * G * U)) / kB;
    function draw() {
      const v = s.get(), lt = linspace(-3, 2, 300), Ts = lt.map((x) => 10 ** x), G0 = 4 * v.asym / (1 + v.asym) ** 2, sg = 0.22;
      const curve = (e) => { const tk = TK(v.U, v.G, e); return Ts.map((T) => G0 / Math.pow(1 + (2 ** (1 / sg) - 1) * (T / tk) ** 2, sg)); };
      const series = [{ x: lt, y: curve(v.x * v.U), label: "this gate position" }];
      if (Math.abs(v.x + 0.5) > 0.02) series.push({ x: lt, y: curve(-0.5 * v.U), dash: [5, 4], label: "valley centre" });
      plot(cv, { xlim: [-3, 2], ylim: [0, 1.05], xlabel: "log₁₀ T (K)", ylabel: "G / (2e²/h)", series });
      const tk = TK(v.U, v.G, v.x * v.U);
      out.innerHTML = `T_K = <b>${tk < 1e-3 ? tk.toExponential(2) : tk.toPrecision(3)} K</b> (U/Γ = ${(v.U / v.G).toFixed(1)}). Unitary-limit conductance with this coupling asymmetry: ${G0.toFixed(2)} × 2e²/h. T_K is smallest in the middle of the valley and rises steeply towards the charge-degeneracy points.`;
    }
    redraw([cv], draw); draw();
  };

  W.gutzwiller = function (el) {
    const b = head(el, "Gutzwiller approximation: quasiparticle weight versus U and filling",
      "Paramagnetic Gutzwiller approximation for the Hubbard model with a semicircular band (half-bandwidth 1). At half filling Z vanishes at the Brinkman–Rice point U_c = 32/3π ≈ 3.40; any doping keeps the system metallic, with Z → 2δ/(1+δ) at large U.");
    const s = sliders(b, [["n", "filling n (electrons per site)", 0.5, 1, 0.01, 0.9]], draw);
    const cv = canvas(b, 620, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const M = 4000, Eg = linspace(-1, 1, M + 1), rho = Eg.map((e) => 2 / PI * Math.sqrt(Math.max(0, 1 - e * e)));
    function ekin(n) { let c = 0, k = 0; const dE = 2 / M; for (let i = 0; i < M && c < n / 2; i++) { c += rho[i] * dE; k += Eg[i] * rho[i] * dE; } return 2 * k; }
    function Zof(U, n) { const ns = n / 2, e0 = ekin(n), lo = Math.max(0, n - 1); let best = 1e9, Z = 1;
      for (let j = 1; j < 2000; j++) { const d = lo + (ns - lo) * j / 2000, q = (Math.sqrt((ns - d) * (1 - n + d)) + Math.sqrt((ns - d) * d)) ** 2 / (ns * (1 - ns)), E = q * e0 + U * d; if (E < best) { best = E; Z = q; } }
      return Z; }
    function draw() {
      const v = s.get(), Us = linspace(0, 10, 101);
      const ser = [{ x: Us, y: Us.map((U) => Zof(U, v.n)), label: `n = ${v.n.toFixed(2)}` }, { x: Us, y: Us.map((U) => Zof(U, 1.0)), dash: [5, 4], label: "half filling" }];
      const dl = 1 - v.n; if (dl > 0) ser.push({ x: [0, 10], y: [2 * dl / (1 + dl), 2 * dl / (1 + dl)], dash: [2, 3], label: "U → ∞ limit" });
      plot(cv, { xlim: [0, 10], ylim: [0, 1.02], xlabel: "U (half-bandwidth units)", ylabel: "Z = q", series: ser, vlines: [{ x: 32 / (3 * PI), label: "U_c" }] });
      out.innerHTML = `At U = 4: Z = ${Zof(4, v.n).toFixed(3)} for n = ${v.n.toFixed(2)} (effective mass m*/m = ${(1 / Math.max(Zof(4, v.n), 1e-9)).toFixed(1)}). Doping δ = ${dl.toFixed(2)} gives a large-U Drude weight proportional to 2δ/(1+δ) = ${(2 * dl / (1 + dl)).toFixed(3)}.`;
    }
    redraw([cv], draw); draw();
  };

  W.luttinger = function (el) {
    const b = head(el, "A barrier in a Luttinger liquid",
      "Left: linear conductance of a spinless Luttinger liquid with a weak barrier λ₀, from the two RG asymptotes: weak-barrier G ≈ G₀[1 − (T*/T)^{2(1−K)}] above the crossover T* = λ₀^{1/(1−K)}, and end-to-end tunnelling G ∝ (T/T*)^{2(1/K−1)} below it. Right: tunnelling exponents into the end of a wire versus K for 1, 2 and 4 channels.");
    const s = sliders(b, [["K", "Luttinger parameter K", 0.2, 1.5, 0.01, 0.6], ["lam", "bare barrier λ₀", 0.01, 0.5, 0.01, 0.1]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-row"; b.appendChild(wrap);
    const c1 = canvas(wrap, 330, 250), c2 = canvas(wrap, 300, 250), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function draw() {
      const v = s.get(), lt = linspace(-6, 0, 300);
      let ser;
      if (v.K < 1) { const Ts = Math.pow(v.lam, 1 / (1 - v.K));
        const weak = lt.map((x) => { const T = 10 ** x, g = 1 - Math.pow(Ts / T, 2 * (1 - v.K)); return T > 1.5 * Ts ? Math.max(g, 0) : NaN; });
        const strong = lt.map((x) => { const T = 10 ** x, g = Math.pow(T / Ts, 2 * (1 / v.K - 1)); return T < Ts / 1.5 ? Math.min(g, 1) : NaN; });
        ser = [{ x: lt, y: weak, label: "weak barrier" }, { x: lt, y: strong, label: "cut wire" }];
        out.innerHTML = `T* = λ₀^{1/(1−K)} = <b>${Ts.toExponential(2)}</b> (bandwidth units). Below T* the conductance vanishes as T^${(2 * (1 / v.K - 1)).toFixed(2)}: repulsion makes the barrier relevant.`;
      } else { ser = [{ x: lt, y: lt.map((x) => Math.min(1, 1 - v.lam * v.lam * Math.pow(10 ** x, 2 * (v.K - 1)))), label: "weak barrier" }];
        out.innerHTML = `K ≥ 1: the barrier is irrelevant (or marginal at K = 1) and the conductance heals towards G₀ at low temperature.`; }
      plot(c1, { xlim: [-6, 0], ylim: [0, 1.05], xlabel: "log₁₀ T", ylabel: "G / G₀", series: ser });
      const Ks = linspace(0.15, 1, 100);
      plot(c2, { xlim: [0.15, 1], ylim: [0, 3], xlabel: "K", ylabel: "α_end", series: [1, 2, 4].map((N) => ({ x: Ks, y: Ks.map((k) => (1 / k - 1) / N), label: `N = ${N}` })), vlines: [{ x: v.K }] });
    }
    redraw([c1, c2], draw); draw();
  };

  W.isinglive = function (el) {
    const b = head(el, "The 2D Ising model, live",
      "Metropolis (local flips) or Wolff (cluster flips) on a 96 × 96 torus. Near T_c ≈ 2.269 the domains are fractal on all scales; local updates crawl (critical slowing down) while the cluster algorithm decorrelates in a few steps.");
    const s = sliders(b, [["T", "temperature T (J/k_B)", 1.5, 3.5, 0.01, 2.27]], () => {});
    const row = document.createElement("div"); row.className = "w-row"; b.appendChild(row);
    const btn = document.createElement("button"); btn.className = "btn small ghost"; btn.textContent = "Switch to Wolff"; row.appendChild(btn);
    const cv = canvas(b, 384, 384), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const L = 96; let spin = new Int8Array(L * L).map(() => (Math.random() < 0.5 ? 1 : -1)), wolffMode = false, mhist = [];
    btn.onclick = () => { wolffMode = !wolffMode; btn.textContent = wolffMode ? "Switch to Metropolis" : "Switch to Wolff"; };
    const idx = (i, j) => ((i + L) % L) * L + ((j + L) % L);
    function metroSweep(T) { for (let n = 0; n < L * L; n++) { const i = (Math.random() * L) | 0, j = (Math.random() * L) | 0, k = idx(i, j);
      const nb = spin[idx(i + 1, j)] + spin[idx(i - 1, j)] + spin[idx(i, j + 1)] + spin[idx(i, j - 1)], dE = 2 * spin[k] * nb;
      if (dE <= 0 || Math.random() < Math.exp(-dE / T)) spin[k] = -spin[k]; } }
    function wolffStep(T) { const p = 1 - Math.exp(-2 / T); let flipped = 0;
      while (flipped < L * L) { const i0 = (Math.random() * L) | 0, j0 = (Math.random() * L) | 0, s0 = spin[idx(i0, j0)], st = [[i0, j0]]; spin[idx(i0, j0)] = -s0; flipped++;
        while (st.length) { const [a, c] = st.pop(); for (const [x, y] of [[a + 1, c], [a - 1, c], [a, c + 1], [a, c - 1]]) { const k = idx(x, y); if (spin[k] === s0 && Math.random() < p) { spin[k] = -s0; st.push([x, y]); flipped++; } } } } }
    function render() { const ctx = cv.ctx, px = 384 / L; for (let i = 0; i < L; i++) for (let j = 0; j < L; j++) { ctx.fillStyle = spin[i * L + j] > 0 ? "#3b6fd8" : "#f2efe8"; ctx.fillRect(j * px, i * px, px + 0.5, px + 0.5); } }
    let running = true;
    function loop() { if (!document.body.contains(cv.c)) return; const T = s.get().T; if (running) { wolffMode ? wolffStep(T) : metroSweep(T); }
      render(); let m = 0; for (let k = 0; k < L * L; k++) m += spin[k]; m /= L * L; mhist.push(m); if (mhist.length > 200) mhist.shift();
      out.innerHTML = `${wolffMode ? "Wolff (≈ one sweep of cluster flips per frame)" : "Metropolis (one sweep per frame)"} · magnetisation m = ${m.toFixed(3)} · T/T_c = ${(T / 2.269).toFixed(3)}`;
      requestAnimationFrame(loop); }
    redraw([cv], render); render(); requestAnimationFrame(loop);
  };

  W.tbdevice = function (el) {
    const b = head(el, "Landauer transmission of a tight-binding device",
      "A 1D chain (hopping t = 1) joins two ideal leads. Pick a device and its parameters: the Green's-function solver computes T(E) exactly, and the current at bias V from the Landauer formula.");
    b.innerHTML = `<div class="w-row">device <select class="tb-k"><option value="single">single barrier</option><option value="double" selected>double barrier (resonant tunnelling)</option><option value="dot">weakly coupled quantum dot (N sites)</option><option value="anderson">disordered wire (Anderson)</option><option value="step">potential step</option></select></div>`;
    const s = sliders(b, [["h", "barrier height / disorder W", 0, 4, 0.05, 1.5], ["n", "length / well width (sites)", 1, 40, 1, 8], ["V", "bias V (units of t)", 0, 2, 0.02, 0.3], ["kT", "k_BT (units of t)", 0.001, 0.2, 0.001, 0.02], ["seed", "disorder realisation", 1, 50, 1, 1]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-grid2"; b.appendChild(wrap);
    const c1 = canvas(wrap, 360, 260), c2 = canvas(wrap, 300, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    b.querySelector(".tb-k").addEventListener("change", draw);
    function rng(seed) { let x = seed * 2654435761 % 4294967296; return () => ((x = (1664525 * x + 1013904223) % 4294967296) / 4294967296); }
    function device(k, v) {
      const n = Math.round(v.n);
      if (k === "single") return Array(n).fill(v.h);
      if (k === "double") return [v.h, ...Array(n).fill(0), v.h];
      if (k === "dot") return [v.h * 2, ...Array(n).fill(0), v.h * 2];
      if (k === "step") return Array(30).fill(v.h);
      const r = rng(v.seed); return Array(n * 3).fill(0).map(() => v.h * (r() - 0.5));
    }
    function draw() {
      const k = b.querySelector(".tb-k").value, v = s.get(), eps = device(k, v);
      const E = linspace(-2.6, 2.6, 900), T = E.map((e) => (Math.abs(e) < 2 ? chainT(e, eps, 1) : 0));
      plot(c1, { xlim: [-2.6, 2.6], ylim: [0, 1.05], xlabel: "E (units of t)", ylabel: "T(E)", series: [{ x: E, y: T, fill: true }], vlines: [{ x: v.V / 2, label: "μ_L" }, { x: -v.V / 2, label: "μ_R" }] });
      const Vs = linspace(0, 2, 41), Is = Vs.map((V) => { const Ee = linspace(-2, 2, 500); return trapz(Ee.map((e) => chainT(e, eps, 1) * (fermi(e, V / 2, v.kT) - fermi(e, -V / 2, v.kT))), Ee); });
      plot(c2, { xlim: [0, 2], ylim: [0, Math.max(0.05, ...Is) * 1.1], xlabel: "bias V (t/e)", ylabel: "I (2e/h · t)", series: [{ x: Vs, y: Is }], vlines: [{ x: v.V }] });
      const G0 = trapz(E.map((e, i) => T[i] * (fermi(e, 0, v.kT) * (1 - fermi(e, 0, v.kT)) / v.kT)), E);
      let msg = `Linear conductance G = ${G0.toFixed(4)} G₀ (G₀ = 2e²/h = 77.5 μS).`;
      if (k === "double") msg += " Sharp resonances appear where the well supports a quasi-bound state; on resonance a symmetric double barrier transmits perfectly (T = 1) however opaque each barrier is. Raising the bias across a resonance gives a current plateau, and in real devices (with the level pulled down by the bias) negative differential resistance.";
      if (k === "anderson") msg += " Move the realisation slider: T fluctuates wildly from sample to sample, and ⟨ln T⟩ decreases linearly with length (localisation, Module 12).";
      if (k === "dot") msg += " Opaque contacts turn the well into a quantum dot with discrete levels: one Lorentzian (Breit–Wigner) resonance per level.";
      if (k === "step") msg += " A step of height h: states with E inside the lead band but outside the step band are fully reflected.";
      out.innerHTML = msg;
    }
    redraw([c1, c2], draw); draw();
  };

  W.resonant = function (el) {
    const b = head(el, "Single-level resonant transport",
      "One level ε₀ coupled to the left and right leads with broadenings Γ_L, Γ_R. Transmission is a Breit–Wigner Lorentzian; the current saturates at (2e/ħ)Γ_LΓ_R/(Γ_L+Γ_R) once the level is inside the bias window.");
    const s = sliders(b, [["e0", "level ε₀ (eV)", -0.5, 0.5, 0.01, 0.2], ["gL", "Γ_L (meV)", 1, 100, 1, 20], ["gR", "Γ_R (meV)", 1, 100, 1, 20], ["kT", "k_BT (meV)", 1, 60, 1, 10], ["eta", "voltage division η (μ_L = ηeV, μ_R = −(1−η)eV)", 0, 1, 0.05, 0.5]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-grid2"; b.appendChild(wrap);
    const c1 = canvas(wrap, 320, 260), c2 = canvas(wrap, 320, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function draw() {
      const v = s.get(), gL = v.gL / 1000, gR = v.gR / 1000, kT = v.kT / 1000, G = gL + gR;
      const E = linspace(-1, 1, 1500), T = (e0) => E.map((e) => (gL * gR) / ((e - e0) ** 2 + G * G / 4));
      plot(c1, { xlim: [-1, 1], ylim: [0, 1.05], xlabel: "E (eV)", ylabel: "T(E)", series: [{ x: E, y: T(v.e0), fill: true }] });
      const Vs = linspace(-1.2, 1.2, 121);
      const t0 = T(v.e0); const I = Vs.map((V) => { const t = t0; return 77480 * trapz(E.map((e, i) => t[i] * (fermi(e, v.eta * V, kT) - fermi(e, (v.eta - 1) * V, kT))), E); });
      plot(c2, { xlim: [-1.2, 1.2], ylim: [-Math.max(...I.map(Math.abs)) * 1.15 - 0.1, Math.max(...I.map(Math.abs)) * 1.15 + 0.1], xlabel: "bias V (V)", ylabel: "I (nA)", series: [{ x: Vs, y: I }], hlines: [{ y: 77480 * 2 * PI * gL * gR / G, label: "(2e/ħ)Γ_LΓ_R/Γ" }, { y: -77480 * 2 * PI * gL * gR / G }] });
      out.innerHTML = `Peak transmission 4Γ_LΓ_R/(Γ_L+Γ_R)² = <b>${(4 * gL * gR / (G * G)).toFixed(3)}</b> (1 only for symmetric coupling). Saturation current (2e/ħ)Γ_LΓ_R/(Γ_L+Γ_R) = <b>${(77480 * 2 * PI * gL * gR / G).toFixed(0)} nA</b>. The current steps up when a chemical potential crosses the level: at V = ε₀/η for positive bias and V = −ε₀/(1−η) for negative bias. Asymmetric η makes the I–V asymmetric, a signature used to locate the level in molecular junctions (Module 29).`;
    }
    redraw([c1, c2], draw); draw();
  };

  W.qpc = function (el) {
    const b = head(el, "Quantum point contact: quantised conductance",
      "A saddle-point constriction V(x,y) = V₀ − ½mω_x²x² + ½mω_y²y² (Büttiker 1990). Each transverse mode n opens with transmission T_n = 1/(1 + e^{−2π(E − E_n)/ħω_x}), E_n = V₀ + ħω_y(n + ½). Sweep the gate (which raises V₀) and watch the steps of 2e²/h.");
    const s = sliders(b, [["wy", "ħω_y confinement (meV)", 0.5, 5, 0.1, 2], ["ratio", "ω_y/ω_x (sharpness)", 0.5, 6, 0.1, 3], ["kT", "temperature (K)", 0.05, 20, 0.05, 0.3], ["B", "Zeeman splitting (meV)", 0, 2, 0.05, 0]], draw);
    const cv = canvas(b, 620, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function draw() {
      const v = s.get(), wx = v.wy / v.ratio, kT = v.kT * 0.08617, EF = 10;
      const V0 = linspace(EF - 14, EF + 2, 500);
      const G = V0.map((v0) => { let g = 0; for (let n = 0; n < 12; n++) for (const sz of [-0.5, 0.5]) { const En = v0 + v.wy * (n + 0.5) + sz * v.B; const Es = linspace(EF - 6 * kT - 0.01, EF + 6 * kT + 0.01, 41); const wgt = Es.map((e) => { const f = fermi(e, EF, kT); return (f * (1 - f)) / kT; }); const Tn = Es.map((e) => 1 / (1 + Math.exp(-2 * PI * (e - En) / wx))); g += 0.5 * (kT > 0.005 ? trapz(Tn.map((t, i) => t * wgt[i]), Es) : 1 / (1 + Math.exp(-2 * PI * (EF - En) / wx))); } return g; });
      plot(cv, { xlim: [EF - 14, EF + 2], ylim: [0, Math.max(...G) + 0.5], xlabel: "saddle height V₀ (meV) — more negative gate voltage →", ylabel: "G (2e²/h)", series: [{ x: V0.slice().reverse(), y: G.slice().reverse() }] });
      out.innerHTML = `Plateaus at integer multiples of 2e²/h (van Wees et al. and Wharam et al., 1988) appear when ħω_y ≫ k_BT and the saddle is smooth (ω_y/ω_x ≳ 2). Heating washes out the steps once k_BT ~ ħω_x/2π. A Zeeman splitting larger than the step width adds half-plateaus at odd multiples of e²/h.`;
    }
    redraw([cv], draw); draw();
  };

  W.hallbar = function (el) {
    const b = head(el, "Four- and two-terminal resistance from Landauer–Büttiker",
      "A 4-terminal conductor with transmission matrix T_pq. In a quantum Hall state with ν edge channels, edge states carry current one way round, T_{p+1,p} = ν; backscattering probability r between neighbouring contacts mixes counter-propagating edges. Current is driven 1 → 3; contacts 2 and 4 are voltage probes.");
    const s = sliders(b, [["nu", "filling ν (edge channels)", 1, 6, 1, 2], ["r", "edge backscattering r", 0, 1, 0.01, 0]], draw);
    const out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function solve(T, I) { // contacts 0..3, current in at 0, out at 2, probes 1, 3 carry no current; set mu2 = 0
      const N = 4, A = [], rhs = [];
      const idx = [0, 1, 3];
      idx.forEach((p) => { const row = [0, 0, 0]; idx.forEach((q, j) => { if (p === q) { let s2 = 0; for (let k = 0; k < N; k++) if (k !== p) s2 += T[k][p]; row[j] += s2; } else row[j] -= T[p][q]; }); A.push(row); rhs.push(p === 0 ? I : 0); });
      const M = A.map((r, i) => [...r, rhs[i]]); for (let i = 0; i < 3; i++) { let piv = i; for (let k = i + 1; k < 3; k++) if (Math.abs(M[k][i]) > Math.abs(M[piv][i])) piv = k; [M[i], M[piv]] = [M[piv], M[i]]; for (let k = 0; k < 3; k++) if (k !== i) { const f = M[k][i] / M[i][i]; for (let j = i; j < 4; j++) M[k][j] -= f * M[i][j]; } }
      const x = M.map((r, i) => r[3] / r[i]); return [x[0], x[1], 0, x[2]];
    }
    function draw() {
      const v = s.get(), nu = v.nu, r = v.r;
      const T = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]];
      for (let p = 0; p < 4; p++) { T[(p + 1) % 4][p] += nu * (1 - r); T[(p + 3) % 4][p] += nu * r; }
      const mu = solve(T, 1);
      const RH = mu[1] - mu[3], RL = mu[0] - mu[1], R2 = mu[0] - mu[2];
      out.innerHTML = `Resistances in units of h/e² (= 25.81 kΩ):<br>Hall R₁₃,₂₄ = (μ₂ − μ₄)/eI = <b>${RH.toFixed(4)}</b> (ideal 1/ν = ${(1 / nu).toFixed(4)})<br>longitudinal R₁₃,₁₂ = <b>${RL.toFixed(4)}</b><br>two-terminal R₁₃,₁₃ = <b>${R2.toFixed(4)}</b><br>${r === 0 ? "With chiral edges and no backscattering, the Hall resistance is exactly h/νe² and the longitudinal resistance vanishes: the dissipation happens at the current contacts, not in the sample (Büttiker 1988)." : "Backscattering between opposite edges makes R_L finite and moves R_H off its plateau."}`;
    }
    draw();
  };

  W.noise = function (el) {
    const b = head(el, "Shot noise and the Fano factor",
      "Zero-temperature shot noise S = 2eI·F with F = Σ T_n(1−T_n)/Σ T_n. Pick a transmission distribution: a single channel, a tunnel junction, a diffusive wire (Dorokhov's bimodal distribution, F = 1/3) or a chaotic cavity (F = 1/4).");
    b.innerHTML = `<div class="w-row">conductor <select class="nz-k"><option value="one">one channel of transmission T</option><option value="tunnel">tunnel junction (all T_n ≪ 1)</option><option value="diff">diffusive wire (Dorokhov)</option><option value="cav">symmetric chaotic cavity</option></select></div>`;
    const s = sliders(b, [["T", "T (single channel)", 0, 1, 0.01, 0.5], ["kT", "k_BT / eV", 0, 2, 0.01, 0]], draw);
    const cv = canvas(b, 620, 240), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    b.querySelector(".nz-k").addEventListener("change", draw);
    function draw() {
      const k = b.querySelector(".nz-k").value, v = s.get(), x = linspace(0.0005, 0.9995, 400);
      let rho, F;
      if (k === "one") { F = 1 - v.T; rho = null; }
      if (k === "tunnel") { F = 1; rho = x.map((t) => (t < 0.05 ? 1 / 0.05 : 0)); }
      if (k === "diff") { F = 1 / 3; rho = x.map((t) => 1 / (2 * t * Math.sqrt(1 - t))); }
      if (k === "cav") { F = 1 / 4; rho = x.map((t) => 1 / (PI * Math.sqrt(t * (1 - t)))); }
      if (rho) plot(cv, { xlim: [0, 1], ylim: [0, 8], xlabel: "transmission eigenvalue T", ylabel: "density ρ(T)", series: [{ x, y: rho, fill: true }] });
      else plot(cv, { xlim: [0, 1], ylim: [0, 1.05], xlabel: "T", ylabel: "Fano factor", series: [{ x, y: x.map((t) => 1 - t) }], vlines: [{ x: v.T }] });
      const r = v.kT, x2 = r === 0 ? Infinity : 1 / (2 * r);
      const ratio = r === 0 ? F : (1 - F) * (2 * r) + F * (1 / Math.tanh(x2));   // S/(2eI) for one set of channels
      out.innerHTML = `Fano factor F = <b>${F.toFixed(3)}</b>. At temperature T the full noise of a conductor is S = 4k_BTG(1 − F) + 2eIF·coth(eV/2k_BT), which tends to Johnson–Nyquist noise 4k_BTG at V → 0 and to pure shot noise 2eIF at eV ≫ k_BT. At k_BT/eV = ${r.toFixed(2)}: S/2eI = <b>${ratio.toFixed(3)}</b>. ${k === "diff" ? "The famous 1/3 comes from the bimodal distribution: most channels are closed, a few are open, and very few are partly open." : ""}`;
    }
    redraw([cv], draw); draw();
  };

  W.weakloc = function (el) {
    const b = head(el, "Weak (anti)localisation magnetoconductance",
      "Hikami–Larkin–Nagaoka formula for a 2D film: Δσ(B) = −(e²/2π²ħ)[F(B/B_φ) − F(B/B_φ+B_so) ... ]. Without spin–orbit coupling, a magnetic field destroys the constructive interference of time-reversed paths and the conductance rises (negative magnetoresistance); strong spin–orbit coupling reverses the sign (weak antilocalisation).");
    const s = sliders(b, [["lphi", "phase-coherence length ℓ_φ (nm)", 50, 2000, 10, 400], ["lso", "spin–orbit length ℓ_so (nm)", 20, 5000, 10, 3000]], draw);
    const cv = canvas(b, 620, 260), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    const digamma = (x) => { let r = 0; while (x < 6) { r -= 1 / x; x += 1; } const f = 1 / (x * x); return r + Math.log(x) - 0.5 / x - f * (1 / 12 - f * (1 / 120 - f * (1 / 252 - f * (1 / 240 - f / 132)))); };
    const F = (z) => digamma(0.5 + 1 / z) + Math.log(z);
    function draw() {
      const v = s.get(), Bf = (l) => 0.6582 / (4 * l * l * 1e-18) * 1e-18 / 1.0; // ħ/(4 e l²) in tesla with l in nm: 658.2/(4 l²) T
      const Bphi = 658.2 / (4 * v.lphi * v.lphi), Bso = 658.2 / (4 * v.lso * v.lso);
      const B = linspace(0.0005, 0.3, 300);
      // ILP/HLN with spin-orbit: Δσ = (e²/πh)[ F(B/Bphi) - ... ] simplified HLN form with spin-orbit (no magnetic scattering)
      const ds = B.map((b2) => -(0.5 * F(b2 / Bphi) - F(b2 / (Bphi + Bso)) - 0.5 * F(b2 / (Bphi + 2 * Bso))));
      const dsNoSO = B.map((b2) => F(b2 / Bphi));
      plot(cv, { xlim: [0, 0.3], ylim: [Math.min(...ds, ...dsNoSO, 0) - 0.2, Math.max(...ds, ...dsNoSO, 0) + 0.2], xlabel: "B (T)", ylabel: "Δσ(B) (e²/πh)", series: [{ x: B, y: ds, label: "with spin–orbit" }, { x: B, y: dsNoSO, label: "no spin–orbit", dash: [5, 4] }] });
      void Bf;
      out.innerHTML = `B_φ = ħ/4eℓ_φ² = <b>${(Bphi * 1000).toFixed(2)} mT</b>, B_so = ${(Bso * 1000).toFixed(2)} mT. Fitting the low-field curve gives ℓ_φ, and its temperature dependence (ℓ_φ ∝ T^{−p/2}) reveals the dephasing mechanism. ${v.lso < v.lphi ? "Spin–orbit dominates (ℓ_so < ℓ_φ): the low-field correction has the antilocalisation sign — a hallmark of topological-insulator surfaces and heavy metals." : "Weak spin–orbit: ordinary weak localisation, conductance increases with field."}`;
    }
    redraw([cv], draw); draw();
  };

  W.localization = function (el) {
    const b = head(el, "Anderson localisation in a disordered wire",
      "For each length L, average ln T over many disorder realisations of a 1D chain with box disorder W. ⟨ln T⟩ = −2L/ξ: the slope gives the localisation length ξ, which in 1D obeys ξ ≈ 96(1 − E²/4)/W² (Thouless) at weak disorder.");
    const s = sliders(b, [["W", "disorder strength W (units of t)", 0.2, 3, 0.05, 1], ["E", "energy E (units of t)", -1.9, 1.9, 0.05, 0], ["S", "samples per length", 10, 200, 10, 60]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-grid2"; b.appendChild(wrap);
    const c1 = canvas(wrap, 320, 250), c2 = canvas(wrap, 320, 250), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function draw() {
      const v = s.get(); let seed = 7; const r = () => ((seed = (1103515245 * seed + 12345) % 2147483648) / 2147483648);
      const Ls = [10, 20, 40, 60, 80, 120, 160, 200], mean = [], one = [];
      Ls.forEach((L) => { let acc = 0; for (let k = 0; k < v.S; k++) { const eps = Array.from({ length: L }, () => v.W * (r() - 0.5)); const T = chainT(v.E, eps, 1); acc += Math.log(Math.max(T, 1e-300)); if (k === 0) one.push(T); } mean.push(acc / v.S); });
      const n = Ls.length, sx = Ls.reduce((a, b2) => a + b2, 0), sy = mean.reduce((a, b2) => a + b2, 0), sxx = Ls.reduce((a, b2) => a + b2 * b2, 0), sxy = Ls.reduce((a, b2, i) => a + b2 * mean[i], 0);
      const slope = (n * sxy - sx * sy) / (n * sxx - sx * sx), xi = -2 / slope, xiTh = (96 * (1 - v.E * v.E / 4)) / (v.W * v.W);
      plot(c1, { xlim: [0, 210], ylim: [Math.min(...mean) * 1.1 - 0.5, 0.5], xlabel: "length L (sites)", ylabel: "⟨ln T⟩", series: [{ x: Ls, y: mean, points: true, r: 4 }, { x: [0, 210], y: [0, slope * 210] }] });
      const samples = []; for (let k = 0; k < 400; k++) { const eps = Array.from({ length: 80 }, () => v.W * (r() - 0.5)); samples.push(Math.log(Math.max(chainT(v.E, eps, 1), 1e-300))); }
      const lo = Math.min(...samples), hi = Math.max(...samples), nb = 25, hist = Array(nb).fill(0); samples.forEach((x) => hist[Math.min(nb - 1, Math.floor(((x - lo) / (hi - lo + 1e-9)) * nb))]++);
      plot(c2, { xlim: [lo, hi], ylim: [0, Math.max(...hist) * 1.1], xlabel: "ln T at L = 80", ylabel: "count", series: [{ x: hist.map((_, i) => lo + ((i + 0.5) * (hi - lo)) / nb), y: hist, fill: true }] });
      out.innerHTML = `Fitted ξ = <b>${xi.toFixed(1)}</b> sites; perturbative (Thouless) estimate 96(1−E²/4)/W² = ${xiTh.toFixed(1)}. The distribution of ln T is close to Gaussian (single-parameter scaling): the typical transmission e^{⟨ln T⟩} is much smaller than the mean ⟨T⟩, which is dominated by rare resonant samples.`;
    }
    redraw([c1, c2], draw); draw();
  };

  W.edgestates = function (el) {
    const b = head(el, "Edge states of a Haldane-model ribbon",
      "Band structure of a zigzag ribbon of the Haldane model (graphene with complex next-nearest hopping t₂e^{iφ} and sublattice mass M). When |M| < 3√3|t₂ sin φ| the bulk has Chern number ±1 and one chiral edge state crosses the gap on each edge.");
    const s = sliders(b, [["t2", "t₂ (units of t)", 0, 0.3, 0.005, 0.1], ["phi", "phase φ (π units)", -1, 1, 0.01, 0.5], ["M", "sublattice mass M", 0, 1.5, 0.01, 0.2], ["W", "ribbon width (zigzag chains)", 4, 30, 1, 16]], draw);
    const cv = canvas(b, 620, 320), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function eigs(H) { // Jacobi for Hermitian 2n x 2n real-embedded matrix: use complex Hermitian -> real symmetric 2N embedding
      const n = H.length, N2 = 2 * n, A = Array.from({ length: N2 }, () => new Float64Array(N2));
      for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { const [re, im] = H[i][j]; A[i][j] = re; A[i + n][j + n] = re; A[i][j + n] = -im; A[i + n][j] = im; }
      for (let sweep = 0; sweep < 30; sweep++) { let off = 0; for (let p = 0; p < N2; p++) for (let q = p + 1; q < N2; q++) off += A[p][q] * A[p][q]; if (off < 1e-14) break;
        for (let p = 0; p < N2; p++) for (let q = p + 1; q < N2; q++) { if (Math.abs(A[p][q]) < 1e-12) continue; const th = (A[q][q] - A[p][p]) / (2 * A[p][q]); const t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)); const c = 1 / Math.sqrt(t * t + 1), sn = t * c;
          for (let k = 0; k < N2; k++) { const akp = A[k][p], akq = A[k][q]; A[k][p] = c * akp - sn * akq; A[k][q] = sn * akp + c * akq; } for (let k = 0; k < N2; k++) { const apk = A[p][k], aqk = A[q][k]; A[p][k] = c * apk - sn * aqk; A[q][k] = sn * apk + c * aqk; } } }
      const d = []; for (let i = 0; i < N2; i++) d.push(A[i][i]); d.sort((a, b2) => a - b2); return d.filter((_, i) => i % 2 === 0);
    }
    function ribbonH(k, v) { // zigzag ribbon: chains j = 0..W-1, each with A and B; periodic along x with lattice constant 1 (k in [-π, π])
      const W2 = Math.round(v.W), n = 2 * W2, H = Array.from({ length: n }, () => Array.from({ length: n }, () => [0, 0]));
      const add = (i, j, re, im) => { H[i][j] = [H[i][j][0] + re, H[i][j][1] + im]; H[j][i] = [H[j][i][0] + re, H[j][i][1] - im]; };
      const t2 = v.t2, ph = v.phi * PI;
      for (let j = 0; j < W2; j++) {
        const A = 2 * j, B = 2 * j + 1;
        H[A][A] = [v.M + 2 * t2 * Math.cos(k + ph), 0]; H[B][B] = [-v.M + 2 * t2 * Math.cos(k - ph), 0];
        // A-B within chain: hoppings to B at same and previous x: -(1 + e^{-ik})
        add(A, B, -(1 + Math.cos(k)), Math.sin(k));
        if (j + 1 < W2) {
          add(B, A + 2, -1, 0);                               // vertical bond B(j) - A(j+1)
          // next-nearest: A(j)-A(j+1) and B(j)-B(j+1) with phases
          const zA = [t2 * (Math.cos(ph) + Math.cos(-k + ph)), t2 * (Math.sin(ph) + Math.sin(-k + ph))];
          const zB = [t2 * (Math.cos(-ph) + Math.cos(k - ph)), t2 * (Math.sin(-ph) + Math.sin(k - ph))];
          add(A, A + 2, zA[0], zA[1]); add(B, B + 2, zB[0], zB[1]);
        }
      }
      return H;
    }
    function draw() {
      const v = s.get(), ks = linspace(-PI, PI, 61), bandsK = ks.map((k) => eigs(ribbonH(k, v)));
      const nb = bandsK[0].length, series = [];
      for (let n = 0; n < nb; n++) series.push({ x: ks, y: bandsK.map((e) => e[n]), color: Math.abs(n - nb / 2 + 0.5) < 1.2 ? "#e2552e" : "#3b6fd8", width: Math.abs(n - nb / 2 + 0.5) < 1.2 ? 2.4 : 1 });
      plot(cv, { xlim: [-PI, PI], ylim: [-3.5, 3.5], xlabel: "k along the ribbon", ylabel: "E (units of t)", series });
      const crit = 3 * Math.sqrt(3) * v.t2 * Math.abs(Math.sin(v.phi * PI));
      out.innerHTML = `Topological when |M| < 3√3|t₂ sin φ| = <b>${crit.toFixed(3)}</b>: here the bulk is ${v.M < crit ? "<b>a Chern insulator (C = ±1)</b>; the red bands cross the gap — one chiral mode per edge, giving a quantised Hall conductance e²/h without a magnetic field (Haldane 1988)" : "<b>trivial (C = 0)</b>; the gap has no protected edge modes"}. Real-space hoppings follow Haldane's model on a zigzag ribbon; the colours mark the two bands nearest E = 0.`;
    }
    redraw([cv], draw); draw();
  };

  W.tmr = function (el) {
    const b = head(el, "Tunnelling magnetoresistance",
      "Jullière model: TMR = 2P₁P₂/(1 − P₁P₂) with spin polarisations P = (D↑ − D↓)/(D↑ + D↓). For coherent tunnelling through crystalline MgO, the Δ₁ symmetry filter gives much larger values: the ratio of the majority-Δ₁ conductance to the others sets the TMR.");
    const s = sliders(b, [["P1", "polarisation P₁", 0, 1, 0.01, 0.45], ["P2", "polarisation P₂", 0, 1, 0.01, 0.45], ["theta", "angle between magnetisations (°)", 0, 180, 1, 180]], draw);
    const cv = canvas(b, 620, 240), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function draw() {
      const v = s.get(), th = linspace(0, 180, 181);
      const G = (t) => 1 + v.P1 * v.P2 * Math.cos((t * PI) / 180);
      plot(cv, { xlim: [0, 180], ylim: [0, 2.05], xlabel: "angle between magnetisations (°)", ylabel: "G(θ)/G̅ (Slonczewski)", series: [{ x: th, y: th.map(G) }], vlines: [{ x: v.theta }] });
      const tmr = (2 * v.P1 * v.P2) / (1 - v.P1 * v.P2);
      out.innerHTML = `Jullière TMR = (G_P − G_AP)/G_AP = <b>${(100 * tmr).toFixed(0)} %</b>. With P ≈ 0.45 (Co, Fe through amorphous Al₂O₃) this gives ~50 %, close to experiment. Fe/MgO/Fe reaches ~600 % at room temperature because the Δ₁ band at the Fermi level is fully spin polarised (half-metallic for that symmetry) — the theory of Butler et al. and Mathon & Umerski (2001), which is a DFT+NEGF calculation (Modules 14 and 22). G(θ) = G̅(1 + P₁P₂cos θ) at θ = ${v.theta}°: ${G(v.theta).toFixed(3)}.`;
    }
    redraw([cv], draw); draw();
  };

  W.thermo = function (el) {
    const b = head(el, "Thermoelectric response of a resonant level",
      "Seebeck coefficient S = −(1/eT)L₁/L₀ and electronic figure of merit for one Lorentzian level. A sharp level far from μ gives a large S (Mahan–Sofo 'best thermoelectric'), but small conductance: ZT is maximised in between.");
    const s = sliders(b, [["G", "level width Γ (meV)", 0.5, 100, 0.5, 5], ["kT", "k_BT (meV)", 2, 50, 1, 25], ["kph", "phonon conductance κ_ph (units of k_B²T/h)", 0, 2, 0.01, 0.1]], draw);
    const wrap = document.createElement("div"); wrap.className = "w-grid2"; b.appendChild(wrap);
    const c1 = canvas(wrap, 320, 250), c2 = canvas(wrap, 320, 250), out = document.createElement("div"); out.className = "w-read"; b.appendChild(out);
    function coeffs(e0, G, kT) {
      const E = linspace(-25 * kT + Math.min(0, e0), 25 * kT + Math.max(0, e0), 1500);
      const w = E.map((e) => { const f = fermi(e, 0, kT); return (f * (1 - f)) / kT; }), T = E.map((e) => (G * G / 4) / ((e - e0) ** 2 + G * G / 4));
      const L = [0, 1, 2].map((n) => trapz(E.map((e, i) => T[i] * w[i] * e ** n), E)); return L;
    }
    function draw() {
      const v = s.get(), G = v.G / 1000, kT = v.kT / 1000, x = linspace(-0.3, 0.3, 151);
      const res = x.map((e0) => { const L = coeffs(e0, G, kT); const S = -L[1] / (kT * L[0]); const ke = (L[2] - L[1] * L[1] / L[0]) / kT; const ZT = (S * S * L[0] * kT) / (ke + v.kph * kT * 1); return [S, ZT]; });
      plot(c1, { xlim: [-0.3, 0.3], ylim: [-12, 12], xlabel: "level position ε₀ − μ (eV)", ylabel: "S (k_B/e = 86 μV/K)", series: [{ x, y: res.map((r) => r[0]) }] });
      const zt = res.map((r) => r[1]), mx = Math.max(...zt);
      plot(c2, { xlim: [-0.3, 0.3], ylim: [0, mx * 1.15 + 0.01], xlabel: "ε₀ − μ (eV)", ylabel: "ZT", series: [{ x, y: zt, color: "#2aa36b" }] });
      out.innerHTML = `Maximum ZT = <b>${mx.toFixed(2)}</b>. With κ_ph = 0 and Γ → 0, ZT diverges (a delta-function transmission is the ideal energy filter). Any phonon heat leak caps it; molecular junctions aim for sharp levels and soft, phonon-blocking contacts (Module 15). S changes sign when the level crosses μ: holes vs electrons.`;
    }
    redraw([c1, c2], draw); draw();
  };
})();
