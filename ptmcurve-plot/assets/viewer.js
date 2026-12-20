// ptmcurve-plot viewer: hover values, toggle layers, and (with the embedded
// ptmcurve-wasm module) a length-scale control that recomputes every curve
// with the library's own GP posterior. Data: #data (see src/html.rs).
// Panels are charton's g.charton-plot groups; each panel's pixel <-> data map
// is recovered from its drawn mean lines, whose vertices are the curve rows.
(function () {
  "use strict";
  const D = JSON.parse(document.getElementById("data").textContent);
  const svg = document.querySelector("#wrap svg");
  const tip = document.getElementById("tip");
  const Z50 = 0.6744897501960817, Z90 = 1.6448536269514722;
  const byId = {};
  D.panels.forEach(function (p) { byId[p.id] = p; });

  // Layers: 0 = 90% band, 1 = 50% band, 3 = observations (src/figure.rs).
  [["b90", "0"], ["b50", "1"], ["pts", "3"]].forEach(function (b) {
    document.getElementById(b[0]).addEventListener("change", function (e) {
      svg.querySelectorAll('[data-layer="' + b[1] + '"]').forEach(function (g) {
        g.style.display = e.target.checked ? "" : "none";
      });
    });
  });

  function vertices(path) {
    const n = (path.getAttribute("d") || "").match(/-?[\d.]+(e-?\d+)?/g) || [];
    const v = [];
    for (let i = 0; i + 1 < n.length; i += 2) v.push([+n[i], +n[i + 1]]);
    return v;
  }
  function fit(pairs) { // least squares: pixel = a + b * data
    let n = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
    pairs.forEach(function (p) { n++; sx += p[0]; sy += p[1]; sxx += p[0] * p[0]; sxy += p[0] * p[1]; });
    const b = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    return { a: (sy - b * sx) / n, b: b };
  }

  const panels = [];
  svg.querySelectorAll("g.charton-plot").forEach(function (g) {
    const band = g.querySelector('[data-layer="0"] [data-series]');
    const P = band && byId[band.getAttribute("data-series").split("|")[0]];
    if (!P) return;
    const xs = [], ys = [], paths = {};
    D.conditions.forEach(function (c) {
      const q = function (l, s) { return g.querySelector('[data-layer="' + l + '"] [data-series="' + CSS.escape(s) + '"] path'); };
      paths[c] = [q(0, P.id + "|" + c), q(1, P.id + "|" + c), q(2, c)];
      if (!paths[c][2]) return;
      vertices(paths[c][2]).forEach(function (v, i) {
        const r = P.curves[c][i];
        if (r) { xs.push([r.t, v[0]]); ys.push([r.mean, v[1]]); }
      });
    });
    const clip = g.getAttribute("clip-path").match(/#([^)]+)/);
    const r = clip && svg.querySelector("#" + CSS.escape(clip[1]) + " rect");
    if (!r || xs.length < 2) return;
    panels.push({ P: P, x: fit(xs), y: fit(ys), paths: paths,
      box: ["x", "y", "width", "height"].map(function (k) { return +r.getAttribute(k); }) });
  });

  // ---- hover ----
  const cross = document.createElementNS("http://www.w3.org/2000/svg", "line");
  cross.setAttribute("stroke", "#444"); cross.setAttribute("stroke-dasharray", "3,3");
  cross.style.display = "none";
  svg.appendChild(cross);
  function at(c, t) {
    for (let i = 1; i < c.length; i++) if (t <= c[i].t) {
      const w = (t - c[i - 1].t) / (c[i].t - c[i - 1].t);
      return { mean: c[i - 1].mean + w * (c[i].mean - c[i - 1].mean), sd: c[i - 1].sd + w * (c[i].sd - c[i - 1].sd) };
    }
    return c[c.length - 1];
  }
  const f = function (x) { return x.toFixed(2).padStart(6); };
  svg.addEventListener("mousemove", function (ev) {
    const pt = svg.createSVGPoint(); pt.x = ev.clientX; pt.y = ev.clientY;
    const p = pt.matrixTransform(svg.getScreenCTM().inverse());
    const Q = panels.find(function (q) { return p.x >= q.box[0] && p.x <= q.box[0] + q.box[2] && p.y >= q.box[1] && p.y <= q.box[1] + q.box[3]; });
    if (!Q) { tip.style.display = "none"; cross.style.display = "none"; return; }
    const t = (p.x - Q.x.a) / Q.x.b, P = Q.P;
    const out = [P.id + "   t = " + t.toFixed(1) + " " + D.time_unit + "   ℓ = " + P.length_scale.toPrecision(4)];
    D.conditions.forEach(function (c) {
      const cur = P.curves[c];
      if (t < cur[0].t || t > cur[cur.length - 1].t) { out.push(c + ": outside the observed range"); return; }
      const q = at(cur, t);
      out.push(c + "\n  mean " + f(q.mean) + "   sd " + f(q.sd) +
        "\n  50% [" + f(q.mean - Z50 * q.sd) + ", " + f(q.mean + Z50 * q.sd) + "]" +
        "\n  90% [" + f(q.mean - Z90 * q.sd) + ", " + f(q.mean + Z90 * q.sd) + "]");
      const near = P.obs[c].filter(function (o) { return Math.abs(Q.x.b * (o.t - t)) < 4; });
      if (near.length) out.push("  observed (" + near.length + "): " + near.map(function (o) { return o.y.toFixed(2); }).join(", "));
    });
    cross.setAttribute("x1", p.x); cross.setAttribute("x2", p.x);
    cross.setAttribute("y1", Q.box[1]); cross.setAttribute("y2", Q.box[1] + Q.box[3]);
    cross.style.display = "";
    tip.textContent = out.join("\n");
    const b = document.getElementById("wrap").getBoundingClientRect();
    tip.style.left = (ev.clientX - b.left + 14) + "px"; tip.style.top = (ev.clientY - b.top + 14) + "px";
    tip.style.display = "block";
  });
  svg.addEventListener("mouseleave", function () { tip.style.display = "none"; cross.style.display = "none"; });

  // ---- length-scale control (only with the embedded module) ----
  const b64 = document.getElementById("wasm").textContent.trim();
  if (!b64 || !D.profile) return;
  const bytes = Uint8Array.from(atob(b64), function (ch) { return ch.charCodeAt(0); });
  const mod = new WebAssembly.Module(bytes);
  const imports = {}; // argmin links wasm-bindgen/web-time; the posterior never calls them
  WebAssembly.Module.imports(mod).forEach(function (i) {
    (imports[i.module] = imports[i.module] || {})[i.name] = function () { throw new Error("ptmcurve-wasm: unexpected call to " + i.name); };
  });
  const W = new WebAssembly.Instance(mod, imports).exports;
  function put(a) { const p = W.alloc(a.length); new Float64Array(W.memory.buffer, p, a.length).set(a); return [p, a.length]; }
  function posterior(s, h, t) {
    const bufs = [put(s.u), put(s.y), put(s.v), put(s.b), put(s.e), put(h), put(t), put(t), put(t)];
    const rc = W.posterior(s.u.length, bufs[0][0], bufs[1][0], bufs[2][0], bufs[3][0], bufs[4][0], bufs[5][0],
      D.mean_constant ? 1 : 0, D.warp_offset, t.length, bufs[6][0], bufs[7][0], bufs[8][0]);
    const m = Array.from(new Float64Array(W.memory.buffer, bufs[7][0], t.length));
    const sd = Array.from(new Float64Array(W.memory.buffer, bufs[8][0], t.length));
    bufs.forEach(function (b) { W.dealloc(b[0], b[1]); });
    return rc === 0 ? t.map(function (tt, i) { return { t: tt, mean: m[i], sd: sd[i] }; }) : null;
  }
  function d(Q, pts) {
    return pts.map(function (v, i) { return (i ? "L " : "M ") + (Q.x.a + Q.x.b * v[0]).toFixed(3) + " " + (Q.y.a + Q.y.b * v[1]).toFixed(3); }).join(" ");
  }
  const L = D.profile[0], dl = D.profile[1], lo = Math.log(L[0]), hi = Math.log(L[L.length - 1]);
  const ell = document.getElementById("ell"), ellv = document.getElementById("ellv"), note = document.getElementById("profnote");
  const toL = function (k) { return Math.exp(lo + (hi - lo) * k / 1000); };
  const toK = function (l) { return Math.round(1000 * (Math.log(l) - lo) / (hi - lo)); };
  function slice(l) { // Δ log posterior, linear in log ℓ between grid points
    const x = Math.log(l);
    for (let i = 1; i < L.length; i++) if (x <= Math.log(L[i])) {
      const w = (x - Math.log(L[i - 1])) / (Math.log(L[i]) - Math.log(L[i - 1]));
      return dl[i - 1] + w * (dl[i] - dl[i - 1]);
    }
    return dl[dl.length - 1];
  }
  // Profile sparkline: Δ log posterior (clipped at −3000) against log ℓ.
  const prof = document.getElementById("prof"), floor = Math.max(-3000, Math.min.apply(null, dl));
  const px = function (l) { return 6 + 308 * (Math.log(l) - lo) / (hi - lo); };
  const py = function (v) { return 6 + 52 * Math.max(v, floor) / floor; };
  prof.innerHTML = '<rect width="320" height="64" fill="#f7f7f7"/><path fill="none" stroke="#333" d="' +
    L.map(function (l, i) { return (i ? "L" : "M") + px(l).toFixed(1) + " " + py(dl[i]).toFixed(1); }).join(" ") +
    '"/><line id="fitl" stroke="#2a7" y1="0" y2="64"/><line id="curl" stroke="#d33" y1="0" y2="64"/>' +
    '<text x="4" y="62" font-size="9">' + L[0].toPrecision(2) + '</text><text x="316" y="62" font-size="9" text-anchor="end">' +
    L[L.length - 1].toPrecision(3) + " " + D.time_unit + '</text><text x="160" y="62" font-size="9" text-anchor="middle">green = fitted, red = shown</text>';
  prof.querySelector("#fitl").setAttribute("x1", px(D.hyper[0])); prof.querySelector("#fitl").setAttribute("x2", px(D.hyper[0]));

  function update(l) {
    const h = [l, D.hyper[1], D.hyper[2], D.hyper[3], D.hyper[4]];
    panels.forEach(function (Q) {
      D.conditions.forEach(function (c) {
        const old = Q.P.curves[c];
        const cur = posterior(Q.P.series[c], h, old.map(function (r) { return r.t; }));
        if (!cur || !Q.paths[c][2]) return;
        Q.P.curves[c] = cur; Q.P.length_scale = l;
        [Z90, Z50].forEach(function (z, k) {
          const ring = cur.map(function (r) { return [r.t, r.mean + z * r.sd]; })
            .concat(cur.slice().reverse().map(function (r) { return [r.t, r.mean - z * r.sd]; }));
          if (Q.paths[c][k]) Q.paths[c][k].setAttribute("d", d(Q, ring) + " Z");
        });
        Q.paths[c][2].setAttribute("d", d(Q, cur.map(function (r) { return [r.t, r.mean]; })));
      });
    });
    const dv = slice(l);
    ellv.textContent = "ℓ = " + l.toPrecision(4) + " " + D.time_unit + "  (fitted " + D.hyper[0].toPrecision(4) + ")";
    const cl = prof.querySelector("#curl"); cl.setAttribute("x1", px(l)); cl.setAttribute("x2", px(l));
    note.textContent = "Pooled log posterior vs the fitted ℓ: " + dv.toFixed(1) + " (" + D.n_series +
      " series; the other hyperparameters stay at their fitted values; a drop of more than a few units means the data reject this ℓ). The y axes stay fixed.";
  }
  ell.value = toK(D.hyper[0]);
  ell.addEventListener("input", function () { update(toL(+ell.value)); });
  document.getElementById("reset").addEventListener("click", function () { ell.value = toK(D.hyper[0]); update(D.hyper[0]); });
  update(D.hyper[0]);
})();
