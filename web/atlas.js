// Read an atlas that web/export.jl wrote, as PadeTaylor.jl reads it.
//
// The chart that owns a point is the disc of least depth |z - c| / r among the discs that contain it, and
// the first of equals. Its value there is the pair P(t) : Q(t) at the local parameter
// t = (z - centre) / scale, by Horner's rule. A pair is finite and nonzero at a pole, where Q vanishes.
// A chart from a series at infinity has n = -1: its value is ξ^a Σ c[k] ξ^(-bk) at ξ = z^(1/q).
//
//     const atlas = readAtlas(arrayBuffer)
//     const pair = new Float64Array(4)            // Re P, Im P, Re Q, Im Q
//     const k = atlas.read(x, y, pair)            // the number of the owning chart, or -1
(function (root) {
  'use strict';
  function readAtlas(buffer) {
    const f = new Float64Array(buffer), count = f[0];
    const cx = new Float64Array(count), cy = new Float64Array(count), radius = new Float64Array(count), inverse = new Float64Array(count);
    const tx = new Float64Array(count), ty = new Float64Array(count), scale = new Float64Array(count);
    const m = new Int32Array(count), n = new Int32Array(count), at = new Int32Array(count);
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let k = 0, p = 1; k < count; k++) {
      cx[k] = f[p]; cy[k] = f[p + 1]; radius[k] = f[p + 2]; inverse[k] = 1 / f[p + 2];
      tx[k] = f[p + 3]; ty[k] = f[p + 4]; scale[k] = f[p + 5]; m[k] = f[p + 6]; n[k] = f[p + 7];
      at[k] = p + 8; p += 8 + 2 * (m[k] + 1) + (n[k] < 0 ? 0 : 2 * (n[k] + 1));
      x0 = Math.min(x0, cx[k] - radius[k]); x1 = Math.max(x1, cx[k] + radius[k]);
      y0 = Math.min(y0, cy[k] - radius[k]); y1 = Math.max(y1, cy[k] + radius[k]);
    }
    // A grid of cells, each with the discs that meet it, in the order of the charts
    const G = 128, wx = G / (x1 - x0), wy = G / (y1 - y0);
    const cell = (v, v0, w) => Math.min(G - 1, Math.max(0, Math.floor((v - v0) * w)));
    const first = new Int32Array(G * G + 1);
    const each = visit => {
      for (let k = 0; k < count; k++) {
        const i0 = cell(cx[k] - radius[k], x0, wx), i1 = cell(cx[k] + radius[k], x0, wx);
        const j0 = cell(cy[k] - radius[k], y0, wy), j1 = cell(cy[k] + radius[k], y0, wy);
        for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) visit(j * G + i, k);
      }
    };
    each(c => { first[c + 1]++; });
    for (let c = 0; c < G * G; c++) first[c + 1] += first[c];
    const lists = new Int32Array(first[G * G]), fill = first.slice(0, G * G);
    each((c, k) => { lists[fill[c]++] = k; });

    function owner(x, y) {
      if (!(x >= x0 && x <= x1 && y >= y0 && y <= y1)) return -1;
      const c = cell(y, y0, wy) * G + cell(x, x0, wx);
      let best = Infinity, id = -1;
      for (let i = first[c], e = first[c + 1]; i < e; i++) {
        const k = lists[i], a = (x - cx[k]) * inverse[k], b = (y - cy[k]) * inverse[k], depth = a * a + b * b;
        if (depth < best) { best = depth; id = k; }
      }
      return best <= 1 ? id : -1;
    }
    // (x + iy)^e for an integer e >= 0, left in (ur, ui)
    let ur = 0, ui = 0;
    function power(x, y, e) {
      ur = 1; ui = 0;
      for (let j = 0; j < e; j++) { const a = ur * x - ui * y; ui = ur * y + ui * x; ur = a; }
    }
    // The sum of the series of chart k at x + iy, as the pair u : 1. Its exponents a, b, q are where a Padé
    // chart keeps its centre and scale. ξ is the root about the positive axis, with one step of Newton's method.
    function series(k, x, y, out) {
      const a = tx[k], b = ty[k], q = scale[k];
      let xr = x, xi = y;
      if (q !== 1) {
        const r = Math.hypot(x, y) ** (1 / q), th = Math.atan2(y, x) / q;
        xr = r * Math.cos(th); xi = r * Math.sin(th);
        power(xr, xi, q - 1);
        const dr = q * ur, di = q * ui, fr = ur * xr - ui * xi - x, fi = ur * xi + ui * xr - y, d2 = dr * dr + di * di;
        xr -= (fr * dr + fi * di) / d2; xi -= (fi * dr - fr * di) / d2;
      }
      const x2 = xr * xr + xi * xi, ir = xr / x2, ii = -xi / x2;
      power(ir, ii, b);
      const yr = ur, yi = ui, d = m[k], o = at[k];
      let re = f[o + 2 * d], im = f[o + 2 * d + 1];
      for (let j = d - 1; j >= 0; j--) {
        const t = re * yr - im * yi + f[o + 2 * j];
        im = re * yi + im * yr + f[o + 2 * j + 1]; re = t;
      }
      if (a >= 0) power(xr, xi, a); else power(ir, ii, -a);
      out[0] = ur * re - ui * im; out[1] = ur * im + ui * re; out[2] = 1; out[3] = 0;
    }
    // P and Q of chart k at x + iy
    function pair(k, x, y, out) {
      if (n[k] < 0) return series(k, x, y, out);
      const tr = (x - tx[k]) / scale[k], ti = (y - ty[k]) / scale[k];
      for (let part = 0, o = at[k]; part < 2; part++) {
        const d = part ? n[k] : m[k];
        let re = f[o + 2 * d], im = f[o + 2 * d + 1];
        for (let j = d - 1; j >= 0; j--) {
          const a = re * tr - im * ti + f[o + 2 * j];
          im = re * ti + im * tr + f[o + 2 * j + 1]; re = a;
        }
        out[2 * part] = re; out[2 * part + 1] = im;
        o += 2 * (d + 1);
      }
    }
    function read(x, y, out) {
      const k = owner(x, y);
      if (k >= 0) pair(k, x, y, out);
      return k;
    }
    return { count, cx, cy, radius, m, n, owner, pair, read };
  }

  // The distance of two pairs on the Riemann sphere at the scale s, as `chordal` in PadeTaylor.jl
  function chordal(a, b, s) {
    const wr = a[0] * b[2] - a[1] * b[3] - (a[2] * b[0] - a[3] * b[1]), wi = a[0] * b[3] + a[1] * b[2] - (a[2] * b[1] + a[3] * b[0]);
    const na = a[2] * a[2] + a[3] * a[3] + (a[0] * a[0] + a[1] * a[1]) / (s * s), nb = b[2] * b[2] + b[3] * b[3] + (b[0] * b[0] + b[1] * b[1]) / (s * s);
    return Math.hypot(wr, wi) / Math.sqrt(na * nb);
  }

  // Repeat the reads that Julia made: the largest distance on the sphere, and how many owners differ
  function checkAtlas(atlas, meta) {
    const out = new Float64Array(4);
    let worst = 0, owners = 0;
    for (const r of meta.reference) {
      const k = atlas.read(r[0], r[1], out);
      if (k !== r[2]) { owners++; if (k < 0) continue; }
      worst = Math.max(worst, chordal(out, r.slice(3), meta.scale));
    }
    return { worst, owners, reads: meta.reference.length };
  }

  root.readAtlas = readAtlas; root.chordal = chordal; root.checkAtlas = checkAtlas;
  if (typeof module !== 'undefined') module.exports = { readAtlas, chordal, checkAtlas };
})(typeof globalThis !== 'undefined' ? globalThis : this);
