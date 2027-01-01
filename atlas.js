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
  // opt, for the files of web/export_surface.jl: `numbers`, a list in Float32 or Float64 to read from instead of the buffer, `head`, the
  // numbers in front of the coefficients of a chart (10 where the rest of the rounded centre follows the eight), and `cells`
  function readAtlas(buffer, opt = {}) {
    const f = opt.numbers || new Float64Array(buffer), count = f[0], head = opt.head || 8;
    const cx = new Float64Array(count), cy = new Float64Array(count), radius = new Float64Array(count), inverse = new Float64Array(count);
    const tx = new Float64Array(count), ty = new Float64Array(count), scale = new Float64Array(count);
    const m = new Int32Array(count), n = new Int32Array(count), at = new Int32Array(count);
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let k = 0, p = 1; k < count; k++) {
      cx[k] = f[p]; cy[k] = f[p + 1]; radius[k] = f[p + 2]; inverse[k] = 1 / f[p + 2];
      tx[k] = f[p + 3]; ty[k] = f[p + 4]; scale[k] = f[p + 5]; m[k] = f[p + 6]; n[k] = f[p + 7];
      if (head === 10) { tx[k] += f[p + 8]; ty[k] += f[p + 9]; }
      at[k] = p + head; p += head + 2 * (m[k] + 1) + (n[k] < 0 ? 0 : 2 * (n[k] + 1));
      x0 = Math.min(x0, cx[k] - radius[k]); x1 = Math.max(x1, cx[k] + radius[k]);
      y0 = Math.min(y0, cy[k] - radius[k]); y1 = Math.max(y1, cy[k] + radius[k]);
    }
    // A grid of cells, each with the discs that meet it, in the order of the charts
    const G = opt.cells || 128, wx = G / (x1 - x0), wy = G / (y1 - y0);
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
    return { count, cx, cy, radius, m, n, owner, pair, read, size: count ? at[count - 1] + 2 * (m[count - 1] + 1) + (n[count - 1] < 0 ? 0 : 2 * (n[count - 1] + 1)) : 1 };
  }

  // The distance of two pairs on the Riemann sphere at the scale s, as `chordal` in PadeTaylor.jl
  function chordal(a, b, s) {
    const wr = a[0] * b[2] - a[1] * b[3] - (a[2] * b[0] - a[3] * b[1]), wi = a[0] * b[3] + a[1] * b[2] - (a[2] * b[1] + a[3] * b[0]);
    const na = a[2] * a[2] + a[3] * a[3] + (a[0] * a[0] + a[1] * a[1]) / (s * s), nb = b[2] * b[2] + b[3] * b[3] + (b[0] * b[0] + b[1] * b[1]) / (s * s);
    return Math.hypot(wr, wi) / Math.sqrt(na * nb);
  }

  // The modular coordinate of Painlevé VI, as lib/Painleve/src/modular.jl: z = λ(τ), and the group Γ(2) of its sheets.
  // A turn about 0 is the letter 1 and takes τ to τ + 2, one about 1 is the letter 2 and takes it to τ/(1 − 2τ).
  const turnMatrix = k => k === 1 ? [1, 2, 0, 1] : k === -1 ? [1, -2, 0, 1] : k === 2 ? [1, 0, -2, 1] : [1, 0, 2, 1];
  // K(1 − z)/K(z) by the arithmetic-geometric mean: the τ over z in the domain of the sheets. Left in (at[0], at[1]).
  const agm = [0, 0];
  function csqrt(x, y, o) { const r = Math.hypot(x, y), a = Math.sqrt((r + Math.abs(x)) / 2), b = a ? Math.abs(y) / (2 * a) : 0, s = y < 0 || Object.is(y, -0) ? -1 : 1;
    if (x >= 0) { o[0] = a; o[1] = s * b; } else { o[0] = b; o[1] = s * a; } return o; }
  function mean(bx, by) {
    let ax = 1, ay = 0; const o = [0, 0];
    for (let n = 0; n < 60 && Math.hypot(ax - bx, ay - by) > 1e-15 * Math.hypot(ax, ay); n++) {
      const mx = (ax + bx) / 2, my = (ay + by) / 2; csqrt(ax * bx - ay * by, ax * by + ay * bx, o);
      if (Math.hypot(mx - o[0], my - o[1]) > Math.hypot(mx + o[0], my + o[1])) { o[0] = -o[0]; o[1] = -o[1]; }
      ax = mx; ay = my; bx = o[0]; by = o[1];
    }
    agm[0] = ax; agm[1] = ay;
  }
  function locate(x, y, at) {
    const o = [0, 0]; csqrt(1 - x, -y, o); mean(o[0], o[1]); const px = agm[0], py = agm[1];
    csqrt(x, y, o); mean(o[0], o[1]); const d = agm[0] ** 2 + agm[1] ** 2;
    const re = (px * agm[0] + py * agm[1]) / d, im = (py * agm[0] - px * agm[1]) / d;
    at[0] = -im; at[1] = re; return at;
  }
  // z = λ(τ) and back from the disc: θ₂⁴/θ₃⁴ by its series after τ has come to the fundamental domain
  function lambda(x, y) {
    const moves = [];
    for (let n = 0; n < 200; n++) {
      const r = Math.round(x); if (r) { x -= r; if (r & 1) moves.push(0); }
      const d = x * x + y * y; if (d >= 1 - 1e-9) break;
      moves.push(1); x = -x / d; y = y / d;
    }
    const e = k => { const r = Math.exp(-Math.PI * y * k), t = Math.PI * x * k; return [r * Math.cos(t), r * Math.sin(t)]; };
    let a = [1, 0], b = [1, 0];
    for (let n = 1; n < 6; n++) { const p = e(n * (n + 1)), q = e(n * n); a = [a[0] + p[0], a[1] + p[1]]; b = [b[0] + 2 * q[0], b[1] + 2 * q[1]]; }
    const mul = (p, q) => [p[0] * q[0] - p[1] * q[1], p[0] * q[1] + p[1] * q[0]], div = (p, q) => { const d = q[0] * q[0] + q[1] * q[1]; return [(p[0] * q[0] + p[1] * q[1]) / d, (p[1] * q[0] - p[0] * q[1]) / d]; };
    let r = div(a, b); r = mul(r, r); r = mul(r, r); const q = e(1); let z = mul([16 * q[0], 16 * q[1]], r);
    while (moves.length) z = moves.pop() ? [1 - z[0], -z[1]] : div(z, [z[0] - 1, z[1]]);
    return z;
  }

  // The files of web/export_surface.jl. Each read takes the coordinates of the picture: log z for a strip, w = (τ − i)/(τ + i) for the
  // disc, and z with the number of a branch for a stack. `sheet` is then the sheet, and the number of the chart counts through all of them.
  function readSurface(buffer, meta) {
    const all = meta.format === 'f32' ? new Float32Array(buffer) : new Float64Array(buffer), head = 10;
    if (meta.kind === 'strip') return readAtlas(null, { numbers: all, head });
    const sheets = [], first = []; let count = 0;
    for (let p = 0; p < all.length;) { const A = readAtlas(null, { numbers: all.subarray(p), head, cells: 32 }); sheets.push(A); first.push(count); count += A.count; p += A.size; }
    const S = { sheets, first, count, sheet: 0, tau: [0, 0], H: meta.height };
    const below = (x, y, H) => { const d = x * x + y * y, e = d + 1 + 2 * x, f = d + 1 - 2 * x; return y <= H && y <= H * d && y <= H * e && y <= H * f; };
    S.cx = new Float64Array(count); S.cy = new Float64Array(count); S.radius = new Float64Array(count); S.m = new Int32Array(count); S.n = new Int32Array(count);
    sheets.forEach((A, s) => { S.m.set(A.m, first[s]); S.n.set(A.n, first[s]); S.cx.set(A.cx, first[s]); S.cy.set(A.cy, first[s]); S.radius.set(A.radius, first[s]); });
    if (meta.kind === 'stack') {
      S.read = (x, y, out, branch = 0) => { S.sheet = branch; locate(x, y, S.tau); const k = sheets[branch].read(S.tau[0], S.tau[1], out); return k < 0 ? -1 : first[branch] + k; };
      S.readAt = (x, y, out, branch) => { const k = sheets[branch].read(x, y, out); return k < 0 ? -1 : first[branch] + k; };
      return S;
    }
    // The tree of the sheets: next[4 s + i] is the sheet after one more loop of LETTERS[i], or −1
    const number = new Map(meta.words.map((w, s) => [w.join(), s]));
    S.next = new Int32Array(4 * sheets.length).fill(-1);
    meta.words.forEach((w, s) => { if (w.length) S.next[4 * number.get(w.slice(0, -1).join()) + LETTERS.indexOf(w[w.length - 1])] = s; });
    // The point of the disc over τ on the sheet s: a Möbius map, and the discs of the charts under it are discs
    S.maps = meta.words.map(w => w.reduce(([a, b, c, d], k) => { const [p, q, r, t] = turnMatrix(k); return [a * p + b * r, a * q + b * t, c * p + d * r, c * q + d * t]; }, [1, 0, 0, 1]));
    S.place = (s, x, y) => {
      const [a, b, c, d] = S.maps[s], nx = a * x + b + c * y, ny = a * y - (c * x + d), dx = a * x + b - c * y, dy = a * y + c * x + d, e = dx * dx + dy * dy;   // (Aτ − iC)/(Aτ + iC)
      return [(nx * dx + ny * dy) / e, (ny * dx - nx * dy) / e];
    };
    for (let s = 0, k = 0; s < sheets.length; s++) for (let j = 0; j < sheets[s].count; j++, k++) {
      const x = S.cx[k], y = S.cy[k], r = S.radius[k], p = S.place(s, x + r, y), q = S.place(s, x - r, y), t = S.place(s, x, y + r);
      const a = q[0] - p[0], b = q[1] - p[1], c = t[0] - p[0], d = t[1] - p[1], e = 2 * (a * d - b * c), f = a * a + b * b, g = c * c + d * d;
      const ux = (d * f - b * g) / e, uy = (a * g - c * f) / e; S.cx[k] = p[0] + ux; S.cy[k] = p[1] + uy; S.radius[k] = Math.hypot(ux, uy);
    }
    // From the disc to a sheet and its τ. False outside the disc, beyond the sheets and beyond the cusps.
    S.find = (wx, wy) => {
      if (wx * wx + wy * wy >= 1) return false;
      const e = (1 - wx) ** 2 + wy * wy; let x = -2 * wy / e, y = (1 - wx * wx - wy * wy) / e, s = 0;
      for (let n = 0, last = 9; n < 400; n++) {
        const i = x > 1 ? 0 : x < -1 ? 1 : (x + .5) ** 2 + y * y < .25 ? 2 : (x - .5) ** 2 + y * y < .25 ? 3 : -1;
        if (i < 0 || (i ^ 1) === last) break;
        s = S.next[4 * s + i]; last = i; if (s < 0) return false;
        if (i < 2) x += i ? 2 : -2; else { const c = i === 2 ? 2 : -2, dx = 1 + c * x, dy = c * y, d = dx * dx + dy * dy, t = (x * dx + y * dy) / d; y = y / d; x = t; }
      }
      S.sheet = s; S.tau[0] = x; S.tau[1] = y; return below(x, y, S.H);
    };
    S.read = (wx, wy, out) => { if (!S.find(wx, wy)) return -1; const k = sheets[S.sheet].read(S.tau[0], S.tau[1], out); return k < 0 ? -1 : first[S.sheet] + k; };
    S.owner = (wx, wy) => { if (!S.find(wx, wy)) return -1; const k = sheets[S.sheet].owner(S.tau[0], S.tau[1]); return k < 0 ? -1 : first[S.sheet] + k; };
    return S;
  }
  const LETTERS = [1, -1, 2, -2];

  // Repeat the reads that Julia made: the largest distance on the sphere, and how many owners differ
  function checkAtlas(atlas, meta) {
    const out = new Float64Array(4);
    let worst = 0, owners = 0;
    for (const r of meta.reference) {
      const k = atlas.read(r[0], r[1], out, r[7]);   // r[7]: the sheet, where there are several
      if (k !== r[2] + (atlas.first ? atlas.first[r[7]] : 0)) { owners++; if (k < 0) continue; }
      worst = Math.max(worst, chordal(out, r.slice(3, 7), meta.scale));
    }
    return { worst, owners, reads: meta.reference.length };
  }

  root.readAtlas = readAtlas; root.readSurface = readSurface; root.lambda = lambda; root.locate = locate; root.chordal = chordal; root.checkAtlas = checkAtlas;
  if (typeof module !== 'undefined') module.exports = { readAtlas, readSurface, lambda, locate, chordal, checkAtlas };
})(typeof globalThis !== 'undefined' ? globalThis : this);
