// The marks of the sheet, computed from the atlas of charts. One definition for print (SVG), screen and film
// (Path2D): every function returns path strings in the plane of z, y up, and the page applies its own view.
(function (root) {
  'use strict';
  const S6 = Math.sqrt(6);
  async function load(base = '/design/data/tritronquee') {
    const [a, m, e] = await Promise.all([fetch(base + '.atlas.bin').then(r => r.arrayBuffer()), fetch(base + '.json').then(r => r.json()), fetch(base + '.err.bin').then(r => r.arrayBuffer())]);
    const atlas = readAtlas(a), err = new Uint8Array(e), M = m.errors.size;
    const box = [m.cx - m.half, m.cx + m.half, m.cy - m.half, m.cy + m.half];
    // the stated error on the sphere, as log10, from the 200 x 200 grid
    const stated = (x, y) => {
      const i = Math.floor((x - box[0]) / (2 * m.half) * M), j = Math.floor((y - box[2]) / (2 * m.half) * M);
      if (i < 0 || j < 0 || i >= M || j >= M) return NaN;
      return m.errors.lo + (m.errors.hi - m.errors.lo) * err[j * M + i] / 255;
    };
    return { atlas, meta: m, box, stated, err, M };
  }
  const CAP = 7;                                   // log2|u| is cut at 2^±7
  // log2|u|, the unit phase of u, and the distance of u from -sqrt(z/6) relative to its size
  function valueAt(atlas, x, y, o) {
    const k = atlas.read(x, y, o);
    if (k < 0) return null;
    const p = Math.hypot(o[0], o[1]), q = Math.hypot(o[2], o[3]);
    const wr = o[0] * o[2] + o[1] * o[3], wi = o[1] * o[2] - o[0] * o[3], w = Math.hypot(wr, wi) || 1;
    return { k, l: Math.max(-CAP, Math.min(CAP, Math.log2(p / q))), c: wr / w, s: wi / w };
  }
  function away(x, y, v) {
    const r = Math.hypot(x, y), t = Math.atan2(y, x) / 2, m = Math.sqrt(r) / S6, u = 2 ** v.l;
    if (m === 0) return CAP;
    return Math.min(CAP, Math.log2(Math.max(Math.hypot(u * v.c + m * Math.cos(t), u * v.s + m * Math.sin(t)) / m, 1e-6)));
  }
  function field(atlas, x0, x1, y0, y1, nx) {
    const h = (x1 - x0) / (nx - 1), ny = Math.round((y1 - y0) / h) + 1, N = nx * ny, o = new Float64Array(4);
    const l = new Float32Array(N), c = new Float32Array(N), s = new Float32Array(N), d = new Float32Array(N);
    for (let j = 0, n = 0; j < ny; j++) for (let i = 0; i < nx; i++, n++) {
      const x = x0 + i * h, y = y0 + j * h, v = valueAt(atlas, x, y, o);
      if (!v) { l[n] = -CAP; d[n] = CAP; continue; }
      l[n] = v.l; c[n] = v.c; s[n] = v.s; d[n] = away(x, y, v);
    }
    return { x0, y0, h, nx, ny, l, c, s, d };
  }
  // Level lines of f at level, by marching squares, joined into polylines. pad closes them at the edge.
  function lines(F, f, level, { pad, keep } = {}) {
    const P = pad === undefined ? 0 : 1, W = F.nx + 2 * P, H = F.ny + 2 * P;
    const at = (i, j) => (i < P || j < P || i >= W - P || j >= H - P) ? pad : f(( j - P) * F.nx + i - P);
    const next = new Map(), pts = new Map();
    const eps = 1e-6;
    const edge = (i, j, v) => {                    // the point on an edge: v = 0 along x, 1 along y
      const key = 2 * (j * W + i) + v;
      if (!pts.has(key)) {
        const a = at(i, j) - level, b = (v ? at(i, j + 1) : at(i + 1, j)) - level, t = Math.max(eps, Math.min(1 - eps, a / (a - b)));
        const X = Math.max(0, Math.min(F.nx - 1, i - P + (v ? 0 : t))), Y = Math.max(0, Math.min(F.ny - 1, j - P + (v ? t : 0)));
        pts.set(key, [F.x0 + X * F.h, F.y0 + Y * F.h]);
      }
      return key;
    };
    const link = (a, b) => { (next.get(a) || next.set(a, []).get(a)).push(b); (next.get(b) || next.set(b, []).get(b)).push(a); };
    for (let j = 0; j < H - 1; j++) for (let i = 0; i < W - 1; i++) {
      if (keep && !keep((j - P) * F.nx + i - P)) continue;
      const a = at(i, j) > level, b = at(i + 1, j) > level, c = at(i + 1, j + 1) > level, d = at(i, j + 1) > level;
      const n = a + 2 * b + 4 * c + 8 * d;
      if (n === 0 || n === 15) continue;
      const B = () => edge(i, j, 0), R = () => edge(i + 1, j, 1), T = () => edge(i, j + 1, 0), L = () => edge(i, j, 1);
      if (n === 1 || n === 14) link(L(), B()); else if (n === 2 || n === 13) link(B(), R()); else if (n === 4 || n === 11) link(R(), T());
      else if (n === 8 || n === 7) link(T(), L()); else if (n === 3 || n === 12) link(L(), R()); else if (n === 6 || n === 9) link(B(), T());
      else if (n === 5) { link(L(), B()); link(R(), T()); } else { link(B(), R()); link(T(), L()); }
    }
    const out = [], used = new Set(), walk = (k0) => {
      const line = [pts.get(k0)]; let k = k0; used.add(k);
      for (;;) { const n = next.get(k).find(q => !used.has(q)); if (n === undefined) break; used.add(n); line.push(pts.get(n)); k = n; }
      if (next.get(k).includes(k0) && line.length > 2) line.closed = true;
      return line;
    };
    for (const [k, v] of next) if (v.length === 1 && !used.has(k)) out.push(walk(k));
    for (const k of next.keys()) if (!used.has(k)) out.push(walk(k));
    return out;
  }
  // Drop points nearer than tol to the chord (Douglas-Peucker)
  function thin(p, tol) {
    if (p.length < 4) return p;
    const keep = new Uint8Array(p.length); keep[0] = keep[p.length - 1] = 1;
    const mid = p.closed ? p.length >> 1 : 0; if (mid) keep[mid] = 1;
    const st = mid ? [[0, mid], [mid, p.length - 1]] : [[0, p.length - 1]];
    while (st.length) {
      const [a, b] = st.pop(), [ax, ay] = p[a], [bx, by] = p[b], L = Math.hypot(bx - ax, by - ay) || 1e-9;
      let w = tol, at = -1;
      for (let i = a + 1; i < b; i++) { const q = Math.abs((bx - ax) * (p[i][1] - ay) - (by - ay) * (p[i][0] - ax)) / L; if (q > w) { w = q; at = i; } }
      if (at > 0) { keep[at] = 1; st.push([a, at], [at, b]); }
    }
    const out = p.filter((_, i) => keep[i]); out.closed = p.closed; return out;
  }
  const span = l => { let a = 1e9, b = -1e9, c = 1e9, d = -1e9; for (const [x, y] of l) { a = Math.min(a, x); b = Math.max(b, x); c = Math.min(c, y); d = Math.max(d, y); } return b - a + d - c; };
  // specks smaller than a tenth of a unit come from saddles that fall within a cell of a level
  const path = (ls, tol = 0.004) => ls.filter(l => span(l) > 0.1).map(l => 'M' + thin(l, tol).map(q => q[0].toFixed(3) + ' ' + q[1].toFixed(3)).join('L') + (l.closed ? 'Z' : '')).join('');
  // The regions |u| > level (closed, for filling with evenodd), and the land
  const deeper = (F, u) => path(lines(F, n => F.l[n], Math.log2(u), { pad: -99 }));
  const land = (F, part) => path(lines(F, n => -F.d[n], -Math.log2(part), { pad: -99 }));
  const coast = (F, part) => path(lines(F, n => -F.d[n], -Math.log2(part)));
  const contour = (F, u) => path(lines(F, n => F.l[n], Math.log2(u)));
  // The lines arg u = deg. inside(x, y) says where they are drawn; near a pole or a zero they stop.
  function phase(F, deg, inside) {
    const a = deg * Math.PI / 180, ca = Math.cos(a), sa = Math.sin(a);
    const keep = n => {
      const q = [n, n + 1, n + F.nx, n + F.nx + 1];
      return q.every(m => F.c[m] * ca + F.s[m] * sa > 0.15) && (!inside || inside(n));
    };
    return lines(F, n => F.s[n] * ca - F.c[n] * sa, 0, { keep });
  }
  // Ruled tint: horizontal rules at the given pitch, only where |u| > level and off the land
  function ruled(F, u, pitch, part) {
    const L = Math.log2(u), D = part ? Math.log2(part) : -99; let out = '';
    const top = F.y0 + (F.ny - 1) * F.h;
    for (let r = Math.ceil(F.y0 / pitch); r * pitch < top; r++) {
      const y = r * pitch, g = (y - F.y0) / F.h, j = Math.min(F.ny - 2, Math.floor(g)), t = g - j;
      const v = i => { const n = j * F.nx + i; return Math.min(F.l[n] * (1 - t) + F.l[n + F.nx] * t - L, F.d[n] * (1 - t) + F.d[n + F.nx] * t - D); };
      let on = v(0) > 0, from = F.x0, p = v(0);
      for (let i = 1; i < F.nx; i++) {
        const q = v(i);
        if ((q > 0) !== on) { const x = F.x0 + (i - 1 + p / (p - q)) * F.h; if (on) out += `M${from.toFixed(3)} ${y.toFixed(3)}H${x.toFixed(3)}`; else from = x; on = !on; }
        p = q;
      }
      if (on) out += `M${from.toFixed(3)} ${y.toFixed(3)}H${(F.x0 + (F.nx - 1) * F.h).toFixed(3)}`;
    }
    return out;
  }
  // The zeros of u in the field, by the winding of the phase about each cell; poles are counted as a check
  function zeros(F) {
    const z = []; let poles = 0; const ang = (n, m) => Math.atan2(F.s[m] * F.c[n] - F.c[m] * F.s[n], F.c[n] * F.c[m] + F.s[n] * F.s[m]);
    for (let j = 0; j < F.ny - 1; j++) for (let i = 0; i < F.nx - 1; i++) {
      const n = j * F.nx + i, w = Math.round((ang(n, n + 1) + ang(n + 1, n + F.nx + 1) + ang(n + F.nx + 1, n + F.nx) + ang(n + F.nx, n)) / (2 * Math.PI));
      if (w > 0) z.push([F.x0 + (i + .5) * F.h, F.y0 + (j + .5) * F.h]); else if (w < 0) poles++;
    }
    return { zeros: z, poles };
  }
  const isLand = (atlas, x, y, part, o) => { const v = valueAt(atlas, x, y, o || new Float64Array(4)); return !!v && away(x, y, v) < Math.log2(part); };
  const disc = (x, y, r) => `M${(x - r).toFixed(3)} ${y.toFixed(3)}a${r.toFixed(3)} ${r.toFixed(3)} 0 1 0 ${(2 * r).toFixed(3)} 0a${r.toFixed(3)} ${r.toFixed(3)} 0 1 0 ${(-2 * r).toFixed(3)} 0Z`;
  // The charts that a cover needs at a point: here every chart, in the order in which it was placed
  root.marks = { load, valueAt, away, field, lines, thin, path, deeper, land, coast, contour, phase, ruled, zeros, isLand, disc, STEPS: [0.5, 1, 2, 4, 8, 16] };
})(globalThis);
