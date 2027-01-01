// The marks of the package: what a solution looks like, computed from its atlas of charts.
//
// One definition for paper, page and film. The first half computes geometry: every function returns path strings in the
// plane of z, y up, and the caller applies its own view. The second half assembles SVG. No colour is written here: the
// classes take their inks from tokens.css. Rule numbers are those of DESIGN.md.
//
//     load /web/atlas.js and marks.js, then
//     const D = await marks.load('/web/data/tritronquee')    // charts, poles, error maps
//     const F = marks.field(D.atlas, x0, x1, y0, y1, 1000)   // reads over a window
//     svg = `<style>${sheet.css}</style>` + sheet.ground(F) + sheet.real(F) + sheet.poles(D)
(function (root) {
  'use strict';
  const S6 = Math.sqrt(6);
  async function load(base) {
    const [a, m, e] = await Promise.all([fetch(base + '.atlas.bin').then(r => r.arrayBuffer()), fetch(base + '.json').then(r => r.json()), fetch(base + '.err.bin').then(r => r.arrayBuffer())]);
    const atlas = readAtlas(a), err = new Uint8Array(e), M = m.errors.size;
    const box = [m.cx - m.half, m.cx + m.half, m.cy - m.half, m.cy + m.half];
    // the stated error on the sphere, as log10, from the 200 x 200 grid
    const stated = (x, y) => {
      const i = Math.floor((x - box[0]) / (2 * m.half) * M), j = Math.floor((y - box[2]) / (2 * m.half) * M);
      if (i < 0 || j < 0 || i >= M || j >= M) return NaN;
      return m.errors.lo + (m.errors.hi - m.errors.lo) * err[j * M + i] / 255;
    };
    return { atlas, meta: m, box, stated, err, M, land: m.id === 'tritronquee' };   // only this one has a coast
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
    const out = [], used = new Set(); out.tol = Math.min(0.004, 0.25 * F.h); const walk = (k0) => {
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
  const path = (ls, tol = ls.tol ?? 0.004) => ls.filter(l => span(l) > 0.1).map(l => 'M' + thin(l, tol).map(q => q[0].toFixed(3) + ' ' + q[1].toFixed(3)).join('L') + (l.closed ? 'Z' : '')).join('');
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

(function (root) {
  'use strict';
  const M = root.marks, PART = 0.01;                    // land: u is −√(z/6) to 1 part in 100 (R20)
  const css = `.d0{fill:var(--depth-0)}.d1{fill:var(--depth-1)}.d2{fill:var(--depth-2)}.d3{fill:var(--depth-3)}.d4{fill:var(--depth-4)}.d5{fill:var(--depth-5)}.d6{fill:var(--depth-6)}
  .wet{--ink:var(--ink-sea)}.land{fill:var(--ground)}.red{stroke:var(--stylus);fill:none;stroke-linecap:round;stroke-linejoin:round}.dot{fill:var(--stylus)}.line{stroke:var(--ink);fill:none}.r2{stroke:var(--depth-3)}.r3{stroke:var(--depth-4)}.r4{stroke:var(--depth-5)}.r5{stroke:var(--depth-6)}.ruled{fill:none}
  .e0{fill:var(--error-0)}.e1{fill:var(--error-1)}.e2{fill:var(--error-2)}.e3{fill:var(--error-3)}.e4{fill:var(--error-4)}.e5{fill:var(--error-5)}.e6{fill:var(--error-6)}.ink{fill:var(--ink)}.lens{fill:var(--depth-0);fill-opacity:.08}.trace{stroke:var(--trace);fill:none}
  .m{font-family:var(--font-title);font-weight:600;fill:var(--ink)}.n{font-family:var(--font-sounding);font-style:italic;font-weight:500;fill:var(--ink)}.name{font-family:var(--font-text);font-weight:700;fill:var(--ink)}.redn{fill:var(--stylus-text);font-weight:700}.halo{paint-order:stroke;stroke:var(--depth-1)}`;
  const evenodd = (cls, d) => `<path class="${cls}" fill-rule="evenodd" d="${d}"/>`;
  // The sea in steps, its ruled tint, its contours and coast, the land. w is a line weight in units of z.
  function ground(F, { rule = 0.075, w = 0.012, land = true } = {}) {
    let g = `<path class="d0" d="M${F.x0} ${F.y0}h${(F.nx - 1) * F.h}v${(F.ny - 1) * F.h}h${-(F.nx - 1) * F.h}Z"/>`;
    M.STEPS.forEach((u, i) => { g += evenodd('d' + (i + 1), M.deeper(F, u)); });
    if (rule) [2, 3, 4, 5].forEach(i => { g += `<path class="ruled r${i}" stroke-width="${rule * (0.1 + 0.05 * i)}" d="${M.ruled(F, M.STEPS[i - 1], rule, land ? PART : 0)}"/>`; });
    M.STEPS.forEach(u => { g += `<path class="line wet" stroke-width="${w}" stroke-opacity=".7" d="${M.contour(F, u)}"/>`; });
    if (land) g += evenodd('land', M.land(F, PART)) + `<path class="line" stroke-width="${2.2 * w}" d="${M.coast(F, PART)}"/>`;
    return g;
  }
  const sea = F => n => F.d[n] > Math.log2(PART);
  // u real: solid where positive, dashed where negative
  function real(F, w = 0.04, on = sea(F)) {
    return `<path class="red" stroke-width="${w}" d="${M.path(M.phase(F, 0, on))}"/><path class="red" stroke-width="${w}" stroke-dasharray="${3.2 * w} ${3 * w}" d="${M.path(M.phase(F, 180, on))}"/>`;
  }
  const poles = (D, r = 0.1) => D.meta.poles.map(p => `<circle class="dot" cx="${p[0]}" cy="${p[1]}" r="${r}"/>`).join('');
  // The section of |u| along the points at(t), t from 0 to 1: columns of tint under a water line, cut at H
  function section(D, { X, Y, W, H, per, at, n = 3000, bed = 1.2 }) {
    const o = new Float64Array(4), v = [], f = q => q.toFixed(2);
    for (let i = 0; i <= n; i++) { const z = at(i / n); v.push(M.valueAt(D.atlas, z[0], z[1], o)); }
    const dep = i => Math.min(H, 2 ** Math.min(v[i].l, 9) * per), x = i => X + W * i / n;
    const step = i => M.STEPS.filter(u => 2 ** v[i].l > u).length;
    let g = '', s0 = step(0), from = 0, rules = '';
    const col = (a, b, s) => { let p = `M${f(x(a))} ${f(Y)}`; for (let i = a; i <= b; i++) p += `L${f(x(i))} ${f(Y + dep(i))}`; return `<path class="d${s}" d="${p}L${f(x(b))} ${f(Y)}Z"/>`; };
    for (let i = 1; i <= n; i++) if (step(i) !== s0 || i === n) { g += col(from, i, s0); rules += `M${f(x(i))} ${f(Y)}V${f(Y + dep(i))}`; from = i; s0 = step(i); }
    // the bed: its texture is the phase. Red strokes where Re u > 0, dots where Re u < 0.
    let line = '', red = '', dots = '';
    for (let i = 0; i <= n; i++) line += (i ? 'L' : 'M') + f(x(i)) + ' ' + f(Y + dep(i));
    for (let i = 1, run = 0; i < n; i++) {
      if (dep(i) >= H && dep(i - 1) >= H) continue;
      const X0 = x(i - 1), Y0 = Y + dep(i - 1), dx = x(i) - X0, dy = Y + dep(i) - Y0, L = Math.hypot(dx, dy) || 1e-9, tx = dx / L, ty = dy / L, nx = -ty, ny = tx;
      const pos = v[i].c > 0, gap = bed * (pos ? .32 : .5);
      let q = Math.max(0, gap - run);
      if (q > L) { run += L; continue; }
      for (; q <= L; q += gap) {
        const a = X0 + tx * q, b = Y0 + ty * q;
        if (pos) red += `M${f(a + nx * bed * .15)} ${f(b + ny * bed * .15)}l${f(nx * bed + tx * bed * .35)} ${f(ny * bed + ty * bed * .35)}`;
        else dots += `M${f(a + nx * bed * .35)} ${f(b + ny * bed * .35)}h.01M${f(a + nx * bed * .85 + tx * gap / 2)} ${f(b + ny * bed * .85 + ty * gap / 2)}h.01`;
        run = L - q;
      }
    }
    return { svg: g + `<path class="line" stroke-width="${bed * .08}" stroke-dasharray="${bed * .5} ${bed * .4}" d="${rules}"/><path class="red" stroke-width="${bed * .17}" d="${red}"/><path class="line" stroke-width="${bed * .22}" stroke-linecap="round" d="${dots}"/><path class="line" stroke-width="${bed * .2}" stroke-linejoin="round" d="${line}"/>`, v, dep, x };
  }
  // The charts whose centres lie in a window: rims, centres and the digits each states there (−log10 of its error)
  function charts(D, [x0, x1, y0, y1], { w = 0.008, dot = 0.02, skip = () => false } = {}) {
    const A = D.atlas, list = []; let rims = '', dots = '';
    for (let k = 0; k < A.count; k++) {
      const x = A.cx[k], y = A.cy[k], r = A.radius[k];
      if (A.n[k] < 0 || skip(k)) continue;
      const dx = Math.max(x0 - x, 0, x - x1), dy = Math.max(y0 - y, 0, y - y1);
      if (dx * dx + dy * dy > r * r) continue;
      rims += M.disc(x, y, r);
      if (dx || dy) continue;
      dots += M.disc(x, y, dot); list.push({ k, x, y, r, digits: -D.stated(x, y) });
    }
    return { rims, dots, list, svg: `<g class="wet"><path class="line" stroke-width="${w}" d="${rims}"/><path fill="var(--ink)" d="${dots}"/></g>` };
  }

  // All twelve phases (R33). Real u is heavy: solid at 0°, dashed at 180°. Between them the lines are thin: solid where
  // Im u > 0 and dotted where Im u < 0, so the sense in which the phase turns can be read at any pole.
  const ABOVE = [30, 60, 90, 120, 150], BELOW = [210, 240, 270, 300, 330];
  function fan(F, w = 0.02, on = () => true) {
    const set = a => a.map(d => M.path(M.phase(F, d, on), 0.002)).join('');
    return `<path class="red" stroke-width="${0.42 * w}" d="${set(ABOVE)}"/><path class="red" stroke-width="${0.5 * w}" stroke-dasharray="0 ${1.5 * w}" d="${set(BELOW)}"/>${real(F, w, on)}`;
  }
  // The graticule over [x0, x1] × [y0, y1]: every unit, each fifth heavier (R36)
  function graticule([x0, x1, y0, y1], w = 0.009, step = 1) {
    let a = '', b = '';
    for (let i = Math.ceil(x0 / step); i * step <= x1; i++) (i % 5 ? (a += `M${i * step} ${y0}V${y1}`) : (b += `M${i * step} ${y0}V${y1}`));
    for (let j = Math.ceil(y0 / step); j * step <= y1; j++) (j % 5 ? (a += `M${x0} ${j * step}H${x1}`) : (b += `M${x0} ${j * step}H${x1}`));
    return `<path class="line" stroke-width="${w}" stroke-opacity=".32" d="${a}"/><path class="line" stroke-width="${1.8 * w}" stroke-opacity=".5" d="${b}"/>`;
  }
  // The error as a map of its own, in the plane of z (R38): steps of half a decade from 10^-16 up. part 0 is what the
  // atlas states and part 1 the true error. A step is drawn on the median of 3 × 3 cells, which keeps its edges whole.
  const ERRORS = [-16, -15.5, -15, -14.5, -14, -13.5];
  function errors(D, part = 0, w = 0.02) {
    const n = D.M, at = (i, j) => D.err[part * n * n + Math.min(n - 1, Math.max(0, j)) * n + Math.min(n - 1, Math.max(0, i))];
    const l = new Float32Array(n * n), h = 2 * D.meta.half / n;
    for (let j = 0, k = 0; j < n; j++) for (let i = 0; i < n; i++, k++) {
      const v = []; for (let b = -1; b < 2; b++) for (let a = -1; a < 2; a++) v.push(at(i + a, j + b));
      v.sort((p, q) => p - q); l[k] = D.meta.errors.lo + (D.meta.errors.hi - D.meta.errors.lo) * v[4] / 255;
    }
    const F = { x0: D.box[0], y0: D.box[2], h: 2 * D.meta.half / (n - 1), nx: n, ny: n };
    const up = e => M.path(M.lines(F, k => l[k], e + 1e-4, { pad: -99 }), h / 8);
    return `<path class="e0" d="M${D.box[0]} ${D.box[2]}H${D.box[1]}V${D.box[3]}H${D.box[0]}Z"/>` + ERRORS.map((e, i) => `<path class="e${i + 1}" fill-rule="evenodd" d="${up(e)}"/>`).join('') +
      `<path class="line" stroke-width="${w}" stroke-opacity=".45" d="${ERRORS.map(up).join('')}"/>`;
  }
  // The key of depth, drawn as what it stands for: a stair down the sea bed, each column as deep as its tint (R39)
  // unit multiplies the steps, and up = true turns the stair into a flight of peaks.
  function stair(x, y, w, h, size = 3.3, { unit = 1, up = false } = {}) {
    const label = unit === 1 ? ['0', '½', '1', '2', '4', '8', '16'] : ['0', ...M.STEPS.map(u => String(+(u * unit).toPrecision(3)))], deep = [.06, .12, .2, .32, .5, .74, 1, 1.16];
    const Y = d => up ? y + h * (1.16 - d) : y + h * d, top = up ? y + 1.16 * h : y, T = up ? top + size * 1.1 : y - size * .5; let s = '', t = '';
    for (let i = 0; i < 7; i++) { s += `<path class="d${i}" d="M${x + w * i / 7} ${top}h${w / 7}V${Y(deep[i + 1])}L${x + w * i / 7} ${Y(deep[i])}Z"/>`; t += `<text class="n" x="${x + w * i / 7}" y="${T}" font-size="${size}">${label[i]}</text>`; }
    const bed = deep.map((d, i) => `${i ? 'L' : 'M'}${x + w * i / 7} ${Y(d)}`).join('');
    return s + `<path class="line" stroke-width="${size * .1}" d="M${x} ${top}h${w}"/><path class="line" stroke-width="${size * .08}" stroke-linejoin="round" d="${bed}"/>` + t + `<text class="n" x="${x + w}" y="${T}" font-size="${size}" text-anchor="end">∞</text>`;
  }
  // The stair of the error, flat: seven equal boxes (R38)
  function errorKey(x, y, w, h, size = 3.3) {
    let s = ''; for (let i = 0; i < 7; i++) s += `<rect class="e${i}" x="${x + w * i / 7}" y="${y}" width="${w / 7}" height="${h}"/>`;
    for (const [i, e] of [[1, -16], [3, -15], [5, -14]]) s += `<text class="n" x="${x + w * i / 7}" y="${y + h + size * 1.15}" font-size="${size}" text-anchor="middle">10<tspan font-size="${size * .7}" dy="${-size * .36}">−${-e}</tspan></text>`;
    return s + `<path class="line" stroke-width="${size * .06}" d="M${x} ${y}h${w}v${h}h${-w}Z"/>`;
  }
  // The key of Im u for a stack of branches (R56): seven tints side by side, and the red line in the middle one
  function sides(x, y, w, h, size = 3.3, q = 1) {
    let s = ''; for (let i = 0; i < 7; i++) s += `<rect class="d${i}" x="${x + w * i / 7}" y="${y}" width="${w / 7}" height="${h}"/>`;
    for (const i of [-2.5, -.5, .5, 2.5]) s += `<text class="n" x="${x + w * (i + 3.5) / 7}" y="${y + h + size * 1.15}" font-size="${size}" text-anchor="middle">${String(+(i * q).toPrecision(2)).replace('-', '−')}</text>`;
    return s + `<path class="line" stroke-width="${size * .06}" d="M${x} ${y}h${w}v${h}h${-w}Z"/><path class="red" stroke-width="${size * .16}" d="M${x + w / 2} ${y}v${h}"/>`;
  }
  // The ring: the plane of u itself, with the tint of its modulus and the line of its phase (R39). It is the whole code.
  function ring(x, y, R, size = 3.3) {
    const r = u => R * (Math.log2(u) + 3) / 8, step = [32, 16, 8, 4, 2, 1, .5]; let s = '';
    step.forEach((u, i) => { s += `<circle class="d${6 - i}" cx="${x}" cy="${y}" r="${r(u).toFixed(3)}"/>`; });
    s += `<path class="line" stroke-width="${size * .05}" stroke-opacity=".7" d="${step.map(u => M.disc(x, y, r(u))).join('')}"/>`;
    const ray = (d, a = 0) => { const t = d * Math.PI / 180; return `M${(x + a * Math.cos(t)).toFixed(3)} ${(y - a * Math.sin(t)).toFixed(3)}L${(x + R * Math.cos(t)).toFixed(3)} ${(y - R * Math.sin(t)).toFixed(3)}`; }, w = size * .15;
    s += `<path class="red" stroke-width="${.42 * w}" d="${ABOVE.map(d => ray(d)).join('')}"/><path class="red" stroke-width="${.5 * w}" stroke-dasharray="0 ${1.5 * w}" d="${BELOW.map(d => ray(d)).join('')}"/><path class="red" stroke-width="${w}" d="${ray(0)}"/><path class="red" stroke-width="${w}" stroke-dasharray="${3.2 * w} ${3 * w}" d="${ray(180)}"/>`;
    const q = R + size * .5;
    return s + `<text class="m redn" font-size="${size}" x="${x + q}" y="${y + size * .35}">0°</text><text class="m redn" font-size="${size}" x="${x}" y="${y - q}" text-anchor="middle">90°</text><text class="m redn" font-size="${size}" x="${x - q}" y="${y + size * .35}" text-anchor="end">180°</text><text class="m redn" font-size="${size}" x="${x}" y="${y + q + size * .75}" text-anchor="middle">270°</text>`;
  }
  // A name spread along what it names (R15): from (x, y), turned by r degrees, over a length L
  const name = (s, x, y, r, L, size = 9) => `<text class="name" transform="translate(${x} ${y}) rotate(${r})" font-size="${size}" textLength="${L}" lengthAdjust="spacing">${s}</text>`;
  // The double rule, thick outside and thin inside (R37). gaps = [[side, from, to], …] opens it where the form goes through.
  function frame(x, y, w, h, t = .95, gaps = []) {
    const edge = (d, width) => ['t', 'r', 'b', 'l'].map(side => {
      const X = x - d, Y = y - d, W = w + 2 * d, H = h + 2 * d, len = side === 't' || side === 'b' ? W : H;
      const cuts = gaps.filter(g => g[0] === side).map(g => [g[1] + d, g[2] + d]).sort((a, b) => a[0] - b[0]);
      let from = -width / 2, p = '';
      for (const c of [...cuts, [len + width / 2, 0]]) {
        p += side === 't' ? `M${X + from} ${Y}H${X + c[0]}` : side === 'b' ? `M${X + from} ${Y + H}H${X + c[0]}` : side === 'l' ? `M${X} ${Y + from}V${Y + c[0]}` : `M${X + W} ${Y + from}V${Y + c[0]}`;
        from = c[1];
      }
      return p;
    }).join('');
    return `<path class="line" stroke-width="${t * .3}" d="${edge(0, t * .3)}"/><path class="line" stroke-width="${t}" d="${edge(t * 1.7, t)}"/>`;
  }
  // A trace on soot over its clock (R40): values v in 0…1 drawn up to the fraction p, one beat of the wave per `beat` samples
  function trace(v, x, y, w, h, { p = 1, beat = 50, t = .5 } = {}) {
    const n = v.length - 1, m = Math.max(1, Math.floor(p * n)), f = q => q.toFixed(2); let s = '', k = '';
    const skip = Math.max(1, Math.floor(n / 900));
    for (let i = 0; i <= m; i += skip) s += (i ? 'L' : 'M') + f(x + w * i / n) + ' ' + f(y - h * v[i]);
    const beats = n / beat, W = w / beats, a = Math.min(W * .45, h * .12);
    for (let i = 0; i < Math.floor(beats * p); i++) k += `${i ? '' : `M${f(x)} ${f(y + 3.4 * a)}`}q${f(W / 4)} ${f(-2 * a)} ${f(W / 2)} 0t${f(W / 2)} 0`;
    return `<path class="trace" stroke-width="${t}" stroke-linejoin="round" d="${s}"/><path class="trace" stroke-width="${t * .7}" d="${k}"/>`;
  }
  root.sheet = { css, PART, ERRORS, ground, real, fan, poles, section, sea, charts, graticule, errors, stair, errorKey, sides, ring, name, frame, trace };
})(globalThis);
