// The stones: each prints where one thing is true of the value u = P/Q, and nowhere else (R2).
// A sheet is one byte per pixel, one bit per stone; the picture is looked up from the byte, so a stone can be
// lifted off without reading the atlas again. Everything is computed from web/atlas.js and the data files.
const STONE = { yellow: 1, red: 2, blue: 4, key: 8, gold: 16, shade: 32, error: 64, bare: 128 };
const ALL = STONE.yellow | STONE.red | STONE.blue | STONE.key;
// Half turns of the argument, 120 degrees apart: their overprints name six sixths of the circle (R3)
const TURN = { yellow: 300, red: 60, blue: 180 };
const css = name => getComputedStyle(document.documentElement).getPropertyValue(name).trim();
const rgb = hex => [1, 3, 5].map(i => parseInt(hex.slice(i, i + 2), 16));

async function loadData(root = '/') {
  const [a, m, e] = await Promise.all([fetch(root + 'design/data/tritronquee.atlas.bin').then(r => r.arrayBuffer()),
    fetch(root + 'design/data/tritronquee.json').then(r => r.json()), fetch(root + 'design/data/tritronquee.err.bin').then(r => r.arrayBuffer())]);
  return { atlas: readAtlas(a), meta: m, err: new Uint8Array(e) };
}

// Grain (R5): a tile of thresholds 0..255, every value equally often. Noise without its slow part, as chalk
// leaves on a grained stone. Seeded, so the same sheet always has the same grain.
const GRAIN = (() => {
  const n = 256; let s = 20071; const rnd = () => ((s = (s * 48271) % 2147483647) / 2147483647);
  const a = Float32Array.from({ length: n * n }, rnd);
  const blur = (f, r) => { let g = f; for (const [dx, dy] of [[1, 0], [0, 1]]) { const h = new Float32Array(n * n);
    for (let y = 0; y < n; y++) for (let x = 0; x < n; x++) { let t = 0; for (let k = -r; k <= r; k++) t += g[((y + dy * k + n) % n) * n + (x + dx * k + n) % n]; h[y * n + x] = t / (2 * r + 1); } g = h; } return g; };
  const p = blur(a, 1), q = blur(a, 4), d = p.map((v, i) => v - q[i]);
  const order = Uint32Array.from(d.keys()).sort((i, j) => d[i] - d[j]), out = new Uint8Array(n * n);
  order.forEach((i, k) => { out[i] = (k * 256) / (n * n) | 0; });
  return out;
})();

// Read the atlas on w x h pixels of the window [x0, x1] x [.., y1] (y up). cos and sin of the argument, log2 |u|, owner
function read(atlas, win, w, h) {
  const f = { w, h, win, step: (win.x1 - win.x0) / w, c: new Float32Array(w * h), s: new Float32Array(w * h), L: new Float32Array(w * h), k: new Int16Array(w * h) };
  const o = new Float64Array(4), d = f.step;
  for (let j = 0, i = 0; j < h; j++) for (let l = 0; l < w; l++, i++) {
    f.k[i] = atlas.read(win.x0 + (l + .5) * d, win.y1 - (j + .5) * d, o);
    const re = o[0] * o[2] + o[1] * o[3], im = o[1] * o[2] - o[0] * o[3], m = Math.hypot(re, im) || 1e-300;
    f.c[i] = re / m; f.s[i] = im / m; f.L[i] = Math.log2(m / (o[2] * o[2] + o[3] * o[3] + 1e-300));
  }
  return f;
}
const TURN7 = Math.PI / 24, STEP = TURN7 / Math.LN2;
const smooth = (a, b, x) => { const t = Math.min(1, Math.max(0, (x - a) / (b - a))); return t * t * (3 - 2 * t); };

// Print the sheet. px = pixels per unit of drawn size (a pixel of the page), so that line and grain keep their size
function stones(f, { px = 2, grain = 1, atlas, data, damask = .26, cells = false, plates = 0, rim: edge = .8, error = false } = {}) {
  const { w, h, c, s, L } = f, out = new Uint8Array(w * h), g = Math.max(1, Math.round(px * grain));
  const dir = ['yellow', 'red', 'blue'].map(n => [STONE[n], Math.cos(TURN[n] * Math.PI / 180), Math.sin(TURN[n] * Math.PI / 180), STONE[n] * 37]);
  for (let j = 0, i = 0; j < h; j++) for (let l = 0; l < w; l++, i++) {
    const v = L[i]; let b = 0;
    if (v < 4) {                                             // the inks of the phase end at |u| = 16
      // tone: thins out to bare paper at a zero; every second octave a shade lighter (R4)
      let t = v > 0 && (Math.floor(v) & 1) ? .74 : 1;
      // damask: where u changes slowly, squares of 7.5 degrees of arg u by the same step of log |u|, in a second tone (R4)
      if (damask && l && j && l < w - 1 && j < h - 1) {
        const size = STEP * 2 / (Math.hypot(L[i + 1] - L[i - 1], L[i + w] - L[i - w]) + 1e-12) / px, a = smooth(7, 16, size);
        if (a && (Math.floor(v / STEP + 1e-6) + Math.floor((Math.atan2(s[i], c[i]) + 7) / TURN7)) & 1) t *= 1 - damask * a;
      }
      const tone = 256 * Math.min(smooth(-3.6, 0, v), t);
      for (const [bit, cx, sx, off] of dir)
        if (c[i] * cx + s[i] * sx > 0 && GRAIN[(((j / g | 0) + off) & 255) * 256 + (((l / g | 0) + 3 * off) & 255)] < tone) b |= bit;
    } else if (v >= 5) b |= STONE.key;                       // the core: |u| > 32. Between lies bare paper
    // key drawing: |u| = 1, 2, 4, 8, 16, heavier towards the pole (R6)
    if (l && j && l < w - 1 && j < h - 1 && v > -.5 && v < 4.6) {
      const n = Math.round(v); 
      if (n >= 0 && n <= 4) { const gr = Math.hypot(L[i + 1] - L[i - 1], L[i + w] - L[i - w]) / 2; if (Math.abs(v - n) < gr * px * (.3 + .13 * n)) b |= STONE.key; }
    }
    out[i] = b;
  }
  if (cells) {                                               // the wire between the areas that two charts answer for (R7)
    const t = Math.max(1, Math.round(px * cells));
    for (let j = 0; j < h - t; j++) for (let l = 0; l < w - t; l++) { const i = j * w + l, k = f.k[i]; if (k !== f.k[i + t] || k !== f.k[i + t * w] || k !== f.k[i + t * w + t]) out[i] |= STONE.gold; }
  }
  if (error) {                                               // the stated error, 1e-16 bare to 1e-13 full, as grain
    const n = data.meta.errors.size, part = error === 'true' ? n * n : 0, { cx, cy, half } = data.meta, W = f.win;
    for (let j = 0, i = 0; j < h; j++) for (let l = 0; l < w; l++, i++) {
      const x = ((W.x0 + (l + .5) * f.step) - cx + half) / (2 * half) * n - .5, y = ((W.y1 - (j + .5) * f.step) - cy + half) / (2 * half) * n - .5;
      const a = Math.min(n - 2, Math.max(0, x | 0)), b = Math.min(n - 2, Math.max(0, y | 0)), p = Math.min(1, Math.max(0, x - a)), q = Math.min(1, Math.max(0, y - b)), e = data.err, o = part;
      const v = (e[o + b * n + a] * (1 - p) + e[o + b * n + a + 1] * p) * (1 - q) + (e[o + (b + 1) * n + a] * (1 - p) + e[o + (b + 1) * n + a + 1] * p) * q;
      if (GRAIN[(((j / g | 0) + 91) & 255) * 256 + (((l / g | 0) + 17) & 255)] < 256 * ((-18 + 8 * v / 255) + 16) / 3) out[i] |= STONE.error;
    }
  }
  if (plates) {                                              // the first `plates` charts, laid like plates (R8)
    const on = new Uint8Array(w * h), W = f.win, d = f.step, rim = px * edge;
    for (let k = 0; k < Math.min(plates, atlas.count); k++) {
      const X = (atlas.cx[k] - W.x0) / d, Y = (W.y1 - atlas.cy[k]) / d, r = atlas.radius[k] / d, cast = Math.min(px * 7, r * .22), R = r + cast;
      for (let j = Math.max(0, Math.floor(Y - R)); j <= Math.min(h - 1, Math.ceil(Y + R)); j++) {
        const dy = j + .5 - Y, a = Math.sqrt(Math.max(0, R * R - dy * dy));
        for (let l = Math.max(0, Math.floor(X - a)); l <= Math.min(w - 1, Math.ceil(X + a)); l++) {
          const q = Math.hypot(l + .5 - X, dy), i = j * w + l;
          if (q <= r) on[i] = q > r - rim ? 2 : 1;
          else if (on[i] && GRAIN[(((j / g | 0) + 40) & 255) * 256 + ((l / g | 0) & 255)] < 165 * (1 - (q - r) / cast) ** 1.6) on[i] = on[i] === 2 ? 2 : 3;
        }
      }
    }
    for (let i = 0; i < on.length; i++) { if (!on[i]) out[i] = STONE.bare; else if (on[i] === 2) out[i] |= STONE.gold; else if (on[i] === 3) out[i] |= STONE.shade; }
  }
  return out;
}

// What a byte looks like: the inks of the phase multiply on the paper, gold covers, the dark stone comes last
// ground: what lies under the inks; wire: the ink of the gold stone, so that figure and ground can change places (R4)
function lookup(mask, ground = css('--paper'), wire = css('--stone-gold')) {
  const paper = rgb(ground), white = rgb(css('--paper')), key = rgb(css('--ink')), gold = rgb(wire), bare = rgb(css('--ground'));
  const inks = [['yellow', 1], ['red', 2], ['blue', 4]].map(([n, b]) => [b, rgb(css('--stone-' + n))]), t = new Uint32Array(256);
  for (let b = 0; b < 256; b++) {
    const v = b & (mask | STONE.bare); let q = paper.slice();
    for (const [bit, ink] of inks) if (v & bit) q = q.map((x, i) => x * ink[i] / white[i]);
    if (v & STONE.gold) q = gold;
    if (v & (STONE.shade | STONE.key | STONE.error)) q = key;
    if (v & STONE.bare) q = bare;
    q = q.map(x => Math.min(255, Math.round(x)));
    t[b] = (255 << 24) | (q[2] << 16) | (q[1] << 8) | q[0];
  }
  return t;
}
function paint(canvas, sheet, w, h, mask, ground, wire) {
  canvas.width = w; canvas.height = h;
  const g = canvas.getContext('2d'), im = g.createImageData(w, h), p = new Uint32Array(im.data.buffer), t = lookup(mask, ground, wire);
  for (let i = 0; i < sheet.length; i++) p[i] = t[sheet[i]];
  g.putImageData(im, 0, 0);
}

// A window of a field, and of its sheet, on whole pixels: pieces cut from one sheet stay in register (R11)
function cut(f, a, x0, y0, w, h) { const o = new a.constructor(w * h); for (let j = 0; j < h; j++) o.set(a.subarray((y0 + j) * f.w + x0, (y0 + j) * f.w + x0 + w), j * w); return o; }
function cutField(f, x0, y0, w, h) {
  const g = { w, h, step: f.step, win: { x0: f.win.x0 + x0 * f.step, y1: f.win.y1 - y0 * f.step, x1: f.win.x0 + (x0 + w) * f.step } };
  for (const n of ['c', 's', 'L', 'k']) g[n] = cut(f, f[n], x0, y0, w, h); return g;
}
// The key to the figure: the same stones on the values themselves. Angle is arg u; the radius runs from |u| = 1/16 to 64
function wheel(w) {
  const f = { w, h: w, step: 1, win: { x0: 0, x1: w, y1: w }, c: new Float32Array(w * w), s: new Float32Array(w * w), L: new Float32Array(w * w), k: new Int16Array(w * w) }, r = w / 2;
  for (let j = 0, i = 0; j < w; j++) for (let l = 0; l < w; l++, i++) { const x = l + .5 - r, y = r - j - .5, q = Math.hypot(x, y) || 1; f.c[i] = x / q; f.s[i] = y / q; f.L[i] = -3 + 9 * q / r; }
  return f;
}

// The bar of inks: each swatch runs over the next at a slant, and the corner shows what the two make together (R13)
function bar(canvas, w, h, list, slant = 1.7) {
  const a = new Uint8Array(w * h), n = list.length, u = w / n;
  for (let j = 0; j < h; j++) for (let l = 0; l < w; l++) {
    const k = Math.min(n - 1, l / u | 0); let b = STONE[list[k]];
    if (k && l - k * u < j * slant) b |= STONE[list[k - 1]];
    a[j * w + l] = b;
  }
  paint(canvas, a, w, h, 255);
}
