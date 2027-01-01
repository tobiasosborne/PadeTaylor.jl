// The painted field: one atlas, cut along the borders of its charts and coloured by phase and modulus.
// Traits: T3 (hard at the stencil, loose inside), T4 (bands run on across a cut), T11 (teeth and strokes), T13, T14.
// What is encoded: hue = phase of u in 12 parts of 30 degrees; tone = |u| in steps of 4; the slit between two charts is as
// wide as the error the atlas states there. Deterministic: the noise is seeded by position.
(function (root) {
  'use strict';
  const css = () => getComputedStyle(document.documentElement);
  const rgb = h => { h = h.trim().replace('#', ''); return [0, 2, 4].map(i => parseInt(h.slice(i, i + 2), 16)); };
  function inks() {
    const c = css(), g = n => rgb(c.getPropertyValue(n));
    return { paper: g('--ground'), pole: g('--pole'), hue: Array.from({ length: 12 }, (_, k) => g('--phase-' + 30 * k)) };
  }
  const mix = (a, b, t) => [0, 1, 2].map(i => a[i] + (b[i] - a[i]) * t);
  function hash(i, j) { let h = Math.imul(i, 374761393) ^ Math.imul(j, 668265263); h = Math.imul(h ^ (h >>> 13), 1274126177); return ((h ^ (h >>> 16)) >>> 0) / 4294967296; }
  function noise(x, y) {
    const i = Math.floor(x), j = Math.floor(y); let f = x - i, g = y - j; f = f * f * (3 - 2 * f); g = g * g * (3 - 2 * g);
    return (hash(i, j) * (1 - f) + hash(i + 1, j) * f) * (1 - g) + (hash(i, j + 1) * (1 - f) + hash(i + 1, j + 1) * f) * g - .5;
  }
  // The 5 tones of a hue: paper at a zero, brown-black at a pole (T14). `thin` is the colour of the text half (T1).
  // Steps of |u|: below 1/16, to 1/4, to 1, to 4, to 16, above
  function tones(ink, thin) {
    const t = [];
    for (const h of ink.hue) {
      const full = [ink.paper, mix(ink.paper, h, .3), mix(ink.paper, h, .68), h, mix(h, ink.pole, .62), ink.pole];
      t.push(thin ? [ink.paper, mix(ink.paper, h, .12), mix(ink.paper, h, .28), mix(ink.paper, h, .5), mix(mix(h, ink.pole, .35), ink.paper, .34), mix(ink.paper, ink.pole, .7)] : full);
    }
    return t;
  }
  const steps = m => m < 1 / 16 ? 0 : m < 1 / 4 ? 1 : m < 1 ? 2 : m < 4 ? 3 : m < 16 ? 4 : 5;

  // o: canvas, atlas, errors {data, size, lo, hi, box}, W, H (pixels), at(px,py) -> [x, y] (affine), unit = pixels per drawn mm,
  //    thin(px,py) -> bool, mask (Uint8Array, 1 = keep paper), slit = factor on the width of slits
  function paint(o) {
    const { atlas, W, H, unit } = o, ink = o.ink || inks(), full = tones(ink, false), thin = tones(ink, true);
    const ctx = o.canvas.getContext('2d'); o.canvas.width = W; o.canvas.height = H;
    const img = ctx.createImageData(W, H), d = img.data;
    const [x0, y0] = o.at(0, 0), [ax, ay] = o.at(1, 0), [bx, by] = o.at(0, 1);
    const ux = ax - x0, uy = ay - y0, vx = bx - x0, vy = by - y0, per = Math.hypot(ux, uy);   // plane units per pixel
    // owners, with the edge of the stencil cut by hand: only the border wavers, the value is read at the true point
    const B = 14, W2 = W + 2 * B, id = new Int32Array(W2 * (H + 2 * B));
    const wob = .5 * unit * per, f1 = 1 / (3.2 * unit);
    for (let j = 0; j < H + 2 * B; j++) for (let i = 0; i < W2; i++) {
      const px = i - B, py = j - B, x = x0 + ux * px + vx * py, y = y0 + uy * px + vy * py;
      id[j * W2 + i] = atlas.owner(x + wob * noise(px * f1, py * f1), y + wob * noise(px * f1 + 71, py * f1 + 13));
    }
    const ring = Array.from({ length: 12 }, (_, k) => [Math.cos(k * Math.PI / 6), Math.sin(k * Math.PI / 6)]);
    const E = o.errors, out = new Float64Array(4), dz = per * .5, out2 = new Float64Array(4);
    for (let j = 0, q = 0; j < H; j++) for (let i = 0; i < W; i++, q += 4) {
      let c = ink.paper, lum = 0;
      const at = (j + B) * W2 + i + B, k = id[at];
      if (k >= 0 && !(o.mask && o.mask[j * W + i])) {
        const x = x0 + ux * i + vx * j, y = y0 + uy * i + vy * j;
        // stated error, as a width; read between the points of its grid
        let e = -15;
        if (E) e = stated(E, x, y);
        const r = Math.min(B - 1, Math.max(.5, unit * slit(e) / 2 * (o.slit || 1)));
        let cut = false;
        const pale = o.thin && o.thin(i, j);
        if (!pale) for (let n = 0; n < 12 && !cut; n++) { const a = id[at + Math.round(ring[n][0] * r) + W2 * Math.round(ring[n][1] * r)]; cut = a !== k; }
        if (!cut) {
          atlas.pair(k, x, y, out); atlas.pair(k, x + dz, y, out2);
          const [pr, pi, qr, qi] = out, p2 = pr * pr + pi * pi, q2 = qr * qr + qi * qi, L = .5 * Math.log2(p2 / q2);
          let th = Math.atan2(pi * qr - pr * qi, pr * qr + pi * qi);
          // |d log u / dz| per pixel, from a second read
          const P2 = out2[0] ** 2 + out2[1] ** 2, Q2 = out2[2] ** 2 + out2[3] ** 2, L2 = .5 * Math.log2(P2 / Q2);
          let t2 = Math.atan2(out2[1] * out2[2] - out2[0] * out2[3], out2[0] * out2[2] + out2[1] * out2[3]) - th; t2 -= 2 * Math.PI * Math.round(t2 / (2 * Math.PI));
          const g = Math.hypot((L2 - L) * Math.LN2, t2) / .5;                // radians of phase per pixel
          // teeth: along a line of equal phase log|u| advances, so noise in log|u| makes a comb across the join
          const F = 2 ** Math.round(Math.log2(Math.LN2 / (g * unit * .75)));
          const reach = Math.min(.42, 1.5 * unit * g / (Math.PI / 6));
          const s = th / (Math.PI / 6) + .5, tooth = noise(L * F, Math.round(s) * 7.3 + k) + .5 * noise(L * F * 2.7, 40 + k);
          const h = ((Math.floor(s + reach * tooth) % 12) + 12) % 12;
          const m = steps(2 ** (L + .5 * noise(th * 9, k) * Math.min(1, .6 * unit * g / Math.LN2)));
          c = (pale ? thin : full)[h][m];
          // the stroke: streaks along lines of equal phase
          lum = 9 * noise(th / g / (unit * .28), L * .8 + k) + 5 * noise(i / (unit * .2), j / (unit * .2));
          if (m === 0) lum = 0;
        }
      }
      d[q] = c[0] + lum; d[q + 1] = c[1] + lum; d[q + 2] = c[2] + lum; d[q + 3] = 255;
    }
    ctx.putImageData(img, 0, 0);
  }
  function stated(E, x, y) {
    const n = E.size, c = v => Math.min(n - 1.001, Math.max(0, v)), u = c((x - E.x0) / E.w * n - .5), v = c((y - E.y0) / E.w * n - .5);
    const i = Math.floor(u), j = Math.floor(v), f = u - i, g = v - j, a = (p, q) => E.data[q * n + p];
    return E.lo + (E.hi - E.lo) / 255 * ((a(i, j) * (1 - f) + a(i + 1, j) * f) * (1 - g) + (a(i, j + 1) * (1 - f) + a(i + 1, j + 1) * f) * g);
  }
  const slit = e => .1 + .34 * Math.max(0, e + 15.5);      // mm, for a stated error 10^e: .1 to 1e-15.5, then .34 a decade

  // Paper kept round lines of text (T2): every line box, widened, with an edge that a stencil knife and a brush leave
  // A line ranged left opens the paper from its column's left edge to its own end; ranged right, from its start to the right edge.
  function keep(mask, W, H, rects, unit, pad = 1.5) {
    for (const r of rects) {
      const p = pad * unit, x0 = r.side === 'L' ? r.from : r.x, x1 = r.side === 'R' ? r.to : r.x + r.w, far = 3 * p;
      for (let j = Math.max(0, Math.floor(r.y - p)); j < Math.min(H, r.y + r.h + p); j++) {
        const f = 1 / (2.6 * unit), fray = q => p * (1.1 + 1.5 * noise(j * f, r.y + q) + .5 * noise(j * f * 3, r.y + q));
        const l = r.side === 'L' ? x0 : x0 - fray(3), e = r.side === 'R' ? x1 : x1 + fray(9);
        for (let i = Math.max(0, Math.floor(x0 - far)), b = Math.min(W, Math.ceil(x1 + far)); i < b; i++) {
          const v = p * 1.1 * noise(i / (5 * unit), r.y) + p * .45 * noise(i / (1.1 * unit), r.y);
          if (i >= l && i < e && j > r.y - p * .35 + v && j < r.y + r.h + p * .35 + v) mask[j * W + i] = 1;
        }
      }
    }
    return mask;
  }
  // The boxes of the lines of text under a node, in pixels of a canvas that covers `frame` at `k` pixels per CSS pixel
  // Its side is that of the nearest [data-side], and [data-column] is the column that side belongs to.
  function lines(node, frame, k) {
    const o = frame.getBoundingClientRect(), out = [], w = document.createTreeWalker(node, NodeFilter.SHOW_TEXT), r = document.createRange();
    const add = (b, el) => {
      const s = el.closest('[data-side]'), c = el.closest('[data-column]')?.getBoundingClientRect() ?? b;
      if (b.width > 1) out.push({ x: (b.left - o.left) * k, y: (b.top - o.top) * k, w: b.width * k, h: b.height * k, side: s?.dataset.side, from: (c.left - o.left) * k, to: (c.right - o.left) * k });
    };
    for (let n; (n = w.nextNode());) {
      if (!n.data.trim() || n.parentElement.closest('[data-keep]')) continue;
      r.selectNodeContents(n); for (const b of r.getClientRects()) add(b, n.parentElement);
    }
    for (const s of node.querySelectorAll('[data-keep]')) add(s.getBoundingClientRect(), s);
    // no colour between two lines of one passage, except past their ends
    for (const a of out) for (const b of out) if (b.y > a.y + 1 && b.y - a.y < 2.1 * a.h && b.y < a.y + a.h + .8 * a.h && a.side === b.side) { const gap = b.y - a.y - a.h; if (gap > 0 && gap < .75 * a.h) a.h += gap * .6, b.h += gap * .6, b.y -= gap * .6; }
    return out;
  }
  async function load(count) {
    const [a, e, j] = await Promise.all(['atlas.bin', 'err.bin', 'json'].map(async n => { const r = await fetch('/design/data/tritronquee.' + n); if (!r.ok) throw Error(n); return n === 'json' ? r.json() : r.arrayBuffer(); }));
    const M = j.errors.size, errors = { data: new Uint8Array(e, 0, M * M), size: M, lo: j.errors.lo, hi: j.errors.hi, x0: j.cx - j.half, y0: j.cy - j.half, w: 2 * j.half };
    return { buffer: a, atlas: readAtlas(a), errors, meta: j, poles: j.poles };
  }
  // The phase key: a closed ring in 12 parts, degrees on the rim, its meaning in the hole (T13). Returns SVG text.
  function ring(size, words, font) {
    const R = size / 2, a = R * .77, b = R * .41, P = (r, t) => [R + r * Math.cos(t), R - r * Math.sin(t)].map(v => v.toFixed(2)).join(' ');
    let s = `<svg viewBox="0 0 ${size} ${size}" width="100%" role="img" aria-label="Key: hue is the phase of u, in twelve parts of 30 degrees">`;
    for (let k = 0; k < 12; k++) {
      const t = k * Math.PI / 6, h = Math.PI / 12, ga = .012, gb = ga * a / b;
      s += `<path fill="var(--phase-${30 * k})" d="M${P(a, t - h + ga)}A${a} ${a} 0 0 0 ${P(a, t + h - ga)}L${P(b, t + h - gb)}A${b} ${b} 0 0 1 ${P(b, t - h + gb)}Z"/>`;
      if (k % (size < 30 ? 3 : 1) === 0) { const [x, y] = P(R * .9, t).split(' '); s += `<text x="${x}" y="${+y + font * .32}" font-size="${font}" text-anchor="middle">${30 * k}°</text>`; }
    }
    words.forEach((w, i) => { s += `<text x="${R}" y="${R + font * (.32 + 1.05 * (i - (words.length - 1) / 2))}" font-size="${font}" text-anchor="middle">${w}</text>`; });
    return s + '</svg>';
  }
  // The colours of the steps of |u| for one hue, as CSS
  const ramp = (k, t) => tones(inks(), t)[k].map(c => `rgb(${c.map(Math.round)})`);
  root.Field = { ring, ramp, paint, keep, lines, load, inks, tones, steps, slit, stated, noise, mix };
})(window);
