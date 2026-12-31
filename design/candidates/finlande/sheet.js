// Assembles the marks into SVG groups. Colours come only from the classes that tokens.css feeds.
(function (root) {
  'use strict';
  const M = root.marks, PART = 0.01;   // land: u is −√(z/6) to 1 part in 100
  const css = `.d0{fill:var(--depth-0)}.d1{fill:var(--depth-1)}.d2{fill:var(--depth-2)}.d3{fill:var(--depth-3)}.d4{fill:var(--depth-4)}.d5{fill:var(--depth-5)}.d6{fill:var(--depth-6)}
  .land{fill:var(--ground)}.red{stroke:var(--stylus);fill:none;stroke-linecap:round;stroke-linejoin:round}.dot{fill:var(--stylus)}.line{stroke:var(--ink);fill:none}.r2{stroke:var(--depth-3)}.r3{stroke:var(--depth-4)}.r4{stroke:var(--depth-5)}.r5{stroke:var(--depth-6)}.ruled{fill:none}`;
  const evenodd = (cls, d) => `<path class="${cls}" fill-rule="evenodd" d="${d}"/>`;
  // The sea in steps, its ruled tint, its contours and coast, the land. w is a line weight in units of z.
  function ground(F, { rule = 0.075, w = 0.012, land = true } = {}) {
    let g = `<path class="d0" d="M${F.x0} ${F.y0}h${(F.nx - 1) * F.h}v${(F.ny - 1) * F.h}h${-(F.nx - 1) * F.h}Z"/>`;
    M.STEPS.forEach((u, i) => { g += evenodd('d' + (i + 1), M.deeper(F, u)); });
    if (rule) [2, 3, 4, 5].forEach(i => { g += `<path class="ruled r${i}" stroke-width="${rule * (0.1 + 0.05 * i)}" d="${M.ruled(F, M.STEPS[i - 1], rule, land ? PART : 0)}"/>`; });
    M.STEPS.forEach(u => { g += `<path class="line" stroke-width="${w}" stroke-opacity=".7" d="${M.contour(F, u)}"/>`; });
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
    return { rims, dots, list, svg: `<path class="line" stroke-width="${w}" d="${rims}"/><path fill="var(--ink)" d="${dots}"/>` };
  }
  root.sheet = { charts, css, PART, ground, real, poles, section, sea };
})(globalThis);
