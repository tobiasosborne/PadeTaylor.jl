// The figures of architecture.html, from web/data/tritronquee.* (web/export.jl) and docs/architecture/data/ (data.jl)
window.designReady = (async () => {
  const get = (f, as) => fetch(f).then(r => { if (!r.ok) throw new Error(`${f}: ${r.status}`); return r[as](); });
  const [D, bin, big, airy] = await Promise.all([marks.load('/web/data/tritronquee'), get('data/atlas.bin', 'arrayBuffer'), get('data/atlas.json', 'json'), get('data/airy.json', 'json')]);
  const G = { atlas: readAtlas(bin), meta: big }, A = D.atlas, B = G.atlas, $ = id => document.getElementById(id), css = `<style>${sheet.css}</style>`;
  const turned = (U, x, y, s) => `<g transform="translate(${x} ${y}) matrix(0 ${U} ${U} 0 0 0)">${s}</g>`;   // −Re z is up
  const num = n => (n < 0 ? '−' : '') + Math.abs(n), lab = (x, y, s, size = 2.7, more = '') => `<text class="m" x="${x}" y="${y}" font-size="${size}" ${more}>${s}</text>`, clip = (id, x, y, w, h) => `<clipPath id="${id}"><rect x="${x}" y="${y}" width="${w}" height="${h}"/></clipPath>`;

  { // 1: the atlas on 60 × 60 as it grows. What the first N charts have read is the map, and the rest is grey
    const U = 5.25, X = 105, Y = 29.5 * U, N = 1500, F = marks.field(B, -30, 27.5, -20.2, 20.2, 2100); let p = '', q = '';
    for (let k = 0; k < N; k++) { const d = marks.disc(B.cx[k], B.cy[k], B.radius[k]); p += d; if (k > N - 110) q += d; }
    const end = 4;
    const E = 176;
    $('p1').innerHTML = css + clip('m1', 0, 0, 210, E) + `<g clip-path="url(#m1)"><rect width="210" height="${E}" fill="var(--unread)"/><clipPath id="c1"><path d="${p}"/></clipPath>${turned(U, X, Y, `<g clip-path="url(#c1)">${sheet.ground(F, { rule: .11, w: .016 }) + sheet.graticule([-30, end, -20, 20], .014) + sheet.real(F, .055) + sheet.poles(G, .13)}</g><path class="line" stroke-width=".04" d="${q}"/>`)}</g><path class="line" stroke-width=".95" d="M0 ${E}H210"/><path class="line" stroke-width=".3" d="M0 ${E + 1.5}H210"/>`
      + lab(14, 182, `${N.toLocaleString('en')} of ${big.charts.toLocaleString('en')} charts. Grey: no chart yet.`, 2.7);
  }
  { // 3: who owns what, round the first poles. The cell of a chart is where its depth is the least
    const U = 27, X = 105, Y = 6.5 * U, w = [-6.6, .4, -3.95, 3.95], F = marks.field(A, ...w, 1400), near = []; let cells = '';
    for (let k = 0; k < A.count; k++) if (A.n[k] >= 0 && A.cx[k] > w[0] - 2 && A.cx[k] < w[1] + 2 && Math.abs(A.cy[k]) < 6) near.push(k);
    const depth = (k, x, y) => Math.hypot(x - A.cx[k], y - A.cy[k]) / A.radius[k];
    for (const k of near) {
      const r = A.radius[k], n = 90, h = 2 * r / (n - 1), x0 = A.cx[k] - r, y0 = A.cy[k] - r, f = new Float32Array(n * n), by = near.filter(j => j !== k && Math.hypot(A.cx[j] - A.cx[k], A.cy[j] - A.cy[k]) < r + A.radius[j]);
      for (let j = 0, m = 0; j < n; j++) for (let i = 0; i < n; i++, m++) { const x = x0 + i * h, y = y0 + j * h, d = depth(k, x, y); let o = 1; for (const b of by) o = Math.min(o, depth(b, x, y)); f[m] = o - d; }
      cells += marks.path(marks.lines({ x0, y0, h, nx: n, ny: n }, m => f[m], 0), .003);
    }
    const one = near.filter(k => A.cx[k] > -4.9 && A.cx[k] < -2.6 && Math.abs(A.cy[k]) < 2.3).sort((a, b) => A.radius[b] - A.radius[a]), pick = [one[0], one.find(k => { const d = Math.hypot(A.cx[k] - A.cx[one[0]], A.cy[k] - A.cy[one[0]]); return d < .8 * A.radius[one[0]] && d > .4 * A.radius[one[0]]; })].filter(k => k !== undefined);
    let g = clip('c3', 0, 0, 210, 184) + `<g clip-path="url(#c3)">` + turned(U, X, Y, sheet.ground(F, { rule: .037, w: .005 }) + sheet.real(F, .016) + sheet.poles(D, .04) + `<path class="line wet" stroke-width=".015" d="${cells}"/>` + pick.map(k => `<path class="lens" style="fill-opacity:.3" d="${marks.disc(A.cx[k], A.cy[k], A.radius[k])}"/><path class="line" stroke-width=".024" stroke-dasharray=".09 .05" d="${marks.disc(A.cx[k], A.cy[k], A.radius[k])}"/><path fill="var(--ink)" d="${marks.disc(A.cx[k], A.cy[k], .035)}"/>`).join('')) + '</g>';
    pick.forEach((k, i) => { g += `<text class="n halo" stroke-width=".9" x="${X + U * A.cy[k] + 1.8}" y="${Y + U * A.cx[k] + 1.6}" font-size="5">${'ij'[i]}</text>`; });
    $('p3').innerHTML = css + g + `<path class="line" stroke-width=".95" d="M0 184H210"/><path class="line" stroke-width=".3" d="M0 185.5H210"/>` + lab(14, 190.5, 'Red discs: poles. Broken circles: the discs of two charts, i and j.');
  }
  { // 4: the lineage. A line from each chart to its parent, as thick as the number of its descendants
    const P = big.parent, n = P.length, load = new Float64Array(n).fill(1), U = 210 / 60, X = 105, Y = 30 * U, by = new Map();
    for (let k = n - 1; k >= 0; k--) if (P[k] >= 0) load[P[k]] += load[k];
    for (let k = 0; k < n; k++) if (P[k] >= 0) { const c = Math.min(8, Math.floor(Math.log2(load[k]))); by.set(c, (by.get(c) || '') + `M${B.cx[P[k]].toFixed(2)} ${B.cy[P[k]].toFixed(2)}L${B.cx[k].toFixed(2)} ${B.cy[k].toFixed(2)}`); }
    let g = ''; for (const [c, d] of [...by].sort((a, b) => a[0] - b[0])) g += `<path class="trace" stroke-linecap="round" stroke-width="${(.035 * 1.42 ** c).toFixed(3)}" d="${d}"/>`;
    let s = ''; for (let k = 0; k < n; k++) if (P[k] < 0 && B.n[k] < 0) s += marks.disc(B.cx[k], B.cy[k], .16);
    $('p4').innerHTML = css + clip('c4', 0, 0, 210, 210) + `<g clip-path="url(#c4)">${turned(U, X, Y, g + `<path fill="var(--trace)" d="${s}"/>` + `<g style="--stylus:var(--stylus-night)">${sheet.poles(G, .17)}</g>`)}</g>` + lab(14, 214.5, 'Red: the poles. Pale discs: charts from the series at infinity, which have no parent.');
    $('grown').textContent = `${n.toLocaleString('en')} charts on 60 × 60 in 5.6 s on 20 threads. ${big.rejected} more were built and not used.`;
  }
  { // 5: the sphere in section. Each tint covers the values of |u| it stands for; rays from the top take the line to the circle
    const R = 64, X = 105, Y = 96, on = u => { const a = 2 * Math.atan(Math.abs(u)); return [Math.sign(u) * Math.sin(a), Math.cos(a)]; };   // |u| = 0 at the foot, ∞ at the top
    const at = (u, r = R) => { const [s, c] = on(u); return [X + r * s, Y + r * c]; }, steps = [0, .5, 1, 2, 4, 8, 16, 1e9]; let g = '';
    for (const sg of [1, -1]) for (let i = 0; i < 7; i++) { const a = at(sg * (steps[i] || 1e-9)), b = at(sg * steps[i + 1]), c = at(sg * steps[i + 1], R - 9), d = at(sg * (steps[i] || 1e-9), R - 9), f = sg > 0 ? 0 : 1;
      g += `<path class="d${i}" d="M${a.join(' ')}A${R} ${R} 0 0 ${f} ${b.join(' ')}L${c.join(' ')}A${R - 9} ${R - 9} 0 0 ${1 - f} ${d.join(' ')}Z"/><path class="line" stroke-width=".12" d="M${b.join(' ')}L${c.join(' ')}"/>`; }
    g += `<path class="line" stroke-width=".5" d="${marks.disc(X, Y, R)}"/><path class="line" stroke-width=".2" d="${marks.disc(X, Y, R - 9)}"/>`;
    const far = u => X + R * u; let rays = '';
    for (const u of [-2, -1, -.5, .5, 1, 2]) rays += `M${X} ${Y - R}L${u > 0 ? Math.min(210, far(u)) : Math.max(0, far(u))} ${Math.abs(far(u) - X) > 105 ? Y - R + R * 105 / (R * Math.abs(u)) : Y}`;
    for (const u of [-.5, .5]) rays += `M${far(u)} ${Y}L${at(u).join(' ')}`;
    g += `<path class="line" stroke-width=".18" d="${rays}"/><path class="line" stroke-width=".95" d="M0 ${Y}H210"/>`;
    for (const u of [-2, -1, -.5, 0, .5, 1, 2]) if (Math.abs(u) < 2) g += `<path class="line" stroke-width=".4" d="M${far(u)} ${Y - 1.4}v2.8"/><text class="n" x="${far(u) + 1.4}" y="${Y + 5}" font-size="3.6">${u < 0 ? '−' : ''}${Math.abs(u) === .5 ? '½' : Math.abs(u)}</text>`;
    for (const u of [.5, 2, 4, 8]) { const p = at(u, R + 4); g += `<text class="n" x="${p[0]}" y="${p[1] + 1.2}" font-size="3.6">${u === .5 ? '½' : u}</text>`; }
    g += `<circle class="dot" cx="${X}" cy="${Y - R}" r="1.8"/><text class="n" x="${X + 4}" y="${Y - R - 2}" font-size="5">∞</text>` + lab(3, Y - 3, 'Real u, s = 1.') + lab(14, 176, 'The sphere, cut through 0 and ∞. Tints are steps of |u|. A ray from the top joins u to its point.');
    $('p5').innerHTML = css + g;
  }
  { // 6: the error stated and the true one
    const s = 86, U = s / 30, at = (x, y, part, id) => clip(id, x, y, s, s) + `<g clip-path="url(#${id})">${turned(U, x + s / 2, y + 21 * U, sheet.errors(D, part))}</g>` + sheet.frame(x, y, s, s);
    $('p6').innerHTML = css + at(14, 26, 0, 'e0') + at(110, 26, 1, 'e1') + lab(12.5, 20, 'Stated.', 3.4) + lab(108.5, 20, 'True.', 3.4) + sheet.errorKey(14, 122, 182, 8, 3.3) + lab(14, 142, 'Distance on the sphere. One step is half a decade. −Re z is up.');
  }
  { // 7: where the series serves. |Im t| = r bounds it, with t = 1.7707 z^(5/4): _read_margin in src/makers/asymptotic.jl
    const U = 4.6, X = 105, Y = 64, x0 = -Y / U, F = marks.field(B, x0, 30, -23, 23, 1500), C = 1.7706910715205146; let many = '', few = '', dots = '', m = 0;
    for (let k = 0; k < B.count; k++) { const d = marks.disc(B.cx[k], B.cy[k], B.radius[k]); if (B.n[k] < 0) { few += d; dots += marks.disc(B.cx[k], B.cy[k], .18); m++; } else many += d; }
    const nx = 300, ny = 307, h = 46 / nx, L = { x0, y0: -23, h, nx: Math.round((34 - x0) / h), ny: nx };
    const r = n => { const x = L.x0 + (n % L.nx) * h, y = -23 + Math.floor(n / L.nx) * h, a = Math.hypot(x, y), T = C * a ** 1.25, th = Math.abs(1.25 * Math.atan2(y, x)), s = Math.sqrt(a / 6), e = 1e-13 * (1 + s * s) / s - 8 * 2 ** -52;
      return (th <= Math.PI / 2 ? T : th < Math.PI ? T * Math.sin(th) : 0) - (e > 0 ? Math.min(...big.logs.map((l, i) => Math.exp((l - Math.log(e)) / big.powers[i]))) : 1e9); };
    const edge = marks.path(marks.lines(L, r, 0));
    $('p7').innerHTML = css + clip('c7', 0, 0, 210, 212) + `<g clip-path="url(#c7)">${turned(U, X, Y, sheet.ground(F, { rule: .11, w: .016 }) + sheet.real(F, .05) + sheet.poles(G, .13) + `<path class="land" d="M29.8 -30h20v60h-20Z"/><path class="line" stroke-width=".022" stroke-opacity=".55" d="${many}"/><path class="line" stroke-width=".075" d="${few}"/><path fill="var(--ink)" d="${dots}"/><path class="red" stroke-width=".14" d="${edge}"/>`)}</g><path class="land" d="M0 212H210V297H0Z"/>` + lab(14, 217, `Heavy circles: ${m} charts from the series. Thin ones: charts by continuation. Red: where the series meets the tolerance.`);
  }
  { // 8: the poles of the Airy edge as curves. E runs across, x downwards
    const X0 = 14, W = 182, top = 12, H = 138, lo = -45, x = e => X0 + W * (e + 8) / 16, y = v => top + H * v / lo; let g = '', d = '';
    for (let i = 0; i < 60; i++) d += 'M' + airy.E.map((e, k) => `${x(e).toFixed(2)} ${y(airy.x[k][i]).toFixed(2)}`).join('L');
    for (let e = -8; e <= 8; e++) g += `<path class="line" stroke-width="${e % 4 ? .09 : .16}" stroke-opacity="${e % 4 ? .32 : .5}" d="M${x(e)} ${top - 6}V${top + H}"/>`;
    for (let v = 0; v >= lo; v -= 5) g += `<path class="line" stroke-width="${v % 10 ? .09 : .16}" stroke-opacity="${v % 10 ? .32 : .5}" d="M0 ${y(v)}H210"/>` + (v % 10 ? '' : lab(3, y(v) - 1, num(v)));
    for (const e of [-8, -4, 0, 4, 8]) g += lab(x(e) + 1, top + H + 4.5, `${e ? '' : 'E = '}${num(e)}`);
    $('p8').innerHTML = css + clip('c8', 0, 0, 210, top + H) + g + `<g clip-path="url(#c8)"><path class="red" stroke-width=".36" d="${d}"/></g>` + lab(14, 160, 'Each red curve is one real pole x(E) of q″ = xq + 2q³, q ~ √(1 + eᴱ) Ai(x). Down is −x.');
    $('within').textContent = `In the atlas of page 1, charts overlap in ${big.overlaps.toLocaleString('en')} places. The largest disagreement is ${big.largest.toFixed(2)} of what the two charts state, and none is above it.`;
  }
  { // 9: disagreement of overlapping charts against what they state, as a trace
    const b = big.bins.slice(0, 50), m = Math.max(...b), n = b.reduce((a, c) => a + c, 0), v = []; b.forEach(c => { for (let i = 0; i < 20; i++) v.push(c / m); });
    $('p9').innerHTML = css + sheet.trace(v, 14, 62, 182, 44, { beat: 1e9, t: .5 }) + `<path class="trace" stroke-width=".25" d="M14 62H196${[0, .1, .2, .3, .4, .5].map(q => `M${14 + 364 * q} 62v2`).join('')}"/>` + [0, .1, .2, .3, .4, .5].map(q => `<text class="n" x="${14 + 364 * q}" y="68" font-size="3.3" text-anchor="${q === 0 ? 'start' : q === .5 ? 'end' : 'middle'}">${q}</text>`).join('') + lab(70, 24, `${n.toLocaleString('en')} overlaps, by disagreement over stated error.`) + lab(70, 29, 'Beyond 1 a stated error would be too small.');
  }
  await Promise.all([...document.fonts].map(f => f.load()));
})();
