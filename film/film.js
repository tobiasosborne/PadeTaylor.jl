// The film of film/SCRIPT.md. window.seek(t) draws the picture at t seconds, from t alone.
//
// Every picture is read from atlases that the package computed (film/data.jl, web/export_surface.jl), with the reader of the
// web viewer (web/atlas.js) and the shader of the design package (design/package/shaders/sea.js). The times come from film/cues.json.
//   ?ss=2   samples per pixel along each side for the surfaces     ?only=18   load only what the shot at 18 s needs
(async function () {
  'use strict';
  const W = 1080, H = 1920, query = new URLSearchParams(location.search), SS = +(query.get('ss') || 1);
  const $ = id => document.getElementById(id), clamp = (x, a, b) => Math.max(a, Math.min(b, x)), TAU = 2 * Math.PI;
  const json = f => fetch(f).then(r => r.json()), bytes = f => fetch(f).then(r => r.arrayBuffer());
  const css = name => getComputedStyle(document.documentElement).getPropertyValue('--' + name).trim();
  const rgb = name => [1, 3, 5].map(i => parseInt(css(name).slice(i, i + 2), 16) / 255);
  const svg = s => { $('svg').innerHTML = s; }, over = $('over').getContext('2d');
  const OS = Math.max(SS, 2); $('over').width = OS * W; $('over').height = OS * H;
  const cues = await json('cues.json'), T = cues.cuts, memo = {};
  const once = (key, make) => key in memo ? memo[key] : (memo[key] = make());

  // ---- WebGL
  const canvas = $('gl'); canvas.width = W * SS; canvas.height = H * SS;
  const gl = canvas.getContext('webgl2', { antialias: true, preserveDrawingBuffer: true }); gl.getExtension('EXT_color_buffer_float');
  function program(vs, fs) {
    const p = gl.createProgram();
    for (const [type, src] of [[gl.VERTEX_SHADER, vs], [gl.FRAGMENT_SHADER, fs]]) {
      const s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s);
      if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s)); gl.attachShader(p, s);
    }
    gl.linkProgram(p); if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
    const u = {}; for (let i = 0; i < gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS); i++) { const n = gl.getActiveUniform(p, i).name; u[n] = gl.getUniformLocation(p, n); }
    return { p, u };
  }
  const swap = (s, pairs) => pairs.reduce((a, [from, to]) => { if (!a.includes(from)) throw new Error('sea.js has changed: ' + from); return a.replace(from, to); }, s);
  const HEAD = `#version 300 es
precision highp float; precision highp int; precision highp sampler2D;
uniform sampler2D uData; uniform ivec2 uN; uniform vec2 uL; uniform float uRelief, uLnS;
float hmap(float l) { return atan(exp(l - uLnS)) * 0.6366197724; }`;
  const texture = (unit, N, M, data) => {
    gl.activeTexture(gl.TEXTURE0 + unit); gl.bindTexture(gl.TEXTURE_2D, once('texture' + unit, () => gl.createTexture()));
    for (const k of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, k, gl.NEAREST);
    for (const k of [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T]) gl.texParameteri(gl.TEXTURE_2D, k, gl.CLAMP_TO_EDGE);
    if (data) gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA32F, N, M, 0, gl.RGBA, gl.FLOAT, data);
  };
  // No decal and no error maps: a black, transparent pixel
  texture(3, 1, 1, new Float32Array(4)); texture(1, 1, 1, new Float32Array(4));
  // The inks of the day, and what no chart has reached is the ground of the film
  function common(pg, o) {
    const u = pg.u; gl.useProgram(pg.p); sea.inks(gl, u); if (u.uUnread) gl.uniform3fv(u.uUnread, rgb('soot'));
    const set = { uMode: 1, uUp: 1, uUnit: 1, uColor: 0, uContours: 1, uCells: 0, uFiner: 1, uGrid: 1, uFan: 0, uLand: 0, uLnS: 0, uRelief: 0, uK: 1, uBase: 0, uBare: 0, ...o };
    for (const [k, v] of Object.entries(set)) { if (u[k] === undefined) continue; Array.isArray(v) ? gl['uniform' + v.length + 'f'](u[k], ...v) : ['uUp', 'uColor', 'uLand', 'uBare'].includes(k) ? gl.uniform1i(u[k], v) : gl.uniform1f(u[k], v); }
    if (u.uData) gl.uniform1i(u.uData, 0); if (u.uErr) gl.uniform1i(u.uErr, 1); if (u.uDecal) gl.uniform1i(u.uDecal, 3); if (u.uTree) gl.uniform1i(u.uTree, 5);
    return u;
  }
  const clear = name => { gl.viewport(0, 0, canvas.width, canvas.height); gl.clearColor(...rgb(name), 1); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT); gl.enable(gl.DEPTH_TEST); };
  // log|u|, the phase and the chart from a pair P : Q
  const pair = new Float64Array(4);
  function put(tex, a, k) {
    if (k < 0) { tex[a] = -60; tex[a + 1] = 1; tex[a + 2] = 0; tex[a + 3] = -1; return; }
    const pr = pair[0], pi = pair[1], qr = pair[2], qi = pair[3], c = pr * qr + pi * qi, s = pi * qr - pr * qi, h = Math.sqrt(c * c + s * s) || 1;
    tex[a] = clamp(.5 * Math.log((pr * pr + pi * pi) / (qr * qr + qi * qi)), -60, 60); tex[a + 1] = c / h; tex[a + 2] = s / h; tex[a + 3] = k % 65536;
  }

  // ---- the plane seen from above. A view says where z lies: z = at + e (dx + i dy) upp, (dx, dy) in pixels from (x, y), dy upwards.
  const LEFT = [-1, 0], UP = [0, 1];     // e: −Re z to the right, or −Re z up (R6)
  const place = (v, x, y) => { const dx = (x - v.x) * v.upp, dy = (v.y - y) * v.upp, [c, s] = v.e; return [v.at[0] + c * dx - s * dy, v.at[1] + c * dy + s * dx]; };
  const onto = (v, x, y) => { const a = (x - v.at[0]) / v.upp, b = (y - v.at[1]) / v.upp, [c, s] = v.e; return [v.x + c * a + s * b, v.y - (c * b - s * a)]; };
  // The surface shader without a surface: the reads are those of the pixels themselves
  const FLAT_IN = `in vec3 vPos, vNrm; in vec2 vCS; in float vLog; out vec4 frag;`;
  const flat = (head, more = []) => program(`#version 300 es
void main() { gl_Position = vec4(float(gl_VertexID & 1) * 4.0 - 1.0, float(gl_VertexID >> 1) * 4.0 - 1.0, 0.0, 1.0); }`, swap(sea.surface(head).fs, [
    [FLAT_IN, `uniform vec4 uTurn; uniform vec2 uFrom; vec3 vPos, vNrm; vec2 vCS; float vLog; out vec4 frag;`],
    ['void main() {', `void main() { vec4 d0 = texelFetch(uData, ivec2(gl_FragCoord.xy), 0); vLog = d0.x; vCS = d0.yz; vNrm = vec3(0.0, 0.0, 1.0);
  vec2 px = gl_FragCoord.xy; vPos = vec3(uFrom + vec2(uTurn.x * px.x - uTurn.y * px.y, uTurn.y * px.x + uTurn.x * px.y), 0.0);`],
    ['float o = own(q);', 'float o = d0.w;'], ['cover(abs(f) / wf, 1.8)', 'cover(abs(f) / wf, 1.8) * step(wf, 4.0)'],   // no coast where one chart of the series meets the next
    ...more]));
  const plane = () => once('plane program', () => flat(HEAD));
  function field(v, read) {
    const N = canvas.width, M = canvas.height, tex = once('pixels', () => new Float32Array(4 * N * M)), h = 1 / SS;
    for (let j = 0, a = 0; j < M; j++) for (let i = 0; i < N; i++, a += 4) { const z = place(v, (i + .5) * h, H - (j + .5) * h); put(tex, a, read(z[0], z[1], pair)); }
    texture(0, N, M, tex);
  }
  function map(v, read, o = {}) {
    field(v, read); paint(plane(), v, { uLand: 1, ...o });
  }
  function paint(pg, v, o) {
    // positions are in hundredths of the width of the frame, so that the ruled tint has one pitch on the screen
    const K = 1 / (v.upp * 90), z = place(v, 0, H), q = v.upp * K / SS; let grid = 1; while (grid / v.upp < 44) grid *= grid.toString()[0] === '2' ? 2.5 : 2;
    const u = common(pg, { uK: K, uCentre: v.at, uFrom: [(z[0] - v.at[0]) * K, (z[1] - v.at[1]) * K], uTurn: [v.e[0] * q, v.e[1] * q, 0, 0], uL: [1e4, 1e4], uGrid: grid, ...o });
    gl.uniform2i(u.uN, canvas.width, canvas.height); gl.disable(gl.DEPTH_TEST); gl.drawArrays(gl.TRIANGLES, 0, 3); gl.enable(gl.DEPTH_TEST);
  }

  // ---- three dimensions
  const sub = (a, b) => a.map((x, i) => x - b[i]), dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
  const unit = a => { const r = Math.hypot(...a); return a.map(x => x / r); };
  function look(eye, to, fov, [sx, sy] = [0, 0], up = [0, 0, 1]) {
    const f = unit(sub(to, eye)), r = unit(cross(f, up)), u = cross(r, f), t = 1 / Math.tan(fov * Math.PI / 360), near = .2, far = 400;
    const V = [r[0], u[0], -f[0], 0, r[1], u[1], -f[1], 0, r[2], u[2], -f[2], 0, -dot(r, eye), -dot(u, eye), dot(f, eye), 1];
    const P = [t * H / W, 0, 0, 0, 0, t, 0, 0, 0, 0, (far + near) / (near - far), -1, 0, 0, 2 * far * near / (near - far), 0], out = new Float32Array(16);
    for (let c = 0; c < 4; c++) for (let k = 0; k < 4; k++) { let s = 0; for (let m = 0; m < 4; m++) s += P[4 * m + k] * V[4 * c + m]; out[4 * c + k] = s; }
    for (let c = 0; c < 4; c++) { out[4 * c] += sx * out[4 * c + 3]; out[4 * c + 1] += sy * out[4 * c + 3]; }
    return out;
  }
  const seen = (vp, [x, y, z]) => { const w = vp[3] * x + vp[7] * y + vp[11] * z + vp[15]; return [(.5 + .5 * (vp[0] * x + vp[4] * y + vp[8] * z + vp[12]) / w) * W, (.5 - .5 * (vp[1] * x + vp[5] * y + vp[9] * z + vp[13]) / w) * H, w]; };
  const grids = (N, M) => once('grid ' + N + '×' + M, () => {
    const idx = new Uint32Array(6 * (N - 1) * (M - 1)); let t = 0;
    for (let j = 0; j < M - 1; j++) for (let i = 0; i < N - 1; i++) { const a = j * N + i; idx[t++] = a; idx[t++] = a + 1; idx[t++] = a + N + 1; idx[t++] = a; idx[t++] = a + N + 1; idx[t++] = a + N; }
    const array = gl.createVertexArray(), buffer = gl.createBuffer(); gl.bindVertexArray(array); gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, buffer); gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, idx, gl.STATIC_DRAW); gl.bindVertexArray(null);
    return { array, count: idx.length };
  });
  // Reads on a grid over a window of the plane of an atlas, kept for the length of a shot
  let held = null;
  function hold(key, N, M, x0, x1, y0, y1, read, past = 0) {
    if (held === key) return; held = key;
    const tex = new Float32Array(4 * N * M);
    for (let j = 0, a = 0; j < M; j++) for (let i = 0; i < N; i++, a += 4) put(tex, a, read(x0 + (x1 - x0) * i / (N - 1), y0 + (y1 - y0) * j / (M - 1), pair));
    // `past`: so many cells beyond the end of the surface take the value of a neighbour, and the shader cuts the surface between them
    for (let n = 0; n < past; n++) {
      const edge = [];
      for (let j = 1; j < M - 1; j++) for (let i = 1; i < N - 1; i++) { const a = j * N + i; if (tex[4 * a + 3] >= 0) continue; for (const b of [a - 1, a + 1, a - N, a + N, a - N - 1, a - N + 1, a + N - 1, a + N + 1]) if (tex[4 * b + 3] >= 0) { edge.push(a, b); break; } }
      for (let k = 0; k < edge.length; k += 2) tex.copyWithin(4 * edge[k], 4 * edge[k + 1], 4 * edge[k + 1] + 4);
    }
    texture(0, N, M, tex);
  }

  // ---- the data, each loaded when a shot asks for it
  const load = {
    solver: () => json('data/solver.json'), taylor: () => json('data/taylor.json'),
    chart: async () => readAtlas(null, { numbers: new Float32Array(await bytes('data/chart.bin')), head: 10 }),
    plane: async () => growing(new Float32Array(await bytes('data/plane.bin'))),
    poles: async () => new Float32Array(await bytes('data/poles.bin')), strip: () => surface('../web/data/piii_turns'), klein: () => surface('../web/data/pvi_klein'), sheets: () => surface('../web/data/pvi_sheets')
  };
  async function surface(base) { const meta = await json(base + '.json'); return Object.assign(readSurface(await bytes(base + '.atlas.bin'), meta), { meta }); }
  const data = {};
  // The atlas of 669,432 charts, which can be read as it was after any number of them: the owner of a point is the disc of least depth
  // among the first `upto`. Small discs lie in a fine grid of cells, and the few large ones of the series in a coarse one.
  function growing(f) {
    const A = readAtlas(null, { numbers: f, head: 10, cells: 1 }), { count, cx, cy, radius } = A, inverse = new Float64Array(count); for (let k = 0; k < count; k++) inverse[k] = 1 / radius[k];
    const layer = (B, G, keep) => {
      const w = G / (2 * B), cell = v => clamp(Math.floor((v + B) * w), 0, G - 1), first = new Int32Array(G * G + 1);
      const each = f => { for (let k = 0; k < count; k++) { if (!keep(radius[k])) continue; const r = radius[k], i0 = cell(cx[k] - r), i1 = cell(cx[k] + r), j0 = cell(cy[k] - r), j1 = cell(cy[k] + r);
        for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) { const x = Math.max(Math.abs(cx[k] + B - (i + .5) / w) - .5 / w, 0), y = Math.max(Math.abs(cy[k] + B - (j + .5) / w) - .5 / w, 0); if (x * x + y * y <= r * r) f(j * G + i, k); } } };
      each(c => { first[c + 1]++; }); for (let c = 0; c < G * G; c++) first[c + 1] += first[c];
      const list = new Int32Array(first[G * G]), at = first.slice(0, G * G); each((c, k) => { list[at[c]++] = k; });
      return (x, y) => { const c = cell(y) * G + cell(x); return [list, first[c], first[c + 1]]; };
    };
    const small = layer(330, 900, r => r < 8), large = layer(600, 64, r => r >= 8), two = [small, large];
    A.upto = count;
    A.owner = (x, y) => { let best = 1, id = -1;
      for (const find of two) { const [list, from, to] = find(x, y); for (let i = from; i < to; i++) { const k = list[i]; if (k >= A.upto) break; const a = (x - cx[k]) * inverse[k], b = (y - cy[k]) * inverse[k], d = a * a + b * b; if (d < best) { best = d; id = k; } } }
      return id; };
    A.read = (x, y, out) => { const k = A.owner(x, y); if (k >= 0) A.pair(k, x, y, out); return k; };
    return A;
  }

  // ---- the shots
  const PX = 690, PY = 1000, S = 150;                 // the pole on the screen, and pixels to a unit, from 0 to 10 s and at the end
  const polepoint = () => `<circle cx="${PX}" cy="${PY}" r="13" fill="var(--stylus-night)"/>`;
  const axis = v => [PX - (v - data.solver.pole) * S, PY];
  const tall = u => PY - 75 * u;
  const same = () => ({ x: PX, y: PY, at: [data.solver.pole, 0], e: LEFT, upp: 1 / S });
  // 0 – 4: the solver. A new piece of the line for each step it accepts, by the cubic through the values and slopes it computed
  function solver(t) {
    clear('soot'); const run = data.solver.runs.find(r => r.start === 1.5 && r.rtol === 1e-5), n = cues.solver_steps.filter(s => s <= t + 1e-6).length;
    let line = '', dots = '', ticks = '';
    for (let k = 0; k < n; k++) {
      const [x, u, p] = run.steps[k], X = axis(x)[0], Y = tall(u);
      if (k === 0) line = `M${X} ${Y}`; else { const [a, b, c] = run.steps[k - 1], A = axis(a)[0], h = (X - A) / 3; if (tall(b) > -400) line += `C${A + h} ${tall(b) - 75 * c / S * h} ${X - h} ${Math.max(Y + 75 * p / S * h, -4000)} ${X} ${Math.max(Y, -4000)}`; }
      if (Y > -20) dots += `<circle cx="${X}" cy="${Y}" r="9"/>`; ticks += `M${X.toFixed(2)} ${PY + 44}v34`;
    }
    svg(`<path d="${ticks}" stroke="var(--trace)" stroke-width="2.5" fill="none"/><path d="${line}" stroke="var(--trace)" stroke-width="5" fill="none" stroke-linejoin="round"/><g fill="var(--trace)">${dots}</g>` + polepoint());
  }
  // 4 – 6: the Taylor polynomials at 0. Where the polynomial of order n is within 1/100 of the solution, relative to it, as a curve
  const ring = k => once('ring' + k, () => {
    const c = data.taylor.jet, n = 3 * (k + 1), N = 300, h = 3.4 * 2 / N, l = new Float32Array(N * N), F = { x0: -3.4, y0: -3.4, h, nx: N, ny: N };
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
      const x = -3.4 + i * h, y = -3.4 + j * h; data.chart.pair(0, x, y, pair); let a = c[n], b = 0;
      for (let m = n - 1; m >= 0; m--) { const q = a * x - b * y + c[m]; b = a * y + b * x; a = q; }
      l[j * N + i] = Math.hypot(x, y) < 3.35 ? Math.max(-12, Math.log10(Math.hypot(a * pair[2] - b * pair[3] - pair[0], a * pair[3] + b * pair[2] - pair[1]) / Math.hypot(pair[0], pair[1]) + 1e-12)) : 0;
    }
    return marks.path(marks.lines(F, n => -l[n], 2, { pad: -9 }), .004);
  });
  function taylor(t) {
    clear('soot'); const n = cues.taylor_rings.filter(s => s <= t + 1e-6).length, v = same(), [X, Y] = onto(v, 0, 0); let d = '';
    for (let k = 0; k < n; k++) d += ring(k);
    svg(`<path transform="translate(${X} ${Y}) scale(${-S} ${S})" d="${d}" fill="none" stroke="var(--trace)" stroke-width="2.6" vector-effect="non-scaling-stroke"/><circle cx="${X}" cy="${Y}" r="7" fill="var(--trace)"/>` + polepoint());
  }
  // 6 – 10: the chart of the same jet, printed plate by plate
  function chart(t) {
    clear('soot'); const v = same(), A = data.chart, [X, Y] = onto(v, A.cx[0], A.cy[0]), n = cues.chart_plates.filter(s => s <= t + 1e-6).length, R = A.radius[0] / v.upp;
    const pg = once('plates', () => flat(HEAD, [['vec3 tint(float l, float w) {', 'uniform float uPlates; vec3 tint(float l, float w) {'], ['for (int i = 0; i < 6; i++) c = mix', 'for (int i = 0; i < 6; i++) if (float(i) < uPlates) c = mix'],
      ['uniform sampler2D uErr, uDecal;', 'uniform sampler2D uErr, uDecal; uniform float uReds;'], ['if (!sea) clear = 0.0;', 'clear *= uReds;']]));
    field(v, A.read); paint(pg, v, { uPlates: n - 1, uContours: n > 6 ? 1 : 0, uReds: n > 7 ? 1 : 0, uFan: n > 7 ? 1 : 0, uGrid: 1 });
    svg(`<circle cx="${X}" cy="${Y}" r="${R}" fill="none" stroke="var(--trace)" stroke-width="5"/><circle cx="${X}" cy="${Y}" r="8" fill="var(--ink)"/>` + polepoint());
  }
  // 10 – 30: the atlas, chart by chart, then its poles
  const U0 = 1 / 62, U1 = .264, TIP = 1130, LONG = T[6] - T[5];          // the scales at both ends, where 0 lies at the end, the time between
  const FIX = (x => [480 + x / U0, x])((TIP - 480) / (1 / U0 - 1 / U1)), part = t => clamp((t - T[5]) / LONG, 0, 1);   // the point that stands still while the camera goes back
  const back = t => ({ x: W / 2, y: FIX[0], at: [FIX[1], 0], e: UP, upp: U0 * (U1 / U0) ** part(t) });
  const charted = t => t < T[5] ? cues.first_charts.filter(s => s <= t + 1e-6).length : Math.round(12 * (cues.flood.charts_to / 12) ** part(t));
  function atlas(t) {
    clear('soot'); const A = data.plane, v = back(t); A.upto = charted(t);
    // From 26 s the camera goes down from the field into the land, at a constant speed
    if (t >= T[7]) v.y -= (TIP - 210) * (t - T[7]) / (T[8] - T[7]);
    map(v, A.read);
    if (t >= T[6]) {                                 // the last plate: every pole
      const P = data.poles, r = 1.3, n = 2 * Math.round(P.length / 2 * clamp((t - T[6]) / (cues.poles.to - cues.poles.from), 0, 1)); over.fillStyle = css('stylus'); over.beginPath();
      for (let k = 0; k < n; k += 2) { const [x, y] = onto(v, P[k], P[k + 1]); if (x > -3 && x < W + 3 && y > -3) { over.moveTo(x + r, y); over.arc(x, y, r, 0, TAU); } }
      over.fill(); return;
    }
    // the rims (R35), as long as a chart is wide enough to be one
    over.strokeStyle = over.fillStyle = css('ink');
    for (let k = 0; k < A.upto; k++) {
      const r = A.radius[k] / v.upp; if (r < 9 || r > 3000) continue;
      const [x, y] = onto(v, A.cx[k], A.cy[k]); if (x < -r || x > W + r || y < -r || y > H + r) continue;
      over.lineWidth = clamp(r / 26, .25, 3.2); over.beginPath(); over.arc(x, y, r, 0, TAU); over.stroke();
      if (r > 26) { over.beginPath(); over.arc(x, y, clamp(r / 22, 1.5, 7), 0, TAU); over.fill(); }
    }
  }
  // 30 – 36: over the field, in relief
  const FLY = { x0: -185, x1: -75, y: 62 };
  // R34: a pole is a red disc, here the top of its peak
  const CAP = ['if (o < 0.0) col = uUnread;', 'col = mix(col, uRed, clamp((vLog - 4.3) / wl + 0.5, 0.0, 1.0)); if (o < 0.0) col = uUnread;'];
  function flight(t) {
    clear('ground'); const A = data.plane; A.upto = A.count; const q = SS > 1 ? 24 : 10, N = Math.round((FLY.x1 - FLY.x0) * q) + 1, M = Math.round(2 * FLY.y * q) + 1, mid = (FLY.x0 + FLY.x1) / 2;
    hold('flight', N, M, FLY.x0, FLY.x1, -FLY.y, FLY.y, A.read);
    // The rows of poles set the speed: one pole of the real axis leaves the frame at its lower edge on every semiquaver, six a second.
    const row = once('rows', () => { const P = data.poles, a = []; for (let i = 0; i < P.length; i += 2) if (Math.abs(P[i + 1]) < 1e-3 && P[i] < -83) a.push(P[i]); return a.sort((p, q) => q - p); });
    const s = (t - T[8]) / 6, n = 6 * (t - T[8]), k = Math.floor(n + 1e-6), h = 7.6 - 3.4 * s, a = .42 * (s - .5), y = 9 * s - 4, edge = h / Math.tan(Math.atan(h / 12) + 31 * Math.PI / 180);
    const x = row[k] + (n - k) * (row[k + 1] - row[k]) + edge * Math.cos(a), vp = look([x - mid, y, h], [x - 12 * Math.cos(a) - mid, y + 12 * Math.sin(a), 0], 62);
    const g = grids(N, M), u = common(once('relief', () => { const b = sea.surface(HEAD); return program(b.vs, swap(b.fs, [CAP])); }), { uRelief: 2.6, uLnS: Math.log(4), uUnit: 2, uK: 1, uCentre: [mid, 0], uL: [(FLY.x1 - FLY.x0) / 2, FLY.y], uFan: 1 });
    gl.uniform2i(u.uN, N, M); gl.uniformMatrix4fv(u.uVP, false, vp); gl.bindVertexArray(g.array); gl.drawElements(gl.TRIANGLES, g.count, gl.UNSIGNED_INT, 0); gl.bindVertexArray(null);
  }
  // 36 – 42: log z rolled up into a stair about the branch point. One turn is one storey.
  const STOREY = 3.4, reach = x => 4.2 * Math.exp(.52 * (x - 2.5));
  function stair(t) {
    clear('soot'); const A = data.strip, n = A.meta.turns, x0 = A.meta.x0, x1 = A.meta.x1, N = SS > 1 ? 420 : 210, M = SS > 1 ? 3601 : 1801, Y = Math.PI * n, cx = (x0 + x1) / 2;
    hold('stair', N, M, x0, x1, -Y, Y, A.read);
    const s = (t - T[9]) / 6, rows = Math.max(1, Math.round((M - 1) * s)), pg = once('stair', () => {
      const b = sea.surface(HEAD + riemann.head.strip);
      return program(swap(b.vs, [['gl_Position = uVP * vec4(vPos, 1.0);', `float R = ${4.2} * exp(.52 * (at.x + uCentre.x - 2.5)), a = at.y + uCentre.y, z = ${STOREY / TAU} * a + vPos.z * R / 4.2; gl_Position = uVP * vec4(R * cos(a), R * sin(a), z, 1.0);`]]), b.fs);
    });
    const az = -.9 + 1.5 * s, top = STOREY * n * (s - .5), dist = 15, eye = [dist * Math.cos(az), dist * Math.sin(az), 9.5 + top * .55], vp = look(eye, [0, 0, top * .55 - .4], 50);
    const g = grids(N, M), u = common(pg, { uRelief: 1.5, uLnS: 0, uUnit: 1, uK: 1, uCentre: [cx, 0], uL: [(x1 - x0) / 2, Y] });
    gl.uniform2i(u.uN, N, M); gl.uniformMatrix4fv(u.uVP, false, vp); gl.bindVertexArray(g.array); gl.drawElements(gl.TRIANGLES, 6 * (N - 1) * rows, gl.UNSIGNED_INT, 0); gl.bindVertexArray(null);
  }
  // 42 – 46: seven branches over one plane
  function branches(t) {
    clear('soot'); const A = data.klein, L = 7.2, rim = 1.8, K = .8 * L / rim, n = cues.branches.filter(s => s <= t + 1e-6).length, relief = 10, range = [-3, 4, .8];
    const pile = once('pile', () => riemann.stackGrid(A, A.sheets.length, rim, K)), PRE = '#version 300 es\nprecision highp float; precision highp int;\n';
    const pg = once('stack', () => program(PRE + riemann.stack.vs, PRE + riemann.stack.fs));
    const buf = once('pile buffer', () => { const a = gl.createVertexArray(), b = gl.createBuffer(), c = gl.createBuffer(); gl.bindVertexArray(a); gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, pile.v, gl.STATIC_DRAW); gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, c); gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, pile.index, gl.STATIC_DRAW); gl.enableVertexAttribArray(0); gl.enableVertexAttribArray(1); gl.bindVertexArray(null); return { a, b }; });
    const az = .5 + .6 * (t - T[10]), el = .5, d = 37, vp = look([d * Math.cos(el) * Math.cos(az), d * Math.cos(el) * Math.sin(az), .46 * relief + d * Math.sin(el)], [0, 0, .46 * relief], 34);
    const u = common(pg, { uRelief: relief, uK: K, uCentre: [.5, 0], uRange: range, uStep: .25, uLines: 1 }); gl.uniform1i(u.uNight, 0);
    gl.uniformMatrix4fv(u.uVP, false, vp); gl.bindVertexArray(buf.a); gl.bindBuffer(gl.ARRAY_BUFFER, buf.b);
    for (let b = 0; b < n; b++) { const at = 32 * pile.size * b; gl.vertexAttribPointer(0, 4, gl.FLOAT, false, 32, at); gl.vertexAttribPointer(1, 4, gl.FLOAT, false, 32, at + 16); gl.drawElements(gl.TRIANGLES, pile.index.length, gl.UNSIGNED_INT, 0); }
    gl.bindVertexArray(null);
  }
  // 46 – 56: the disc. uMove carries the disc of the screen to that of τ.
  const mul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]], inv = a => { const d = a[0] * a[0] + a[1] * a[1]; return [a[0] / d, -a[1] / d]; };
  // τ → τ + s in the coordinate w = (τ − i)/(τ + i), after a turn by the angle r: w → (a w + b)/(b* w + a*)
  const carry = (s, r) => { const c = [Math.cos(r / 2), Math.sin(r / 2)], a = mul([1, -s / 2], c), b = mul([0, s / 2], [c[0], -c[1]]); return [...a, ...b]; };
  const TILES = () => HEAD + riemann.head.disc.replace('vec4 host(vec2 w) { return walk(w, true); }', `uniform vec4 uMove;
vec2 moved(vec2 w) { vec2 n = vec2(uMove.x * w.x - uMove.y * w.y + uMove.z, uMove.x * w.y + uMove.y * w.x + uMove.w), d = vec2(uMove.z * w.x + uMove.w * w.y + uMove.x, uMove.z * w.y - uMove.w * w.x - uMove.y); return vec2(dot(n, d), n.y * d.x - n.x * d.y) / dot(d, d); }
vec4 host(vec2 w) { return dot(w, w) < 1.0 ? walk(moved(w), true) : vec4(-1.0, 1.0, 1.0, 1.0); }`);
  // Where no sheet was computed the sides of the tiles go on as hairlines (R55)
  const BARE = ['if (own4.x < 0.0) discard;', `vec2 wv = uCentre + vPos.xy / uK; float far = length(wv), wr = length(vec2(dFdx(far), dFdy(far)));
  if (own4.x < 0.0 || o < 0.0) { if (far > 1.0 + 2.0 * wr) discard; vec4 b = walk(moved(wv * min(1.0, 0.9999 / far)), false); float ws = max(length(vec2(dFdx(b.y), dFdy(b.y))), 1e-7);
    frag = vec4(mix(uUnread, uPale, max(0.42 * cover(abs(b.y) / ws, 1.4) * smoothstep(0.45, 0.12, ws) * step(far, 1.0), cover(abs(1.0 - far) / wr, 3.0))), 1.0); return; }`];
  function disc(t) {
    clear('soot'); const A = data.sheets, words = A.meta.words, g = cues.generations.filter(s => s <= t + 1e-6).length - 1, most = g >= 4 ? 99 : g;
    const m = carry(t < cues.rise ? 1.5 * Math.max(t - cues.generations[4], 0) : -5.5 + 1.5 * (t - cues.rise), .16 * (t - T[11])), [ar, ai, br, bi] = m;
    const read = (x, y, out) => { if (x * x + y * y >= 1) return -1; const p = mul([ar, ai], [x, y]), q = mul([br, -bi], [x, y]), w = mul([p[0] + br, p[1] + bi], inv([q[0] + ar, q[1] - ai])), k = A.read(w[0], w[1], out); return k >= 0 && words[A.sheet].length > most ? -1 : k; };
    const tree = new Int32Array(A.next); words.forEach((w, k) => { if (w.length >= most) tree.fill(-1, 4 * k, 4 * k + 4); });
    gl.activeTexture(gl.TEXTURE5); gl.bindTexture(gl.TEXTURE_2D, once('tree', () => gl.createTexture())); for (const k of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, k, gl.NEAREST);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA32I, words.length, 1, 0, gl.RGBA_INTEGER, gl.INT, tree);
    if (t < cues.rise) { const v = { x: W / 2, y: 980, at: [0, 0], e: [1, 0], upp: 1 / 520 }; field(v, read); paint(once('disc', () => flat(TILES(), [BARE])), v, { uMove: m, uCusp: A.meta.height }); return; }
    // the same disc in relief
    const N = SS > 1 ? 1201 : 701, L = 6, s = t - cues.rise, az = -1.57 + .12 * s, el = .78, d = 19.5 * .64 ** (s / 6), g3 = grids(N, N); held = null;
    hold('disc ' + t, N, N, -1, 1, -1, 1, read, 3);
    const vp = look([d * Math.cos(el) * Math.cos(az), d * Math.cos(el) * Math.sin(az), d * Math.sin(el)], [0, 0, 0], 50, [0, .02]);
    // the bare disc under it, and then the surface, which ends where the atlas ends
    const under = once('disc floor', () => program(TILES() + riemann.floor.vs, swap(TILES() + riemann.floor.fs, [['vec4 h = walk(w, false);', 'vec4 h = walk(moved(w * min(1.0, 0.9999 / max(r, 1e-6))), false);'], ['uniform vec3 uInk, uGround;', 'uniform vec3 uPale, uUnread;'], ['mix(uGround, uInk,', 'mix(uUnread, uPale,']])));
    let f = common(under, { uMove: m, uCusp: A.meta.height, uK: L, uL: [L, L] }); gl.uniformMatrix4fv(f.uVP, false, vp); gl.drawArrays(gl.TRIANGLE_STRIP, 0, 4);
    const pg = once('disc relief', () => { const b = sea.surface(TILES()); return program(b.vs, swap(b.fs, [['if (own4.x < 0.0) discard;', 'if (own4.x < 0.0 || o < 0.0 || vLog < -30.0) discard;'], ['cover(min(rim.x, rim.y), 2.6)', '0.0']])); });
    const u = common(pg, { uMove: m, uCusp: A.meta.height, uRelief: 2.6, uK: L, uL: [L, L] });
    gl.uniform2i(u.uN, N, N); gl.uniformMatrix4fv(u.uVP, false, vp);
    gl.bindVertexArray(g3.array); gl.drawElements(gl.TRIANGLES, g3.count, gl.UNSIGNED_INT, 0); gl.bindVertexArray(null);
  }
  function end() { clear('soot'); svg(polepoint()); }

  const shots = [[solver, ['solver']], [solver, ['solver']], [taylor, ['solver', 'taylor', 'chart']], [chart, ['solver', 'chart']], [atlas, ['plane']], [atlas, ['plane']], [atlas, ['plane', 'poles']], [atlas, ['plane', 'poles']], [flight, ['plane', 'poles']],
    [stair, ['strip']], [branches, ['klein']], [disc, ['sheets']], [end, []]];
  const DAY = new Set([6, 7]);                       // the shots in which the words stand on land
  let still = -1;
  window.seek = async t => {
    let k = 0; while (k + 1 < shots.length && t >= T[k + 1] - 1e-6) k++;
    const stands = k === 12 || k === 6 && t > cues.poles.to ? k : -1; if (stands >= 0 && still === stands) return; still = -1;   // a shot that stands is drawn once
    const [draw, needs] = shots[k]; for (const n of needs) data[n] = data[n] || await load[n]();
    svg(''); over.setTransform(OS, 0, 0, OS, 0, 0); over.clearRect(0, 0, W, H); draw(t); if (k !== 8 && k !== 9) held = null;
    const w = cues.words.find(([a, b]) => t >= a - 1e-3 && t < b - 1e-3); $('word').textContent = w ? w[2] : ''; $('word').className = DAY.has(k) ? 'day' : '';
    still = stands; gl.finish(); const e = gl.getError(); if (e) console.error('WebGL error ' + e + ' at ' + t);
  };
  window.designReady = (async () => { await document.fonts.load('650 92px "Work Sans"'); })();
  window.filmReady = true;
  if (query.has('t')) await window.seek(+query.get('t'));
  if (query.has('play')) { const t0 = performance.now(); const f = async () => { await window.seek((performance.now() - t0) / 1000 % 60); requestAnimationFrame(f); }; f(); }
})();
