// Solutions with many branches, for index.html: the parts of the picture that a single sheet does not need.
//
//   strip   log z is the plane, and a sheet is a band of width 2π. Only the lines between the bands are new.
//   disc    w = (τ − i)/(τ + i), z = λ(τ): every sheet is a tile, an ideal quadrilateral. The shader finds the tile of a point by the
//           moves of Γ(2) and ends the surface where the atlas has no sheet; `curtains` are the cut faces there, `floor` the bare disc.
//   stack   all branches over the plane of z: Re u is the height, Im u the tint.
//
// The reads are those of readSurface in atlas.js. Colours come from design/tokens.css through sea.inks.
(function (root) {
  'use strict';
  const LN2 = Math.LN2.toFixed(10);
  // R55: the height goes down with the tiles, so that the surface keeps its shape towards the rim
  const SWELL = 0.55, swell = (x, y) => Math.max(1 - x * x - y * y, 0) ** SWELL;
  const TREE = `
uniform highp isampler2D uTree; uniform float uCusp;
// The walk from the disc to the domain of the sheets. y of the result is the distance to the nearest side, as sinh of the hyperbolic one,
// with a sign that changes from tile to tile, so that it runs smoothly through zero.
vec4 walk(vec2 w, bool strict) {
  float r2 = dot(w, w); if (r2 >= 1.0) return vec4(-1.0, 1.0, 1.0, 1.0);
  float e = (1.0 - w.x) * (1.0 - w.x) + w.y * w.y, x = -2.0 * w.y / e, y = (1.0 - r2) / e, side = 1.0; int s = 0;
  for (int n = 0; n < 90; n++) {
    int i = x > 1.0 ? 0 : x < -1.0 ? 1 : x * x + x + y * y < 0.0 ? 2 : x * x - x + y * y < 0.0 ? 3 : -1;
    if (i < 0) break;
    if (strict) { s = texelFetch(uTree, ivec2(s, 0), 0)[i]; if (s < 0) return vec4(-1.0, 1.0, 1.0, 1.0); }
    if (i < 2) x += i == 0 ? -2.0 : 2.0;
    else { float c = i == 2 ? 2.0 : -2.0; vec2 d = vec2(1.0 + c * x, c * y); float m = dot(d, d); vec2 t = vec2(x * d.x + y * d.y, y) / m; x = t.x; y = t.y; }
    side = -side;
  }
  float q = x * x + y * y, a = abs(x), cusp = max(max(y, y / q), y / (q + 1.0 - 2.0 * a));
  return vec4(uCusp / cusp - 1.0, side * min(1.0 - a, q - a) / y, 1.0, 1.0);
}`;
  const head = {
    strip: `
#define HOST
float swell(vec2 z) { return 1.0; }
vec4 host(vec2 z) { return vec4(1.0, cos(0.5 * z.y), sin(3.1415926536 * z.x / ${LN2}), sin(2.0 * z.y)); }
`,
    disc: `
#define HOST
${TREE}
float swell(vec2 w) { return pow(max(1.0 - dot(w, w), 0.0), ${SWELL}); }
vec4 host(vec2 w) { return walk(w, true); }
`
  };
  // The cut faces: a strip along each end of the surface, with the outputs that sea.wall and the wall of the first look expect
  const curtain = `
layout(location = 0) in vec4 aPoint; layout(location = 1) in vec3 aMore;    // x, y, log|u|, the way along; cos, sin, the whole way
uniform mat4 uVP; uniform int uUp; uniform vec2 uCentre; uniform float uK, uBase;
out vec3 vPos, vAlong, vNrm; out vec2 vCS; out float vLog, vBed; flat out int vWater;
void main() {
  float h = hmap(aPoint.z); vBed = (uUp == 1 ? h : 1.0 - h) * uRelief * swell(uCentre + aPoint.xy / uK);
  vPos = vec3(aPoint.xy, (gl_VertexID & 1) == 0 ? vBed : uBase); vAlong = vec3(aPoint.w, uBase, aMore.z); vCS = aMore.xy; vLog = aPoint.z; vWater = 1;
  vNrm = vec3(0.0, 0.0, 1.0); gl_Position = uVP * vec4(vPos, 1.0);
}`;
  const COVER = `
float cover(float d, float w) { return 1.0 - smoothstep(0.5 * w - 0.5, 0.5 * w + 0.5, d); }
float slope(float f) { return max(length(vec2(dFdx(f), dFdy(f))), 1e-7); }`;
  // The bare disc: the tiles go on where the atlas ends, and fade where they come down to a few pixels
  const floor = {
    vs: `uniform mat4 uVP; uniform float uBase; out vec2 vAt;
void main() { vAt = (vec2(gl_VertexID & 1, gl_VertexID >> 1) * 2.0 - 1.0) * uL; gl_Position = uVP * vec4(vAt, uBase, 1.0); }`,
    fs: `uniform vec2 uCentre; uniform float uK; uniform vec3 uInk, uGround; in vec2 vAt; out vec4 frag;${COVER}
void main() {
  vec2 w = uCentre + vAt / uK; float r = length(w), wr = slope(r); vec4 h = walk(w, false); float ws = slope(h.y);
  if (r > 1.0 + wr) discard;
  float line = 0.55 * cover(abs(h.y) / ws, 1.0) * smoothstep(0.45, 0.12, ws) * step(r, 1.0);
  frag = vec4(mix(uGround, uInk, max(line, cover(abs(1.0 - r) / wr, 1.8))), 1.0);
}`
  };
  const LETTER = [1, -1, 2, -2];
  // The ends of the sheets as lines in τ: the four cusps, and the sides behind which the atlas has no sheet
  function ends(S, s, word) {
    const H = S.H * (1 - 1e-6), inv = (x, y, c) => { const d = x * x + y * y; return [c - x / d, y / d]; }, back = word.length ? LETTER.indexOf(-word[word.length - 1]) : -1;
    const side = t => (1 / H) * (H * H) ** t, list = [t => [2 * t - 1, H], t => inv(2 * t - 1, H, 0), t => inv(t, H, 1), t => inv(t - 1, H, -1)];
    const sides = [t => [1, side(t)], t => [-1, side(t)], t => inv(1, side(t), 0), t => inv(-1, side(t), 0)];
    for (let i = 0; i < 4; i++) if (i !== back && S.next[4 * s + i] < 0) list.push(sides[i]);
    return list;
  }
  // The cut faces in the window, as vertices for `curtain`: seven numbers, each point twice. pieces = [first, count]
  function curtains(S, words, win, K, L) {
    const out = [], pieces = [], pair = new Float64Array(4); let total = 0;
    words.forEach((word, s) => { for (const end of ends(S, s, word)) {
      const at = t => { const [x, y] = end(t), p = S.place(s, x, y); return [(p[0] - win.cx) * K, (p[1] - win.cy) * K, x, y]; };
      let a = 0, b = 1, length = 0;
      for (let round = 0; round < 3 && b > a; round++) {        // the part in sight
        let from = -1, to = -1, last = null; const n = 48; length = 0;
        for (let i = 0; i <= n; i++) { const p = at(a + (b - a) * i / n); if (last) length += Math.hypot(p[0] - last[0], p[1] - last[1]);
          const reach = last ? Math.hypot(p[0] - last[0], p[1] - last[1]) : 0; last = p;
          if (Math.abs(p[0]) < L + reach && Math.abs(p[1]) < L + reach) { if (from < 0) from = i; to = i; } }
        if (from < 0) { b = a; break; }
        const d = (b - a) / n; [a, b] = [Math.max(a, a + d * (from - 1)), Math.min(b, a + d * (to + 1))];
      }
      if (!(b > a)) continue;
      const n = Math.round(Math.min(900, Math.max(6, 14 * Math.min(length, 60)))), v = new Float32Array(14 * (n + 1)); let along = 0, last = null, good = true;
      for (let i = 0; i <= n; i++) {
        const p = at(a + (b - a) * i / n); if (last) along += Math.hypot(p[0] - last[0], p[1] - last[1]); last = p;
        if (S.sheets[s].read(p[2], p[3], pair) < 0) { good = false; break; }
        const [pr, pi, qr, qi] = pair, c = pr * qr + pi * qi, d = pi * qr - pr * qi, h = Math.hypot(c, d) || 1, l = Math.max(-40, Math.min(40, Math.log(Math.hypot(pr, pi)) - Math.log(Math.hypot(qr, qi))));
        for (const j of [0, 7]) v.set([p[0], p[1], l, along, c / h, d / h, 0], 14 * i + j);
      }
      if (!good) continue;
      for (let i = 0; i < v.length; i += 7) v[i + 6] = along;
      pieces.push([total, 2 * (n + 1)]); total += 2 * (n + 1); out.push(v);
    } });
    const all = new Float32Array(7 * total); let o = 0; for (const v of out) { all.set(v, o); o += v.length; }
    return { all, pieces };
  }

  // ---- the stack
  // A branch is cut along the real axis outside [0, 1]. In z = 1/2 + cosh(ξ + iη)/2 the cuts are edges of the grid and the two branch
  // points are simple corners, so the sheets meet without a seam and need no help to find their neighbours.
  const stack = {
    vs: `layout(location = 0) in vec4 aPoint; layout(location = 1) in vec4 aMore;   // the plane, u; the way to the rim, the branch, the slope of Re u
uniform mat4 uVP; uniform vec3 uRange; uniform float uRelief; out vec3 vPos, vNrm; out vec2 vU, vMore;
void main() { vU = aPoint.zw; vMore = aMore.xy; vNrm = vec3(-aMore.zw * uRelief / (uRange.y - uRange.x), 1.0); vPos = vec3(aPoint.xy, (aPoint.z - uRange.x) / (uRange.y - uRange.x) * uRelief); gl_Position = uVP * vec4(vPos, 1.0); }`,
    fs: `uniform vec3 uRange; uniform vec3 uDepth[7], uInk, uRed; uniform vec2 uCentre; uniform float uK, uStep, uLines; uniform int uColor, uNight; in vec3 vPos, vNrm; in vec2 vU, vMore; out vec4 frag;
${COVER}
vec3 phase(float h) { vec2 ab = 0.15 * vec2(cos(h), sin(h)); vec3 c = vec3(0.72 + dot(ab, vec2(0.3963377774, 0.2158037573)), 0.72 - dot(ab, vec2(0.1055613458, 0.0638541728)), 0.72 - dot(ab, vec2(0.0894841775, 1.2914855480)));
  c = c * c * c; return max(vec3(dot(c, vec3(4.0767416621, -3.3077115913, 0.2309699292)), dot(c, vec3(-1.2684380046, 2.6097574011, -0.3413193965)), dot(c, vec3(-0.0041960863, -0.7034186147, 1.7076147010))), 0.0); }
void main() {
  float wr = slope(vU.x), wi = slope(vU.y), t = vU.y / uRange.z, wt = wi / uRange.z, rim = (1.0 - vMore.x) / slope(vMore.x);
  vec3 n = normalize(vNrm); float turned = dot(n.xy, vec2(0.8, 0.6));
  vec2 z = (uCentre + vPos.xy / uK) * 2.0; vec2 wz = vec2(slope(z.x), slope(z.y)), g = abs(fract(z + 0.5) - 0.5) / wz;
  float contour = abs(fract(vU.x / uStep + 0.5) - 0.5) * uStep / wr;
  if (vU.x < uRange.x || vU.x > uRange.y) discard;
  float end = min(vU.x - uRange.x, uRange.y - vU.x) / wr; vec3 col;
  if (uNight == 1) { col = phase(atan(vU.y, vU.x) + 0.5) * (0.42 + 0.72 * max(dot(n, normalize(vec3(0.3, 0.5, 0.8))), 0.0)); col = mix(1.055 * pow(max(col, 1e-5), vec3(1.0 / 2.4)) - 0.055, vec3(0.9), 0.30 * uLines * cover(contour, 1.0)); }
  else {
    col = uDepth[0];
    if (uColor == 1) col = uDepth[int(vMore.y + 0.5) % 5];
    else for (int i = 0; i < 6; i++) col = mix(col, uDepth[i + 1], clamp((t - float(i) + 2.5) / max(wt, 1e-5) + 0.5, 0.0, 1.0));
    col = mix(col, uInk, 0.22 * smoothstep(0.30, 0.34, turned));
    if (uColor == 0) for (int i = 0; i < 6; i++) col = mix(col, uInk, 0.55 * uLines * cover(abs(t - float(i) + 2.5) / max(wt, 1e-6), 1.0) * smoothstep(3.0, 9.0, 1.0 / wt));
    col = mix(col, uInk, 0.34 * uLines * cover(contour, 1.0) * smoothstep(3.0, 9.0, uStep / wr));
    col = mix(col, uInk, 0.20 * max(cover(g.x, 0.9), cover(g.y, 0.9)));
    float on = vU.x > 0.0 ? 1.0 : step(fract((vPos.x + vPos.y) * 1.7), 0.58);
    if (uColor == 0) col = mix(col, uRed, on * cover(abs(vU.y) / wi, 2.6) * smoothstep(4.0, 9.0, uRange.z / wi));
  }
  col = mix(col, uNight == 1 ? vec3(0.02) : uInk, max(cover(rim, 2.6), cover(end, 2.6)));
  frag = vec4(col, 1.0);
}`
  };
  // The plane of z under the stack, and the posts at the branch points
  const plane = {
    vs: `layout(location = 0) in vec4 aPoint; uniform mat4 uVP; out vec3 vPos; out float vKind; void main() { vPos = aPoint.xyz; vKind = aPoint.w; gl_Position = uVP * vec4(vPos, 1.0); }`,
    fs: `uniform vec3 uInk, uGround; uniform vec2 uCentre, uRim; uniform float uK; in vec3 vPos; in float vKind; out vec4 frag;${COVER}
void main() {
  if (vKind > 0.5) { frag = vec4(uInk, 1.0); return; }
  float r = length(vPos.xy / uRim), wr = slope(r); vec2 z = (uCentre + vPos.xy / uK) * 2.0, g = abs(fract(z + 0.5) - 0.5) / vec2(slope(z.x), slope(z.y)); if (r > 1.0) discard;
  frag = vec4(mix(uGround, uInk, max(0.30 * max(cover(g.x, 0.9), cover(g.y, 0.9)), cover((1.0 - r) / wr, 2.0))), 1.0);
}`
  };
  const NX = 150, NE = 360;
  // The reads for the stack: every branch on the same grid. R is half the long axis of the rim, in z.
  function stackGrid(S, branches, R, K) {
    // Two rows lie on the axis beyond 1, one on each side of the cut there, and no triangle joins them
    const X = Math.acosh(2 * R), W = NE + 2, half = NE / 2, size = (NX + 1) * W, pair = new Float64Array(4), v = new Float32Array(8 * size * branches), at = [0, 0];
    for (let i = 0; i <= NX; i++) for (let j = 0; j < W; j++) {
      const upper = j > half, xi = X * (i / NX) ** 1.25, eta = Math.PI * (2 * (upper ? j - 1 : j) / NE - 1) * (1 - 1e-9), x = .5 + .5 * Math.cosh(xi) * Math.cos(eta);
      let y = .5 * Math.sinh(xi) * Math.sin(eta); if (Math.abs(y) < 1e-12) y = upper ? 1e-12 : -1e-12;
      locate(x, y, at);
      for (let b = 0; b < branches; b++) {
        const k = S.readAt(at[0], at[1], pair, b), q = pair[2] ** 2 + pair[3] ** 2, o = 8 * (size * b + i * W + j), cut = t => Math.max(-1e3, Math.min(1e3, t));
        v[o] = (x - .5) * K; v[o + 1] = y * K; v[o + 2] = k < 0 ? NaN : cut((pair[0] * pair[2] + pair[1] * pair[3]) / q); v[o + 3] = k < 0 ? NaN : cut((pair[1] * pair[2] - pair[0] * pair[3]) / q);
        v[o + 4] = i / NX; v[o + 5] = b;
      }
    }
    // The branch points themselves are at a cusp that no chart reaches: 0.0013 from them the value is that of a neighbour
    for (let pass = 0; pass < 4; pass++) for (let b = 0; b < branches; b++) for (let i = 0; i <= NX; i++) for (let j = 0; j < W; j++) {
      const o = 8 * (size * b + i * W + j); if (!isNaN(v[o + 2])) continue;
      for (const q of [o + 8 * W, o + 8, o - 8]) if (q >= 8 * size * b && q < 8 * size * (b + 1) && !isNaN(v[q + 2])) { v[o + 2] = v[q + 2]; v[o + 3] = v[q + 3]; break; }
    }
    // The slope of Re u from u′, the quotient of two differences along ξ
    for (let b = 0; b < branches; b++) for (let i = 0; i <= NX; i++) for (let j = 0; j < W; j++) {
      const o = 8 * (size * b + i * W + j), p = o + (i < NX ? 8 * W : 0), q = o - (i > 1 ? 8 * W : 0), x = v[p] - v[q], y = v[p + 1] - v[q + 1], a = v[p + 2] - v[q + 2], c = v[p + 3] - v[q + 3], d = Math.max(x * x + y * y, 1e-12);
      v[o + 6] = (a * x + c * y) / d; v[o + 7] = (a * y - c * x) / d;
    }
    const index = new Uint32Array(6 * NX * NE); let t = 0;
    for (let i = 0; i < NX; i++) for (let j = 0; j <= NE; j++) { if (j === half) continue; const a = i * W + j; index.set([a, a + 1, a + W + 1, a, a + W + 1, a + W], t); t += 6; }
    // u of the branch b at z from the grid
    const value = (x, y, b) => {
      const r = Math.hypot(x, y), s = Math.hypot(x - 1, y), xi = Math.acosh(Math.max(1, r + s)); if (xi > X) return null;
      const eta = Math.acos(Math.max(-1, Math.min(1, r - s))) * (y < 0 ? -1 : 1), fi = Math.min(NX - 1e-6, NX * (xi / X) ** .8), fj = y < 0 ? Math.min(half - 1e-6, NE * (eta / Math.PI + 1) / 2) : Math.min(NE + 1 - 1e-6, NE * (eta / Math.PI + 1) / 2 + 1), i = Math.floor(fi), j = Math.floor(fj), p = fi - i, q = fj - j;
      const g = (a, c) => v[8 * (size * b + a * W + c) + 2]; return (g(i, j) * (1 - q) + g(i, j + 1) * q) * (1 - p) + (g(i + 1, j) * (1 - q) + g(i + 1, j + 1) * q) * p;
    };
    return { v, index, size, branches, value, rim: [R * K, .5 * Math.sinh(X) * K] };
  }
  // A word in turns, for the reader
  function said(word) {
    if (!word.length) return 'the first sheet';
    const runs = []; for (const k of word) { const l = runs[runs.length - 1]; if (l && l[0] === k) l[1]++; else runs.push([k, 1]); }
    return 'after ' + runs.map(([k, n]) => `${n === 1 ? 'a turn' : n + ' turns'} ${k > 0 ? '' : 'back '}about ${Math.abs(k) === 1 ? 0 : 1}`).join(', ');
  }
  root.riemann = { head, curtain, floor, curtains, swell, stack, plane, stackGrid, said };
})(globalThis);
