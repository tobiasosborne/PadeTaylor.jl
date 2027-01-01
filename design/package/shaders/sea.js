// The solution as a block cut out of the sea (R50 to R52), for WebGL 2.
//
// The host keeps its own geometry. It gives `head`, GLSL that declares
//     uniform sampler2D uData;      // N.x × N.y: log|u|, cos and sin of the phase, the owning chart (-1: no chart)
//     uniform ivec2 uN; uniform vec2 uL; uniform float uRelief;      // the grid, its half widths, the height of the block
//     float hmap(float logu);       // 0 … 1, growing with |u|
// For a picture of a Riemann surface (R55) the head also defines HOST and then declares
//     float swell(vec2 z);          // a factor of the height at z
//     vec4 host(vec2 z);            // x: negative where the surface ends. y: zero on a side between two sheets.
//                                   // z, w: zero on the hairlines, which stand in for the graticule
// and sets the uniforms that are listed in the two sources. sea.inks(gl, u) sets every colour, from tokens.css.
// There is no lamp: a fragment has one of the seven tints, and lines of a fixed width on the screen.
(function (root) {
  'use strict';
  const COMMON = `
uniform mat4 uVP;
uniform int uUp;                     // 1: a pole is a peak. 0: a pole is a trench.
uniform float uUnit;                 // the steps of depth are at uUnit × 1/2, 1, 2, 4, 8, 16
uniform vec2 uCentre; uniform float uK;   // z = uCentre + position / uK
uniform int uLand;                   // 1 for the tritronquée: land where u is −√(z/6) to 1 part in 100 (R20)
uniform vec3 uDepth[7], uInk, uShore, uGround, uRed, uPale, uUnread;
float level(float h) { return (uUp == 1 ? h : 1.0 - h) * uRelief; }
#ifdef HOST
float level(float h, vec2 p) { return level(h) * swell(uCentre + p / uK); }
#else
float level(float h, vec2 p) { return level(h); }
#endif`;
  const MARKS = `
float cover(float d, float w) { return 1.0 - smoothstep(0.5 * w - 0.5, 0.5 * w + 0.5, d); }   // a line w pixels wide, d pixels away
vec3 tint(float l, float w) {        // the seven steps, with an edge one pixel soft
  float t = (l - log(uUnit)) / 0.6931471806 + 1.0; vec3 c = uDepth[0];
  for (int i = 0; i < 6; i++) c = mix(c, uDepth[i + 1], clamp((t - float(i)) / max(w / 0.6931471806, 1e-5) + 0.5, 0.0, 1.0));
  return c;
}
float ashore(vec2 p, float l, vec2 cs) {   // log2 of the distance of u from −√(z/6), against a part in 100: negative on land
  vec2 z = uCentre + p / uK; float m = sqrt(length(z) / 6.0), a = 0.5 * atan(z.y, z.x);
  return log2(max(length(exp(min(l, 20.0)) * cs + m * vec2(cos(a), sin(a))) / max(m, 1e-6), 1e-6)) + 6.6438561898;
}`;
  const surface = head => ({
    vs: head + COMMON + `
out vec3 vPos, vNrm; out vec2 vCS; out float vLog;
float H(ivec2 p) { p = clamp(p, ivec2(0), uN - 1); return level(hmap(texelFetch(uData, p, 0).x), vec2(p) * 2.0 * uL / vec2(uN - 1) - uL); }
void main() {
  ivec2 p = ivec2(gl_VertexID % uN.x, gl_VertexID / uN.x); vec4 d = texelFetch(uData, p, 0); float dx = 2.0 * uL.x / float(uN.x - 1);
  vNrm = vec3(H(p - ivec2(1, 0)) - H(p + ivec2(1, 0)), H(p - ivec2(0, 1)) - H(p + ivec2(0, 1)), 2.0 * dx);
  vec2 at = vec2(p) * 2.0 * uL / vec2(uN - 1) - uL; vPos = vec3(at, level(hmap(d.x), at)); vCS = d.yz; vLog = d.x;
  gl_Position = uVP * vec4(vPos, 1.0);
}`,
    fs: head + COMMON + MARKS + `
uniform sampler2D uErr, uDecal;      // stated and true error as log10 in 0 … 1; discs and poles, drawn flat
uniform vec3 uErrMap; uniform vec2 uErrSpan;   // where the window lies in the error maps; their log10 at 0 and at 1
uniform vec3 uError[7];
uniform int uColor;                  // 0 depth, 1 owning chart, 2 stated error, 3 true error
uniform float uContours, uCells, uFiner, uGrid, uFan;   // uGrid: the step of the graticule in z. uFan: all twelve phases (R33)
uniform vec4 uHi;                    // the chart under the pointer: centre, radius, number
in vec3 vPos, vNrm; in vec2 vCS; in float vLog; out vec4 frag;
float own(ivec2 q) { return texelFetch(uData, clamp(q, ivec2(0), uN - 1), 0).w; }
void main() {
  vec2 uv = (vPos.xy + uL) / (2.0 * uL); ivec2 q = ivec2(floor(uv * vec2(uN - 1) + 0.5)); float o = own(q);
  float wl = max(length(vec2(dFdx(vLog), dFdy(vLog))), 1e-7);
  float c = vCS.x, s = vCS.y;
  vec2 gp = vec2(c * dFdx(s) - s * dFdx(c), c * dFdy(s) - s * dFdy(c)) / max(c * c + s * s, 1e-6); float wp = max(length(gp), 1e-7);
  float f = ashore(vPos.xy, vLog, vCS), wf = max(fwidth(f), 1e-5); bool sea = uColor == 0;
  float water = uLand == 1 && sea ? clamp(f / wf + 0.5, 0.0, 1.0) : 1.0;
  vec2 gy = vec2(dFdx(vPos.y), dFdy(vPos.y)); float wy = max(length(gy), 1e-6);
  vec3 col;
  if (sea) {
    col = tint(vLog, wl);
    // ruled tint from the third step down, in the ink of the next step (R30)
    float t = (vLog - log(uUnit)) / 0.6931471806, pitch = 0.16, far = smoothstep(2.6, 5.0, pitch / wy);
    if (t > 0.0) { vec3 next = uDepth[int(clamp(floor(t) + 3.0, 3.0, 6.0))];
      col = mix(col, next, 0.55 * uContours * far * step(t, 4.0) * cover(abs(mod(vPos.y, pitch) - 0.5 * pitch) / wy, 1.0)); }
  } else if (uColor == 1) col = mix(uPale, uGround, floor(5.0 * fract(o * 0.61803398875)) / 4.0);
  else {
    vec2 e2 = texture(uErr, uv * uErrMap.x + uErrMap.yz).rg;
    float e = mix(uErrSpan.x, uErrSpan.y, uColor == 2 ? e2.r : e2.g), we = max(fwidth(e), 1e-4); col = uError[0];   // half a decade a step (R24)
    for (int i = 0; i < 6; i++) col = mix(col, uError[i + 1], clamp((e + 16.0 - 0.5 * float(i)) / we + 0.5, 0.0, 1.0));
  }
  // faces turned to one side of the map are one flat tone darker (R51)
  vec3 n = normalize(vNrm); float turned = dot(n.xy, vec2(0.8, 0.6));
  col = mix(col, uInk, 0.20 * smoothstep(0.30, 0.34, turned));
  if (uContours > 0.0) {
    float DL = 0.6931471806 * uFiner, a = vLog - log(uUnit), near = abs(mod(a + 0.5 * DL, DL) - 0.5 * DL) / wl, full = abs(mod(a + 0.3465735903, 0.6931471806) - 0.3465735903) / wl;
    col = mix(col, uInk, uContours * 0.70 * smoothstep(3.0, 9.0, DL / wl) * (uFiner < 1.0 ? max(0.5 * cover(near, 0.8), cover(full, 1.2)) : cover(near, 1.0)));
  }
  col = mix(uGround, col, water);
#ifdef HOST
  float fine = clamp(1.6 * swell(uCentre + vPos.xy / uK), 0.45, 1.0);   // lines thin out with the tiles
  vec4 own4 = host(uCentre + vPos.xy / uK); vec4 wh = max(vec4(length(vec2(dFdx(own4.x), dFdy(own4.x))), length(vec2(dFdx(own4.y), dFdy(own4.y))),
    length(vec2(dFdx(own4.z), dFdy(own4.z))), length(vec2(dFdx(own4.w), dFdy(own4.w)))), vec4(1e-7));
  if (own4.x < 0.0) discard;
  vec4 away = abs(own4) / wh;
  col = mix(col, uInk, max(max(0.30 * max(cover(away.z, 0.9), cover(away.w, 0.9)), cover(away.y, 3.0 * fine) * smoothstep(0.5, 0.12, wh.y)), cover(away.x, 1.6)));
#else
  const float fine = 1.0;
  // the graticule: every unit, each fifth heavier (R36)
  vec2 z = (uCentre + vPos.xy / uK) / uGrid, wz = max(vec2(length(vec2(dFdx(z.x), dFdy(z.x))), length(vec2(dFdx(z.y), dFdy(z.y)))), vec2(1e-6));
  vec2 g1 = abs(mod(z + 0.5, 1.0) - 0.5) / wz, g5 = abs(mod(z + 2.5, 5.0) - 2.5) / wz;
  col = mix(col, mix(uShore, uInk, water), max(0.26 * max(cover(g1.x, 0.9), cover(g1.y, 0.9)), 0.42 * max(cover(g5.x, 1.5), cover(g5.y, 1.5))));
#endif
  if (uLand == 1 && sea) col = mix(col, uShore, cover(abs(f) / wf, 1.8));   // the coast (R31)
  // where u is real: solid where it is positive, dashed where negative (R32). The dash is measured in log|u|.
  float clear = water * smoothstep(5.0, 12.0, 3.1415926536 / wp), dash = exp2(ceil(log2(13.0 * wl))), d = abs(s) / max(wp, 1e-6);
  float on = c > 0.0 ? 1.0 : clamp((0.29 - abs(fract(vLog / dash) - 0.5)) * dash / wl + 0.5, 0.0, 1.0);
  if (!sea) clear = 0.0;
  if (uFan > 0.0 && sea) {
    float DP = 0.5235987756, phi = atan(s, c), p = abs(mod(phi + 0.5 * DP, DP) - 0.5 * DP) / wp, dot1 = exp2(ceil(log2(5.0 * wl)));
    float thin = s > 0.0 ? 1.0 : step(abs(fract(vLog / dot1) - 0.5), 0.25);
    col = mix(col, uRed, uFan * uContours * water * thin * smoothstep(6.0, 14.0, DP / wp) * cover(p, 1.0));
  }
  col = mix(col, uRed, clear * on * cover(d, 2.4 * fine));
  if (uCells > 0.0 || uColor == 1) {
    float e = float(own(q + ivec2(1, 0)) != o) + float(own(q + ivec2(0, 1)) != o);
    col = mix(col, uInk, 0.8 * min(e, 1.0));
  }
  vec4 dc = texture(uDecal, uv); col = col * (1.0 - dc.a) + dc.rgb;
  if (o < 0.0) col = uUnread;
  if (uHi.z > 0.0) {                 // the chart under the pointer: a veil, a rim and its centre (R35)
    float dd = length(vPos.xy - uHi.xy) - uHi.z, w = max(fwidth(dd), 1e-6);
    col = mix(col, uPale, o == uHi.w ? 0.42 : (dd < 0.0 ? 0.16 : 0.0));
    col = mix(col, uInk, max(cover(abs(dd) / w, 2.2), 1.0 - smoothstep(0.05, 0.07, dd + uHi.z)));
  }
  vec2 rim = (uL - abs(vPos.xy)) / max(vec2(length(vec2(dFdx(vPos.x), dFdy(vPos.x))), wy), vec2(1e-6));
  col = mix(col, uShore, cover(min(rim.x, rim.y), 2.6));
  frag = vec4(col, 1.0);
}`
  });
  // One side of the block, drawn as a strip of 2 N vertices. With poles down, a side behind the block hangs from the water
  // line to the bed, and a side in front goes from the bed to the base. With poles up every side stands on the base.
  const wall = head => ({
    vs: head + COMMON + `
uniform int uSide; uniform float uBase; uniform vec3 uEye;
out vec3 vPos, vAlong; out vec2 vCS; out float vLog, vBed; flat out int vWater;
void main() {
  int t = gl_VertexID >> 1; ivec2 p, m = uN - 1; vec2 n;
  if (uSide == 0) { p = ivec2(t, 0); n = vec2(0, -1); } else if (uSide == 1) { p = ivec2(m.x, t); n = vec2(1, 0); }
  else if (uSide == 2) { p = ivec2(t, m.y); n = vec2(0, 1); } else { p = ivec2(0, t); n = vec2(-1, 0); }
  bool front = dot(n, uEye.xy) > dot(abs(n), uL); vWater = uUp == 1 || !front ? 1 : 0;
  vec4 d = texelFetch(uData, p, 0); vec2 at = vec2(p) * 2.0 * uL / vec2(m) - uL; vBed = level(hmap(d.x), at);
  float end = uUp == 1 || front ? uBase : uRelief;
  vPos = vec3(at, (gl_VertexID & 1) == 0 ? vBed : end);
  vCS = d.yz; vLog = d.x; vAlong = vec3(abs(n.y) * (at.x + uL.x) + abs(n.x) * (at.y + uL.y), end, 2.0 * dot(abs(n.yx), uL));
  gl_Position = uVP * vec4(vPos, 1.0);
}`,
    fs: head + COMMON + MARKS + `
uniform int uSide, uBare;            // uBare: no tint, beside a top that shows something other than u (R24)
in vec3 vPos, vAlong; in vec2 vCS; in float vLog, vBed; flat in int vWater; out vec4 frag;
void main() {
  float s = vAlong.x, ws = max(fwidth(s), 1e-6), wz = max(fwidth(vPos.z), 1e-6), wl = max(fwidth(vLog), 1e-7), deep = abs(vPos.z - vBed);
  float shade = uSide == 1 || uSide == 2 ? 0.16 : 0.06; vec3 col;
  bool land = uLand == 1 && ashore(vPos.xy, vLog, vCS) < 0.0;
  if (uBare == 1) col = mix(uGround, uInk, shade);
  else if (vWater == 1) {                 // columns of tint with a broken rule at each step (R50)
    col = land ? uGround : tint(vLog, wl);
    float r = abs(mod(vLog - log(uUnit) + 0.3465735903, 0.6931471806) - 0.3465735903) / wl;
    if (!land) col = mix(col, uInk, 0.6 * cover(r, 1.0) * step(fract(vPos.z / (7.0 * wz)), 0.55) * smoothstep(3.0, 8.0, 0.69 / wl));
    col = mix(col, uInk, 0.5 * shade);
  } else {                           // under the bed: bare, with the phase as its texture (R41)
    col = mix(uGround, uInk, shade);
    if (!land) {
      if (vCS.x > 0.0) col = mix(col, uRed, step(0.05, deep) * step(deep, 0.34) * cover(abs(mod(s + 0.35 * deep, 0.17) - 0.085) / ws, 1.4));
      else { vec2 g = vec2(mod(s + (deep > 0.2 ? 0.085 : 0.0), 0.17) - 0.085, mod(deep, 0.2) - 0.1); col = mix(col, uInk, step(deep, 0.4) * (1.0 - smoothstep(0.026, 0.036, length(g)))); }
    }
  }
  #ifdef HOST
  if (vLog < -59.0 || any(greaterThan(abs(vPos.xy), uL + 1e-3))) discard;
#endif
  if (vLog < -59.0) col = uUnread;
  float edge = min(deep, abs(vPos.z - vAlong.y)) / wz;
  col = mix(col, uShore, max(cover(edge, 2.6), cover(min(s, vAlong.z - s) / ws, 2.6)));
  frag = vec4(col, 1.0);
}`
  });
  // Every colour comes from the tokens: el is the element whose scheme counts
  function inks(gl, u, el = document.documentElement) {
    const css = getComputedStyle(el), rgb = name => { const h = css.getPropertyValue('--' + name).trim(); return [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16) / 255); };
    const set = (name, v) => { if (u[name] !== undefined) gl.uniform3fv(u[name], v); };
    set('uInk', rgb('ink-sea')); set('uShore', rgb('ink')); set('uGround', rgb('ground')); set('uRed', rgb('stylus')); set('uPale', rgb('depth-0')); set('uUnread', rgb('unread'));
    set('uDepth[0]', [0, 1, 2, 3, 4, 5, 6].flatMap(i => rgb('depth-' + i))); set('uError[0]', [0, 1, 2, 3, 4, 5, 6].flatMap(i => rgb('error-' + i)));
  }
  root.sea = { surface, wall, inks };
})(globalThis);
