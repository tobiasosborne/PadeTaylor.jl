// Repeat in JavaScript the reads that Julia made of each exported atlas, and time a full grid.
//
//     node web/check.js [directory]
const fs = require('fs'), path = require('path');
const { readAtlas, readSurface, checkAtlas, chordal, lambda, locate } = require('./atlas.js');
const dir = process.argv[2] || path.join(__dirname, 'data');
// Where one sheet goes over into the next the two read the same: for a stack the branch behind the cut is that of `loops`, for the disc it is
// the next tile. The same points check λ and its inverse.
function crossings(S, meta) {
  const a = new Float64Array(4), b = new Float64Array(4); let worst = 0, n = 0;
  const pair = () => { worst = Math.max(worst, chordal(a, b, 1)); n++; };
  if (meta.kind === 'stack') for (let i = 0; i < S.sheets.length; i++) for (let j = 1; j < 40; j++) {
    const e = 1e-12, r = j / 20;
    if (S.read(-r, e, a, i) >= 0 && S.read(-r, -e, b, meta.loops[0][i]) >= 0) pair();         // anticlockwise about 0
    if (S.read(1 + r, -e, a, i) >= 0 && S.read(1 + r, e, b, meta.loops[1][i]) >= 0) pair();   // and about 1
    const z = lambda(...locate(r, 0.3 * j / 40 + .01, [0, 0])); worst = Math.max(worst, Math.hypot(z[0] - r, z[1] - 0.3 * j / 40 - .01));
  } else meta.words.forEach((w, s) => { for (let j = 1; j < 20; j++) {
    const y = .3 + .17 * j, e = 1e-9;
    for (const side of [1, -1]) { const p = S.place(s, side * (1 - e), y), q = S.place(s, side * (1 + e), y); if (S.read(p[0], p[1], a) >= 0 && S.read(q[0], q[1], b) >= 0) pair(); }
  } });
  return { worst, n };
}
let ok = true;
for (const name of fs.readdirSync(dir).filter(f => f.endsWith('.json') && f !== 'index.json').sort()) {
  const meta = JSON.parse(fs.readFileSync(path.join(dir, name)));
  const file = fs.readFileSync(path.join(dir, meta.id + '.atlas.bin'));
  const buffer = file.buffer.slice(file.byteOffset, file.byteOffset + file.byteLength);
  const atlas = meta.kind ? readSurface(buffer, meta) : readAtlas(buffer);
  const c = checkAtlas(atlas, meta);
  // An 800 × 800 grid over the box, as the page reads it
  const N = 800, out = new Float64Array(4), t = process.hrtime.bigint();
  let covered = 0;
  for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
    if (atlas.read(meta.cx + meta.half * (2 * i / (N - 1) - 1), meta.cy + meta.half * (2 * j / (N - 1) - 1), out) >= 0) covered++;
  }
  const ms = Number(process.hrtime.bigint() - t) / 1e6;
  console.log(`${meta.id.padEnd(14)} ${String(atlas.count).padStart(4)} charts, ${(file.byteLength / 1024).toFixed(0).padStart(4)} KB | ` +
    `${c.reads} reads against Julia: at most ${c.worst.toExponential(1)} apart on the sphere, ${c.owners} other owners | ` +
    `${N * N} reads in ${ms.toFixed(0)} ms, ${(100 * covered / (N * N)).toFixed(3)}% covered`);
  // A point of Float32 charts is rounded like any other in Float64: the page and Julia agree as closely
  ok = ok && c.owners === 0 && c.worst < (meta.kind ? 1e-9 : 1e-13);
  const sides = meta.kind && meta.kind !== 'strip' ? crossings(atlas, meta) : null;
  if (sides) { console.log(`${''.padEnd(14)} ${sides.n} points on the sides between sheets, read from both: at most ${sides.worst.toExponential(1)} apart`); ok = ok && sides.n > 20 && sides.worst < 2e-4; }
}
process.exit(ok ? 0 : 1);
