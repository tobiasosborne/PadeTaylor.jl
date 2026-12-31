// Repeat in JavaScript the reads that Julia made of each exported atlas, and time a full grid.
//
//     node web/check.js [directory]
const fs = require('fs'), path = require('path');
const { readAtlas, checkAtlas } = require('./atlas.js');
const dir = process.argv[2] || path.join(__dirname, 'data');
let ok = true;
for (const name of fs.readdirSync(dir).filter(f => f.endsWith('.json') && f !== 'index.json').sort()) {
  const meta = JSON.parse(fs.readFileSync(path.join(dir, name)));
  const file = fs.readFileSync(path.join(dir, meta.id + '.atlas.bin'));
  const atlas = readAtlas(file.buffer.slice(file.byteOffset, file.byteOffset + file.byteLength));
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
  ok = ok && c.owners === 0 && c.worst < 1e-13;
}
process.exit(ok ? 0 : 1);
