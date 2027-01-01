// Drives the page in a browser: changes the solution again and again, slowly and before the last one has arrived, and asks after each
// change whether a surface is drawn, whether it is the right one, and whether the words belong to it.
//
//     node web/drive.js [changes] [seed] [address]      # 300 changes, seed 1, and the page of this directory
//
// It needs Chrome or Chromium (CHROME names another one) and nothing else, and draws in software. Nothing of it is in the page: the canvas is
// watched from outside. The pixels that the triangles of the surface paint are counted, and where the page stands still they are
// compared with those of the same solution in a page that has just been opened. JOBS pages run at once (a quarter of the processors, at most 12), each with its own order.
'use strict';
const http = require('http'), fs = require('fs'), path = require('path'), os = require('os'), { spawn } = require('child_process');
const [changes = 300, seed = 1] = process.argv.slice(2, 4).map(Number), JOBS = +process.env.JOBS || Math.max(2, Math.min(12, os.availableParallelism() >> 2));
const sleep = ms => new Promise(r => setTimeout(r, ms));

// ---- what the page is given before its own scripts run
function watch() {
  const w = window.watched = { slow: 0, fail: false, gl: null, errors: [], ask: null, loading: 0 };
  addEventListener('error', e => w.errors.push(String(e.message)));
  addEventListener('unhandledrejection', e => w.errors.push(String(e.reason)));
  const get = HTMLCanvasElement.prototype.getContext;
  HTMLCanvasElement.prototype.getContext = function (type, o) {
    const gl = get.call(this, type, o);
    if (type !== 'webgl2' || !gl || w.gl === gl) return gl;
    w.gl = gl;
    const pixels = () => { const p = new Uint8Array(4 * this.width * this.height); gl.readPixels(0, 0, this.width, this.height, gl.RGBA, gl.UNSIGNED_BYTE, p); return p; };
    // Only the surface is drawn from a list of triangles
    const draw = gl.drawElements;
    gl.drawElements = function (...a) {
      if (!w.ask) return draw.apply(gl, a);
      const before = pixels(); draw.apply(gl, a); const after = pixels(), n = before.length / 4;
      for (let i = 0; i < n; i++) if (before[4 * i] !== after[4 * i] || before[4 * i + 1] !== after[4 * i + 1] || before[4 * i + 2] !== after[4 * i + 2] || before[4 * i + 3] !== after[4 * i + 3]) w.ask.seen[i] = 1;
      w.ask.last = after; clearTimeout(w.ask.timer); w.ask.timer = setTimeout(w.ask.done, 0);
    };
    return gl;
  };
  // Files take their time, each a different one. One that is on its way counts as loading until its last byte is here
  const fetched = window.fetch;
  window.fetch = async (...a) => { w.loading++; try { if (w.slow) await new Promise(r => setTimeout(r, Math.random() * w.slow)); if (w.fail) throw new TypeError('no network'); const r = await fetched(...a); return new Response(await r.arrayBuffer(), { status: r.status }); } finally { w.loading--; } };
  // The next frame: the part of the canvas that the surface paints, and a small picture of it
  w.look = () => new Promise(resolve => {
    const c = document.getElementById('gl'), none = setTimeout(() => { w.ask = null; resolve({ part: 0, frame: false }); }, 60000);   // drawing in software on a busy machine takes seconds
    w.ask = { seen: new Uint8Array(c.width * c.height), timer: 0, done() {
      if (!w.ask) return; clearTimeout(none); const { seen, last } = w.ask, W = c.width, H = c.height, small = []; w.ask = null;
      for (let y = 0; y < 40; y++) for (let x = 0; x < 60; x++) { const i = 4 * (Math.floor((y + .5) * H / 40) * W + Math.floor((x + .5) * W / 60)); small.push(last[i], last[i + 1], last[i + 2]); }
      resolve({ part: seen.reduce((a, b) => a + b, 0) / (W * H), frame: true, small });
    } };
    dispatchEvent(new Event('resize'));
  });
  const $ = id => document.getElementById(id);
  w.set = (id, value) => { const el = $(id); if (el.type === 'checkbox') el.checked = value; else el.value = String(value); el.dispatchEvent(new Event(el.type === 'range' ? 'input' : 'change')); };
  w.wheel = dy => { const r = $('gl').getBoundingClientRect(); $('gl').dispatchEvent(new WheelEvent('wheel', { deltaY: dy, clientX: r.left + r.width * .6, clientY: r.top + r.height * .5, cancelable: true })); };
  w.words = () => ({ title: $('title').textContent, chosen: $('set').selectedOptions[0]?.textContent, caps: $('caps').textContent, about: $('about').textContent.replace(/Its reads.*?sphere\. /, ''), hash: location.hash, loading: w.loading });
}

// ---- a browser, over its debugging port
async function browser(url) {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'drive-'));
  const names = process.env.CHROME ? [process.env.CHROME] : ['google-chrome', 'chromium', 'chromium-browser'];
  const exe = names.map(n => n.includes('/') ? n : (process.env.PATH.split(':').map(d => path.join(d, n)).find(f => fs.existsSync(f)))).find(Boolean);
  if (!exe) throw new Error('No Chrome or Chromium: name one in CHROME');
  const proc = spawn(exe, ['--headless=new', '--remote-debugging-port=0', '--user-data-dir=' + dir, '--no-first-run', '--no-default-browser-check', '--use-angle=swiftshader', '--enable-unsafe-swiftshader', '--window-size=1000,700', 'about:blank'], { stdio: 'ignore' });
  const gone = new Promise(r => proc.on('exit', r)), portFile = path.join(dir, 'DevToolsActivePort');
  for (let i = 0; i < 200 && !fs.existsSync(portFile); i++) await sleep(50);
  const port = fs.readFileSync(portFile, 'utf8').split('\n')[0];
  const page = (await (await fetch(`http://127.0.0.1:${port}/json`)).json()).find(t => t.type === 'page');
  const ws = new WebSocket(page.webSocketDebuggerUrl); await new Promise((r, j) => { ws.onopen = r; ws.onerror = j; });
  let n = 0; const wait = new Map();
  ws.onmessage = m => { const d = JSON.parse(m.data); if (d.id) { const [r, j] = wait.get(d.id); wait.delete(d.id); d.error ? j(new Error(d.error.message)) : r(d.result); } };
  const send = (method, params = {}) => new Promise((r, j) => { wait.set(++n, [r, j]); ws.send(JSON.stringify({ id: n, method, params })); });
  const run = async code => { const r = await send('Runtime.evaluate', { expression: code, awaitPromise: true, returnByValue: true }); if (r.exceptionDetails) throw new Error(r.exceptionDetails.exception?.description || r.exceptionDetails.text); return r.result.value; };
  await send('Page.enable'); await send('Page.addScriptToEvaluateOnNewDocument', { source: `(${watch})()` });
  let visit = 0;
  const open = async hash => {
    await send('Page.navigate', { url: `${url}?${++visit}#${hash}` });
    for (let i = 0; i < 2400; i++) { await sleep(50); if (await run(`location.search === '?${visit}' && !!window.watched && !!document.getElementById('about')?.textContent`).catch(() => false)) return; }
    throw new Error('The page did not open: ' + hash);
  };
  return { run, open, async close() { send('Browser.close').catch(() => {}); await Promise.race([gone, sleep(5000).then(() => proc.kill())]); ws.close();
    // The helpers of the browser write for a moment longer
    for (let i = 0; i < 20; i++) try { fs.rmSync(dir, { recursive: true, force: true }); return; } catch { await sleep(250); } } };
}

const differ = (a, b) => { let n = 0; for (let i = 0; i < a.length; i += 3) if (Math.abs(a[i] - b[i]) + Math.abs(a[i + 1] - b[i + 1]) + Math.abs(a[i + 2] - b[i + 2]) > 30) n++; return n / (a.length / 3); };
const types = { '.html': 'text/html', '.js': 'text/javascript', '.css': 'text/css', '.json': 'application/json', '.woff2': 'font/woff2' };

(async () => {
  let address = process.argv[4], server;
  if (!address) {
    server = http.createServer((q, a) => { const f = path.join(__dirname, path.normalize(decodeURIComponent(q.url.split('?')[0])).replace(/^\/$/, '/index.html'));
      fs.readFile(f, (err, b) => { a.writeHead(err ? 404 : 200, { 'Content-Type': types[path.extname(f)] || 'application/octet-stream' }); a.end(err ? '' : b); }); });
    await new Promise(r => server.listen(0, '127.0.0.1', r)); address = `http://127.0.0.1:${server.address().port}/index.html`;
  }
  const started = Date.now(), pages = await Promise.all(Array.from({ length: JOBS }, () => browser(address)));
  let status = 0, slowest = 0;
  try {
    // Each solution in a page of its own
    const looks = ['sheet', 'classic']; await pages[0].open('auto=0');
    const sets = await pages[0].run(`[...document.getElementById('set').options].map(o => o.textContent)`), fresh = {}, todo = looks.flatMap(l => sets.map((_, k) => [l, k]));
    await Promise.all(pages.map(async p => { for (let t; (t = todo.shift());) { await p.open(`set=${t[1]}&look=${t[0]}&auto=0`); fresh[t] = { ...await p.run('watched.look()'), ...await p.run('watched.words()') }; } }));
    for (const [k, f] of Object.entries(fresh)) if (!(f.part > 0.03)) { console.log(`FAILED  ${k}: no surface in a fresh page`); status = 1; }
    console.log(`${sets.length} solutions in 2 looks: the surface takes ${Math.min(...Object.values(fresh).map(f => 100 * f.part)).toFixed(0)} to ${Math.max(...Object.values(fresh).map(f => 100 * f.part)).toFixed(0)}% of the canvas`);

    const totals = { changes: 0, asked: 0, compared: 0, failed: 0, lost: 0, cut: 0 }, pairs = new Set();
    await Promise.all(pages.map(async (p, job) => {
      let s = (seed * 7919 + job * 104729) >>> 0; const rnd = n => { s = (Math.imul(s, 1664525) + 1013904223) >>> 0; return Math.floor(s / 4294967296 * n); };
      let look = looks[job % 2], at = rnd(sets.length), log = [];
      const begin = async () => { await p.open(`set=${at}&look=${look}`); log = [`open ${at} ${look}`]; };
      await begin();
      while (totals.changes < changes) {
        // Half of the time the surface stands still, as it does after a click; then the picture must be that of a fresh page
        const still = rnd(2) === 0, quick = rnd(3) > 0, hops = quick ? 2 + rnd(4) : 1;
        log = log.slice(-6); await p.run(`watched.slow = ${[0, 80, 600][rnd(3)]}; watched.set('auto', ${!still})`);
        const extra = rnd(6);
        if (extra === 0) { look = looks[1 - looks.indexOf(look)]; await p.run(`watched.set('look', '${look}')`); log.push(look); }
        if (extra === 1) { await p.run(`watched.wheel(-300); watched.wheel(-300)`); log.push('zoom'); await p.run(`watched.set('auto', ${!still})`); }
        if (extra === 2) { await p.run(`watched.set('mode', ${rnd(4)}); watched.set('relief', ${1 + rnd(9)})`); log.push('height'); }
        if (extra === 3 && totals.lost < changes / 20) { totals.lost++; log.push('lost context'); await p.run(`(async () => { const e = watched.gl.getExtension('WEBGL_lose_context'); e.loseContext(); await new Promise(r => setTimeout(r, 50)); e.restoreContext(); await new Promise(r => setTimeout(r, 50)); })()`); }
        // A file that does not arrive leaves the page with the solution it had, and the control says so
        if (extra === 4) { totals.cut++; const back = await p.run(`(async () => { watched.fail = true; watched.set('set', ${(at + 1) % sets.length}); await new Promise(r => setTimeout(r, 900)); watched.fail = false; return +document.getElementById('set').value; })()`); log.push('no network'); if (back !== at) { totals.failed++; status = 1; console.log(`FAILED  ${log.join(', ')}: the control stands at ${back}`); } }
        for (let h = 0; h < hops; h++) {
          // A pair that has not been tried, as long as there is one
          const other = sets.map((_, k) => k).filter(k => k !== at), open = other.filter(k => !pairs.has(at + '>' + k)), to = (open.length ? open : other)[rnd((open.length ? open : other).length)], pause = [0, 0, 30, 200][rnd(4)]; pairs.add(at + '>' + to); at = to; totals.changes++;
          await p.run(`watched.set('set', ${to})`); log.push(to); if (pause && h < hops - 1) { await sleep(pause); log.push(pause + ' ms'); }
          if (h < hops - 1 && rnd(8) === 0) { await p.run('watched.wheel(-200)'); log.push('wheel'); if (!still) await p.run(`watched.set('auto', true)`); }
        }
        // At rest: every file has come, and the page had time to draw
        const want = fresh[[look, at]]; let w; for (let i = 0; i < 2400; i++) { w = await p.run('watched.words()'); if (!w.loading) break; await sleep(25); } await sleep(250);
        w = await p.run('watched.words()'); const t0 = Date.now(), seen = await p.run('watched.look()'); slowest = Math.max(slowest, Date.now() - t0); const errors = await p.run('watched.errors.splice(0)'), wrong = [];
        totals.asked++;
        if (!seen.frame) wrong.push('no frame is drawn'); else if (!(seen.part > 0.5 * want.part)) wrong.push(`the surface takes ${(100 * seen.part).toFixed(1)}% of the canvas, not ${(100 * want.part).toFixed(1)}%`);
        if (w.title !== want.title || w.chosen !== sets[at]) wrong.push(`the title is “${w.title}”`);
        if (w.caps !== want.caps || w.about !== want.about) wrong.push('the words are those of another solution');
        if (still && seen.frame) { totals.compared++; const d = differ(seen.small, want.small); if (d > 0.02) wrong.push(`${(100 * d).toFixed(0)}% of the picture differs from a fresh page`); }
        for (const e of new Set(errors)) wrong.push(e);
        if (wrong.length) { totals.failed++; status = 1; console.log(`FAILED  ${log.join(', ')}${still ? '' : ', turning'}: ${wrong.join('; ')}`); await begin(); }
      }
    }));
    console.log(`${totals.changes} changes (${pairs.size} of ${sets.length * (sets.length - 1)} pairs, ${totals.lost} lost contexts, ${totals.cut} times no network), asked ${totals.asked} times, ${totals.compared} of them against a fresh page: ${totals.failed} failed. The slowest frame took ${(slowest / 1000).toFixed(1)} s.  ${((Date.now() - started) / 1000).toFixed(0)} s`);
  } finally { await Promise.all(pages.map(p => p.close())); server?.close(); }
  process.exit(status);
})().catch(err => { console.error(err); process.exit(1); });
