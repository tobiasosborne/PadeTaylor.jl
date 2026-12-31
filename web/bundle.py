#!/usr/bin/env python3
"""Make one page out of the viewer and its data, which opens from disk without a server.

    python3 web/bundle.py [out.html]      # by default web/atlas.html
"""
import base64, pathlib, sys

here = pathlib.Path(__file__).resolve().parent
page = (here / "index.html").read_text()
script = '<script src="atlas.js"></script>'
assert page.count(script) == 1
files = sorted(here.glob("data/*.json")) + sorted(here.glob("data/*.bin"))
assert files, "no data: run web/export.jl first"
data = "\n".join(f'<script type="application/octet-stream" data-file="{f.name}">{base64.b64encode(f.read_bytes()).decode()}</script>' for f in files)
out = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else here / "atlas.html"
out.write_text(page.replace(script, data + "\n<script>\n" + (here / "atlas.js").read_text() + "</script>"))
print(f"{out}: {out.stat().st_size / 1e6:.1f} MB, {len(files)} files inside")
