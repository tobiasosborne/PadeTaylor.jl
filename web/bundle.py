#!/usr/bin/env python3
"""Make one page out of the viewer and its data, which opens from disk without a server.

    python3 web/bundle.py [out.html]      # by default web/atlas.html
"""
import base64, pathlib, re, sys

here = pathlib.Path(__file__).resolve().parent
page = (here / "index.html").read_text()


def put(tag, text):
    global page
    assert page.count(tag) == 1, tag
    page = page.replace(tag, text)


def font(m):
    return "url(data:font/woff2;base64," + base64.b64encode((here / "design" / m[1]).read_bytes()).decode() + ")"


files = sorted(here.glob("data/*.json")) + sorted(here.glob("data/*.bin"))
assert files, "no data: run web/export.jl first"
data = "\n".join(f'<script type="application/octet-stream" data-file="{f.name}">{base64.b64encode(f.read_bytes()).decode()}</script>' for f in files)
out = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else here / "atlas.html"
# web/design is design/package: its tokens with the faces inside, its marks and its shaders
put('<link rel="stylesheet" href="design/tokens.css">', "<style>\n" + re.sub(r'url\("(fonts/[^"]+)"\)', font, (here / "design/tokens.css").read_text()) + "</style>")
for name in ("design/marks.js", "design/shaders/sea.js", "riemann.js", "atlas.js"):
    put(f'<script src="{name}"></script>', (data + "\n" if name == "atlas.js" else "") + "<script>\n" + (here / name).read_text() + "</script>")
out.write_text(page)
print(f"{out}: {out.stat().st_size / 1e6:.1f} MB, {len(files)} files inside")
