# The atlas viewer

`index.html` draws a solution as a surface. It holds no picture. It fetches the charts of an atlas, evaluates them with
`atlas.js` as PadeTaylor.jl does, and reads the atlas again whenever the window moves.

There are two looks, and a control to change between them. The map sheet is the default: the modulus is the height, in steps of
one tint, and a red line runs where u is real. Its colours, faces, marks and shaders are those of `design/package`, which
`web/design` links to. The first look, with the phase as colour, is at `#look=classic`. The address also takes `set`, `x`, `y`,
`half`, `mode`, `color`, `up=0` (poles as trenches), `discs=1`, `cells=1` and `auto=0`.

    scripts/cap julia -t 12 --project=lib/Painleve web/export.jl pii_airy   # also pii_rational, piv_okamoto, piv_hermite
    scripts/cap julia -t 12 --project=. web/export.jl weierstrass
    scripts/cap julia -t 28 --project=. web/export.jl tritronquee           # ten minutes: its oracle is slow
    node web/check.js                       # the reads of atlas.js against those of Julia
    python3 -m http.server -d web           # then open http://localhost:8000
    python3 web/bundle.py                   # or: one file, web/atlas.html, that opens from disk
    web/publish                             # push the page and the data as the gh-pages branch

`export.jl` builds each atlas as its example in `examples/` does and writes three files to `web/data/`: the charts
(736 bytes for a chart of degree [20/20]), the stated and the true error on a 200 × 200 grid, and the poles, the
measured numbers and 200 reads that the page repeats to check itself. A solution is 0.1 to 1.6 MB.
