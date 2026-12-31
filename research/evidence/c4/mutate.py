"""Mutation test of the geometry suite.

    scripts/cap python3 research/evidence/c4/mutate.py [NAME ...]

Each mutation is one small change to a copy of the package outside this checkout. A file of
`test/geometry` has to fail on it, in bounded time. Prints the first test that did. Seven run
at a time.
"""
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parents[3]

# name: (file, text, replacement)
MUTATIONS = {
    "none (control)": ("cover.jl", "s == -1 && return false", "s == -1 && return false"),
    "touching counts as inside, exact stage": ("cover.jl", "return !any(n -> !oncircle(v, n) && side(f, p, discs[n]) < 0", "return !any(n -> !oncircle(v, n) && side(f, p, discs[n]) <= 0"),
    "touching counts as inside, after the filter": ("cover.jl", "side(f, p, discs[n]) < 0 && return false", "side(f, p, discs[n]) <= 0 && return false"),
    "touching counts as inside, when pruning": ("cover.jl", "_, f, p = locate(Exact(), cover, v, d)\n    return side(f, p, d) < 0", "_, f, p = locate(Exact(), cover, v, d)\n    return side(f, p, d) <= 0"),
    "no crossing where circles touch": ("predicates.jl", "if s == 0 && (σ < 0 || sgn(D) == 0)", "if s == 0"),
    "a doubtful crossing is judged by its placeholder": ("pieces.jl", "    st == YES || return st, p\n    return incone(p, ax, ay, direction(f, s.u), direction(f, s.v), s.reflex), p", "    st == NO && return st, p\n    return min(st, incone(p, ax, ay, direction(f, s.u), direction(f, s.v), s.reflex)), p"),
    "one end of every arc dropped": ("cover.jl", "for i in near, σ in (Int8(1), Int8(-1))", "for i in near, σ in (Int8(1),)"),
    "circles that cross nothing are not tested": ("cover.jl", "isexposed(cover, v, d, false, inside) && (cover.heads[k] = expose!(cover, cover.heads[k], v))\n        for", "false && (cover.heads[k] = expose!(cover, cover.heads[k], v))\n        for"),
    "first boundary piece not tested": ("cover.jl", "for m in 1:npieces(part), σ in branches", "for m in 2:npieces(part), σ in branches"),
    "first corner not tested": ("cover.jl", "for c in eachindex(parts), i in 1:ncorners(parts[c])", "for c in eachindex(parts), i in 2:ncorners(parts[c])"),
    "opening of a sector reversed": ("predicates.jl", "return reflex ? max(left, right) : min(left, right)", "return reflex ? min(left, right) : max(left, right)"),
    "arcs run clockwise": ("coverage.jl", "ExposedArc{F}(i, points[a], points[b], false)", "ExposedArc{F}(i, points[b], points[a], false)"),
    "error bound of the filter too small": ("numbers.jl", "const HALF_ULP = 2.0^-53", "const HALF_ULP = 2.0^-57"),
    "sign of a surd from the wrong term": ("numbers.jl", "return Int8(sa * sgn(square(p.a) - square(p.b) * p.d))", "return Int8(sb * sgn(square(p.a) - square(p.b) * p.d))"),
    "enclosures rounded inwards": ("numbers.jl", "Span(chop(lo, bits, fld), chop(hi, bits, cld), bits)", "Span(chop(lo, bits, cld), chop(hi, bits, fld), bits)"),
    "a gap between exposed points judged at its end": ("coverage.jl", "mod(turns[k] + gap / 2, 4)", "mod(turns[k] + 2 * gap, 4)"),
    "gain: nearest points of circles skipped": ("cover.jl", "v = Vertex(NEAR, i)\n            isexposed(cover, v, d, true, inside) && return v", "v = Vertex(NEAR, i)\n            false && return v"),
    "ellipse: far circles skipped too early": ("cover.jl", "square(B + R)) > 0 && return true", "square(B)) > 0 && return true"),
    "deep inside a box: slack forgotten and one side": ("cover.jl", "&& r.y0 + slack < q.y0 &&", "&&"),
    "later of equals owns, in a cell": ("index.jl", "better = δ < best\n", "better = δ <= best\n"),
    "later of equals owns, across levels": ("index.jl", "better = (δ < best) | ((δ == best) & (i < id))", "better = (δ < best) | ((δ == best) & (i > id))"),
    "last column of cells left out": ("index.jl", "while ix <= ix1\n        iy = cellof(y0, inv)\n        while iy <= iy1\n            f(cell!", "while ix < ix1\n        iy = cellof(y0, inv)\n        while iy <= iy1\n            f(cell!"),
    "cells not linked to a new coarser one": ("index.jl", "first && relink!(index, id)", "first && nothing"),
    "neighbours: a disc found in no other cell is skipped": ("index.jl", "< 1 - 2.0^-40)) | (notlowest", "< 2 - 2.0^-40)) | (notlowest"),
    "a deletion moves the last record": ("index.jl", "copyto!(index.records, k, index.records, k + 1, c.offset + c.len - k)", "index.records[k] = index.records[c.offset + c.len]"),
    "points on the edge owned without exact test": ("index.jl", "return owner_at_edge(index, x, y)\nend", "return id\nend"),
    "bounding box of a sector from its corners": ("cover.jl", "inopening(s, d) && push!(zs, c + R * d)", "false && push!(zs, c + R * d)"),
    "inversion: exterior and disc confused": ("coordinates.jl", "return m > 0 ? DiscExterior(c, r) : Disc(c, r)", "return m > 0 ? Disc(c, r) : DiscExterior(c, r)"),
    # Added in review.
    "filter: rounding constant halved": ("numbers.jl", "const HALF_ULP = 2.0^-53", "const HALF_ULP = 2.0^-54"),
    "filter: an error term of the product dropped": ("numbers.jl", "abs(a.v) * b.e + abs(b.v) * a.e + a.e * b.e", "abs(a.v) * b.e + a.e * b.e"),
    "filter: error of the square root halved": ("numbers.jl", "return rounded(s, a.e / s)", "return rounded(s, a.e / (2 * s))"),
    "filter: a difference of coordinates taken as exact": ("predicates.jl", "return scaled(Approx(d, HALF_ULP * abs(d)), s)", "return scaled(Approx(d, 0.0), s)"),
    "filter: a converted rational taken as exact": ("predicates.jl", "return Approx(v, (abs(v) * 2 * HALF_ULP + TINY) * INFLATE)", "return Approx(v, 0.0)"),
    "surd: no sign when the rational part is 0": ("numbers.jl", "    sa == 0 && return sb\n", "    sa == 0 && return Int8(0)\n"),
    "surd: root of 0 counted": ("numbers.jl", "sb = sd == 0 ? Int8(0) : sgn(p.b)", "sb = sgn(p.b)"),
    "sector: outer arc not in the sector": ("predicates.jl", "    far = isnonpos(side(f, p, s.apex, s.outer))\n    far == NO", "    far = isneg(side(f, p, s.apex, s.outer))\n    far == NO"),
    "sector: inner arc not in the sector": ("predicates.jl", "near = s.inner === nothing ? YES : isnonneg(side(f, p, s.apex, s.inner))\n    ax, ay", "near = s.inner === nothing ? YES : isneg(-side(f, p, s.apex, s.inner))\n    ax, ay"),
    "union: only the first part asked": ("cover.jl", "        s = max(s, contains(f, p, part)::Int8)\n        s == YES && return YES\n    end\n    return s\nend\n\n\"\"\"\nWhether the test", "        s = max(s, contains(f, p, part)::Int8)\n        return s\n    end\n    return s\nend\n\n\"\"\"\nWhether the test"),
    "a part without area dropped while exposed": ("cover.jl", "isthin(cover.parts[c]) && cover.exposedin[c] == 0 && switchoff!", "isthin(cover.parts[c]) && cover.exposedin[c] <= 1 && switchoff!"),
    "index: cells of a tiny negative number and of 0 confused": ("index.jl", "return floor(y) + 0.0 - ((y == 0) & (x < 0))", "return floor(y) + 0.0"),
    "index: rounding of the centres ignored": ("index.jl", "blur(::DiscIndex, size::Float64) = 2.0^-52 * size", "blur(::DiscIndex, size::Float64) = 0.0"),
    "index: no margin at the edge of a disc": ("index.jl", "const DEPTH_MARGIN = 2.0^-48", "const DEPTH_MARGIN = 2.0^-54"),
    "index: hull not rounded outwards": ("index.jl", "prevfloat(prevfloat(x - r)), nextfloat(nextfloat(x + r)),", "x - r, x + r,"),
    "index: old children kept by a new level between": ("index.jl", "index.cells[c] = with(cell; child = Int32(0))\n", "index.cells[c] = cell\n"),
    "index: a deletion leaves a record": ("index.jl", "store!(index, id, with(c; len = c.len - Int32(1)))\n            break", "store!(index, id, with(c; len = c.len - Int32(id % 2)))\n            break"),
    "gain: first probe skipped": ("cover.jl", "for m in 1:nprobes(part)\n            v = Vertex(PROBE, 0", "for m in 2:nprobes(part)\n            v = Vertex(PROBE, 0"),
    "gain: a point on the circle pruned as inside": ("cover.jl", "gated && side(f, p, candidate) >= 0 && return false", "gated && side(f, p, candidate) > 0 && return false"),
    "a circle crosses itself": ("predicates.jl", "if s == 0 && (σ < 0 || sgn(D) == 0)", "if s == 0 && σ < 0"),
    "BigFloat read at the ambient precision": ("numbers.jl", "    s, e, d = Base.decompose(x) # x = s·2^e / d with d = ±1\n", "    return Exact64(x); s, e, d = Base.decompose(x)\n"),
    "rational rounded at the ambient precision": ("numbers.jl", "    iszero(q) && return 0.0\n    k = 64", "    return Float64(q)\n    k = 64"),
    "box of a sector: slack without the apex": ("recttree.jl", "abs(y1), size) + TINY", "abs(y1)) + TINY"),
}


# The checkout may change while this runs.
SNAPSHOT = tempfile.TemporaryDirectory(prefix="snapshot-")
HERE = pathlib.Path(SNAPSHOT.name)
for part in ("src", "test"):
    shutil.copytree(ROOT / part, HERE / part)
shutil.copy(ROOT / "Project.toml", HERE)


def source(name):
    return (HERE / "src" / "geometry" / name).read_text()


FILES = ("numbers", "degeneracies", "index", "domains", "cover", "covariance", "coordinates")
SUITE = """
using PadeTaylor, Test
@testset "geometry" begin
    include("test/geometry/oracles.jl")
    include("test/geometry/families.jl")
    include("test/geometry/%s.jl")
end
"""
LIMIT = 150  # seconds for one file; the slowest takes about 60 s without stored compiled code


def run(name):
    file, old, new = MUTATIONS[name]
    text = source(file)
    if text.count(old) != 1:
        return name, file, f"NOT APPLICABLE: found {text.count(old)} times"
    late = []
    with tempfile.TemporaryDirectory(prefix="mutant-") as place:
        copy = pathlib.Path(place) / "PadeTaylor"
        for part in ("src", "test"):
            shutil.copytree(HERE / part, copy / part)
        shutil.copy(HERE / "Project.toml", copy)
        (copy / "src" / "geometry" / file).write_text(text.replace(old, new))
        # Nothing is gained by storing compiled code for a copy that runs once.
        (copy / "src" / "geometry" / "precompile.jl").write_text("")
        for part in FILES:
            try:
                done = subprocess.run(
                    ["julia", "--startup-file=no", "-t4", f"--project={copy}", "-e", SUITE % part],
                    cwd=copy, capture_output=True, text=True, timeout=LIMIT)
            except subprocess.TimeoutExpired:
                late.append(part)
                continue
            if done.returncode == 0:
                continue
            log = done.stdout + done.stderr
            first = re.search(r"^(.+?): (?:Test Failed|Error During Test) at (\S+?):(\d+)", log, re.M)
            failed = len(re.findall(r"(?:Test Failed|Error During Test) at", log))
            where = f"{first[1]} ({pathlib.Path(first[2]).name}:{first[3]})" if first else log[-300:]
            return name, file, f"{where}, {failed} failures" + (f"; no end in {late}" if late else "")
    # A suite that does not end has not caught anything.
    return name, file, "SURVIVED" + (f"; no end in {late}" if late else "")


names = sys.argv[1:] or list(MUTATIONS)
with ThreadPoolExecutor(7) as pool:
    for name, file, outcome in pool.map(run, names):
        print(f"{name} | {file} | {outcome}", flush=True)
