"""Mutations of the estimator, the read domain and the flags against the whole of test/approximants.
Usage, from the repository root: python3 research/evidence/c3/tails/mutate.py [index ...]"""
import subprocess, shutil, os, re, sys, tempfile, concurrent.futures as F
tmp = tempfile.mkdtemp()
CODE = '''
include(ARGS[1]); using Test
t = read(joinpath(ARGS[2], "runtests.jl"), String)
t = replace(t, "include(\\"" => "include(\\"" * ARGS[2] * "/")
t = replace(t, "using Test, PadeTaylor" => "using Test, Main.PadeTaylor")
@testset failfast=true "m" begin; include_string(Main, t); end'''
root=os.getcwd()
M=[
("build","# ","# ","BASELINE"),
("tail","y[j + 1] + β * (hi + 1 - j), ref","y[j + 1], ref","the forecast is the last contact, not the line at N+1"),
("tail","for k in lo:mid\n            y[k + 1] - y[l + 1] > β * (k - l) && (l = k)\n        end\n","","the left contact is the last term, not the highest line"),
("tail","return j < 0 ? (zero(S), zero(S)) : (S(Inf), S(Inf))","return zero(S), zero(S)","no unbounded tail: a late jet has none"),
("tail","        g = min(2g, (hi + 2) ÷ 2)","        return zero(S), zero(S)","an empty half window counts as the end"),
("tail","const GAP = 5","const GAP = 3","three orders instead of five"),
("tail","        if 2L == k + 1 && !iszero(A[b + LB + 1])","        if false","the entries [j+o+1/j] are missed"),
("tail","const SPREAD = 10","const SPREAD = 10^12","spurious pairs count as progress"),
("tail","found = 2L <= k && (L > 0 || o >= 0)","found = 2L <= k","the zero function counts as an entry"),
("tail","    return best, N - age, c, L","    return best, N + 1, c, L","an unsound last entry forgets the residuals"),
("tail","y[k + 1] = _level(v[k + 1], b * k - ref)\n    end\nend","y[k + 1] = _level(v[k + 1], -ref)\n    end\nend","levels without the depth, generic fields"),
("tail","Float64(e - 1023 + b * k - ref)","Float64(e - 1023 + b * k)","levels without the reference, Float64"),
("tail","        if 0 < a[k] <= tol * x[k]","        if false","faint terms stay in the equations"),
("profile","S(SAFETY) * size * sound","S(SAFETY) * size","Padé tail without the second denominator"),
("profile","                if gap > max(a, 10noise)","                if false","a broken recurrence is believed"),
("profile","                a = max(a, 3gap) + noise","                a = a","no rounding of the Padé equations"),
("profile","max(value, e * origin)","value","rounding of the neighbours of the centre"),
("profile","_forecast!(y, ws.record, N + H, b, S)","_forecast!(y, ws.q, N + H, b, S)","tau continues its rounding noise"),
("profile","_horner(p.q, p.n, float(t), Val(1))","_horner(p.q, p.n, complex(abs(float(t))), Val(1))","the profile sees only |t|"),
("profile","min(q, oftype(q, p.sound))","q","a spurious factor divides the tail"),
("build","    if dropped\n","    if false\n","the numerator loses the faint terms"),
("build","b = _fixed(T) ? 0 : _balance(ws.data, N)","b = 0","no balance"),
("domains","rest = 1 - _power(x, K) *","rest = one(x) - zero(x) *","disc: no remainder of the reciprocal"),
("domains","    rest *= u\n","    rest = zero(rest)\n","ray: chord without the curvature"),
("domains","        iszero(fall) || v[1] + (v[2] + v[3] * g) * g * (1 + fall / rate) <= tol || return :unknown\n","","ray: an endpoint decides without monotonicity"),
("domains","    return iszero(top) ? x : x + k * top / (p.base + top)","    return oftype(x, 1000)","ray: the rounding terms grow without limit"),
("domains","    if L > 0\n","    if false\n","ray: every cell counts as increasing"),
("domains","v, false) == r","v, false) >= r / 2","in: boundary off by two"),
("domains","            _assemble(p, x, y) <= tol && (state = :inside)","","ray: a crossing is not checked at the point"),
("roots","_beyond(a, x, size) = !(10a.profile(x) < size)","_beyond(a, x, size) = false","no pole is extrapolated"),
("roots","        err += 10δ * inv(ρ)^(k - 1) / (k * c)\n","","location error without truncation"),
("roots","< 2ρ, mates)","< 0ρ, mates)","close simple poles are not uncertain"),
("roots","        arithmetic += e.roundoff * _jet_shift(a, H, r)\n","","rounding of the jet does not move zeros of tau"),
("roots","&& k == 1 && !(10err < ρ)","&& false","a simple pole may stand for a double one"),
("roots","    loose = poles[map(!_trusted, features)]","    loose = poles","located poles may form a cut"),
("roots","            hint = false\n","            hint = true\n","every cut is extrapolated"),
("radius","        S(R) * (abs(float(u[j + 1]))","        (abs(float(u[j + 1]))","unresolved radius not scaled by R"),
("evaluate","            x = x * j / R\n","            x = x * j\n","no 1/R^k on derivatives"),
]
def run(i):
    f,a,b,l=M[i]; d=f"{tmp}/{i}"; shutil.rmtree(d,ignore_errors=True); shutil.copytree(root+"/src",d+"/src")
    p=f"{d}/src/approximants/{f}.jl"; s=open(p).read()
    if l!="BASELINE" and s.count(a)!=1: return i,l,f"BAD count {s.count(a)}"
    open(p,"w").write(s.replace(a,b))
    r=subprocess.run(["scripts/cap","julia","--project=.","--startup-file=no","-e",CODE,d+"/src/PadeTaylor.jl",root+"/test/approximants"],capture_output=True,text=True)
    o=r.stdout+r.stderr
    if r.returncode==0: return i,l,"*** SURVIVED"
    m=re.search(r"^(.*): (Test Failed|Error During Test) at (\S+)",o,re.M)
    return i,l,"killed: "+(f"{m[1]} [{m[2]}] {os.path.basename(m[3])}" if m else "NO TEST LINE "+o[:300].replace("\n"," "))
sel=[int(x) for x in sys.argv[1:]] or range(len(M))
with F.ThreadPoolExecutor(6) as ex:
    for i,l,r in ex.map(run,sel): print(i,l,"->",r,flush=True)

shutil.rmtree(tmp)
