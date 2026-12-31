"""Fresh mutations against the whole of test/approximants.
Usage, from the repository root: python3 research/evidence/c3/recheck/mutate.py [index ...]"""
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
("profile","_horner(p.q, p.n, float(t), Val(1))","_horner(p.q, p.n, complex(abs(float(t))), Val(1))","profile sees only |t|, not the direction"),
("profile","    p.projected && (a += _normpoly(p.projection, p.order, r))\n","","projected coefficients not charged"),
("profile","            missed && (v[k + 1] = zero(eltype(v)))\n","","projection recorded, not applied"),
("profile","if level <= sqrt(tol.rank) * localmax","if level <= 1.0e4 * sqrt(tol.rank) * localmax","lattice threshold 1e4 looser"),
("domains","    _zero_inside(p, r) && return zero(r)\n","","disc radius ignores a pole inside"),
("roots","    _limit_extrapolation!(results, a, tol)\n","","no flag beyond the first obstruction"),
("domains","    return _segment(p, d.tolerance, t / r, r) == r","    return _segment(p, d.tolerance, t / r, r) >= r / 2","in: boundary off by two"),
("domains"," - _bend(p, hi) * (hi - lo)^2 / 8","","ray: chord without curvature remainder"),
("domains","_assemble(parts, lower) <= tol && return hi","_assemble(parts, lower) <= 2tol && return hi","ray: twice the tolerance"),
("roots","            uncertain = true\n        end\n        push!(results, _feature","            uncertain = false\n        end\n        push!(results, _feature","close simple pair not flagged"),
("roots","    return arithmetic + amplitude\nend","    return arithmetic\nend","location uncertainty without truncation"),
("roots","            width = max(width, info.uncertainty)\n            distance = info.distance","            distance = 2info.distance","cut endpoint at twice the distance"),
("roots","        width = distance / sqrt(S(a.order + 1))","        width = zero(S)","cut endpoint without uncertainty"),
("profile","            a = hypot(a, _two_mode(u, N, b, stride, tol))","            a = a","Taylor: no two-mode term"),
("profile","        denom = _factorial_decay_safe(u, N) ? 3 : 1","        denom = 1","tau: no entire-input term"),
("profile","    den = p.base * _normpoly(p.q, p.n, r)","    den = zero(p.base)","Padé: no denominator rounding"),
("radius","        S(R) * (abs(float(u[j + 1]))","        (abs(float(u[j + 1]))","unresolved radius not scaled by R"),
("build","n = j - 1 - d","n = max(j - 2 - d, 0)","denominator degree off by one"),
("build","j, cond = _dependence!(ws, m, n, tol)","j, cond = _dependence!(ws, n, m, tol)","swap m and n"),
("build","return m, n, d, cond","return m, n, 0, cond","defect never reported"),
("build","m -= d\n","m -= 0\n","keep the stripped power in the numerator"),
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
