import sys, time, numpy as np
A = sys.argv[1]; E = sys.argv[2]
sys.path.insert(0, A); from atlas import *
q = lambda x: "  ".join(f"{np.quantile(x, p):.0e}" for p in (.5, .9, .99, 1.0))
print("== (1) Weierstrass P, L=30: is overlap disagreement an honest error signal?   quantiles 50% 90% 99% max")
seed = (0j, 1.071822516416917, 1.710337353176786); rng = np.random.default_rng(0)
Z = rng.uniform(-30, 30, 20000) + 1j*rng.uniform(-30, 30, 20000); ex = wp(Z)
res = {}
for kernel in ('pade', 'tau'):
    for source in ('deepest', 'shallowest'):
        ch, C, Rr = grow(30, seed, 0.0, kernel, g=0.6, exact=wp, source=source)
        ge = np.array([c.gerr for c in ch[1:]]); df = np.array([c.defect for c in ch[1:]]); df = df[np.isfinite(df)]
        out, own, rat = evaluate(ch, C, Rr, Z, 1.15); cov = np.isfinite(out)
        err = np.abs(out[cov]-ex[cov])/np.maximum(1, np.abs(ex[cov])); res[(kernel, source)] = out
        print(f"{kernel:4s} source={source:10s} charts {len(ch)} depth<= {max(c.depth for c in ch):3d} | true germ error: {q(ge)} | overlap defect: {q(df)} | field error: {q(err)}")
for kernel in ('pade', 'tau'):
    a, b = res[(kernel, 'deepest')], res[(kernel, 'shallowest')]; ok = np.isfinite(a) & np.isfinite(b)
    d = np.abs(a[ok]-b[ok])/np.maximum(1, np.abs(a[ok])); ea = np.abs(a[ok]-ex[ok])/np.maximum(1, np.abs(ex[ok]))
    print(f"{kernel:4s} two differently-built atlases: disagreement {q(d)}   vs true error {q(ea)}")

print("== (2) Painleve I, u(0)=0, u'(0)=1.8518, box [-40,40]^2, sampled on the integer grid")
sys.argv[1] = E; sys.path.insert(0, E); import seeds
from multiprocessing import Pool
ic = (0.0, 1.8518)
if __name__ == '__main__':
    t0 = time.time()
    with Pool(4) as p: R = p.map(seeds.tree, [('pade', .3, 1, 40, ic, 30), ('pade', .3, 2, 40, ic, 30), ('pade', .5, 1, 40, ic, 30), ('pade', .5, 2, 40, ic, 30)], chunksize=1)
    ref, T = R[0][0], R[0][2]; rel = lambda a, b: np.abs(a-b)/np.maximum(1, np.minimum(np.abs(a), np.abs(b)))
    left = T.real < 0
    rep = lambda name, n, d: print(f"{name:46s} {n:6d} | median {np.nanmedian(d):.0e}  >1e-6: {np.nanmean(d>1e-6)*100:5.1f}%  >1e-2: {np.nanmean(d>1e-2)*100:5.1f}% | left half {np.nanmean(d[left]>1e-6)*100:5.1f}%  right half {np.nanmean(d[~left]>1e-6)*100:5.1f}% | uncovered {np.isnan(d).mean()*100:.2f}%")
    print(f"{'method':46s} {'nodes':>6s} | difference from the reference (random tree, step 0.3, seed 1)")
    rep("random tree, step 0.3, seed 2", R[1][1], rel(R[1][0], ref))
    rep("random tree, step 0.5, seed 1", R[2][1], rel(R[2][0], ref))
    rep("random tree, step 0.5, seed 2", R[3][1], rel(R[3][0], ref))
    outs = {}
    for kernel, g, source in (('pade', 0.6, 'deepest'), ('pade', 0.6, 'shallowest'), ('tau', 0.6, 'shallowest'), ('tau', 0.8, 'shallowest')):
        t1 = time.time(); ch, C, Rr = grow(40, (0j, ic[0], ic[1]), 1.0, kernel, g=g, source=source); tb = time.time()-t1
        out, own, rat = evaluate(ch, C, Rr, T, 1.15); outs[(kernel, g, source)] = out
        rep(f"atlas front, {kernel}, germ<= {g}R, {source} ({tb:.0f}s)", len(ch), rel(out, ref))
        Rs = np.array([c.R for c in ch]); r = np.abs(C)
        print(f"      chart radius R by distance from origin: |z|<10: {np.median(Rs[r<10]):.2f}   20-30: {np.median(Rs[(r>20)&(r<30)]):.2f}   40-55: {np.median(Rs[(r>40)]):.2f}   depth<= {max(c.depth for c in ch)}")
    d = rel(outs[('pade', 0.6, 'shallowest')], outs[('tau', 0.6, 'shallowest')])
    rep("atlas pade vs atlas tau (independent kernels)", 0, d)
