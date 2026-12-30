# Hypothesis from run5: the 1.15R evaluation radius is the culprit for both the inaccurate points and the stall.
# Test: evaluation radius close to the germination radius.
import sys, time, numpy as np
A = sys.argv[1]; E = sys.argv[2]
sys.path.insert(0, A); from atlas import *
sys.argv[1] = E; sys.path.insert(0, E); import seeds
from multiprocessing import Pool
ic = (0.0, 1.8518)
g0 = np.arange(-40, 40.1, 1.0); TPI = (g0[:, None] + 1j*g0[None]).ravel()
def job(a):
    t = time.time()
    if a[0] == 'tree':
        out, m, T = seeds.tree(a[1]); return (a, out, None, m, 0, time.time()-t)
    kernel, g, tr, src = a
    ch, C, Rr = grow(40, (0j, ic[0], ic[1]), 1.0, kernel, g=g, trust=tr, source=src)
    out, own, rat = evaluate(ch, C, Rr, TPI, tr)
    return (a, out, rat, len(ch), max(c.depth for c in ch), time.time()-t)
if __name__ == '__main__':
    jobs = [('tree', ('pade', .3, 1, 40, ic, 30)), ('tree', ('pade', .3, 2, 40, ic, 30)),
            ('pade', 0.5, 0.75, 'shallowest'), ('tau', 0.5, 0.75, 'shallowest'), ('pade', 0.5, 0.75, 'deepest'),
            ('pade', 0.4, 0.6, 'shallowest'), ('tau', 0.4, 0.6, 'shallowest'), ('tau', 0.6, 0.8, 'shallowest')]
    with Pool(8) as p: R = p.map(job, jobs, chunksize=1)
    ref = R[0][1]; left = TPI.real < 0
    rel = lambda a, b: np.abs(a-b)/np.maximum(1, np.minimum(np.abs(a), np.abs(b)))
    print(f"  {'method':52s} {'nodes':>6s} {'depth':>5s} {'time':>5s} | diff vs reference: median  99%  max | >1e-6 all/left/right | >1e-8 | uncovered")
    for a, out, rat, n, dep, t in R[1:]:
        d = rel(out, ref)
        name = f"random tree step {a[1][1]} seed {a[1][2]}" if a[0] == 'tree' else f"atlas {a[0]:4s} germ<= {a[1]}R, read<= {a[2]}R, {a[3]}"
        print(f"  {name:52s} {n:6d} {dep:5d} {t:4.0f}s | {np.nanmedian(d):.0e}  {np.nanquantile(d,.99):.0e}  {np.nanmax(d):.0e} | {np.nanmean(d>1e-6)*100:5.2f}% / {np.nanmean(d[left]>1e-6)*100:5.2f}% / {np.nanmean(d[~left]>1e-6)*100:5.2f}% | {np.nanmean(d>1e-8)*100:5.2f}% | {np.isnan(d).mean()*100:.2f}%")
    P = {a: out for a, out, *_ in R if a[0] != 'tree'}
    for x, y in ((('pade', 0.5, 0.75, 'shallowest'), ('tau', 0.5, 0.75, 'shallowest')), (('pade', 0.5, 0.75, 'shallowest'), ('pade', 0.5, 0.75, 'deepest')), (('pade', 0.4, 0.6, 'shallowest'), ('tau', 0.4, 0.6, 'shallowest'))):
        d = rel(P[x], P[y]); e = np.fmax(rel(P[x], ref), rel(P[y], ref))
        print(f"  two-atlas check {x} vs {y}: disagreement 50/99/max {np.nanmedian(d):.0e} {np.nanquantile(d,.99):.0e} {np.nanmax(d):.0e}; worse of the two true errors {np.nanmedian(e):.0e} {np.nanquantile(e,.99):.0e} {np.nanmax(e):.0e}")
