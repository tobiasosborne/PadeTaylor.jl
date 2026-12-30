import sys, time, numpy as np
A = sys.argv[1]; E = sys.argv[2]
sys.path.insert(0, A); from atlas import *
sys.argv[1] = E; sys.path.insert(0, E); import seeds
from multiprocessing import Pool
ic = (0.0, 1.8518)
def job(a):
    kind = a[0]
    if kind == 'tree':
        t = time.time(); out, m, T = seeds.tree(a[1]); return ('tree', a[1], out, m, T, time.time()-t, None)
    _, kernel, g, source = a
    t = time.time(); ch, C, Rr = grow(40, (0j, ic[0], ic[1]), 1.0, kernel, g=g, source=source)
    g0 = np.arange(-40, 40.1, 1.0); T = (g0[:, None] + 1j*g0[None]).ravel()
    out, own, rat = evaluate(ch, C, Rr, T, 1.15)
    return ('atlas', (kernel, g, source), out, len(ch), T, time.time()-t, max(c.depth for c in ch))
if __name__ == '__main__':
    jobs = [('tree', ('pade', .3, 1, 40, ic, 30)), ('tree', ('pade', .3, 2, 40, ic, 30)),
            ('atlas', 'pade', 0.5, 'shallowest'), ('atlas', 'pade', 0.4, 'shallowest'),
            ('atlas', 'tau', 0.5, 'shallowest'), ('atlas', 'tau', 0.4, 'shallowest'),
            ('atlas', 'tau', 0.5, 'deepest'), ('atlas', 'pade', 0.4, 'deepest')]
    with Pool(8) as p: R = p.map(job, jobs, chunksize=1)
    ref, T = R[0][2], R[0][4]; left = T.real < 0
    rel = lambda a, b: np.abs(a-b)/np.maximum(1, np.minimum(np.abs(a), np.abs(b)))
    print(f"{'method':44s} {'nodes':>6s} {'depth':>5s} {'time':>5s} | vs reference: median, share of points off by >1e-6 (all / left / right), uncovered")
    for r in R[1:]:
        d = rel(r[2], ref); name = f"random tree step {r[1][1]} seed {r[1][2]}" if r[0] == 'tree' else f"atlas front {r[1][0]} germ<= {r[1][1]}R {r[1][2]}"
        print(f"{name:44s} {r[3]:6d} {str(r[6] or ''):>5s} {r[5]:4.0f}s | {np.nanmedian(d):.0e}   {np.nanmean(d>1e-6)*100:5.1f}% / {np.nanmean(d[left]>1e-6)*100:5.1f}% / {np.nanmean(d[~left]>1e-6)*100:5.1f}%   {np.isnan(d).mean()*100:.2f}%")
    A_ = {r[1]: r[2] for r in R if r[0] == 'atlas'}
    for a, b in ((('pade', 0.4, 'shallowest'), ('tau', 0.4, 'shallowest')), (('tau', 0.4, 'shallowest'), ('tau', 0.5, 'deepest'))):
        d = rel(A_[a], A_[b]); e = rel(A_[a], ref)
        print(f"two atlases {a} vs {b}: disagreement >1e-6 on {np.nanmean(d>1e-6)*100:.1f}% (true: {np.nanmean(e>1e-6)*100:.1f}%), median {np.nanmedian(d):.0e} (true {np.nanmedian(e):.0e})")
