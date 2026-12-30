import sys, time, numpy as np
A = sys.argv[1]; E = sys.argv[2]
sys.path.insert(0, A); from atlas2 import *
sys.argv[1] = E; sys.path.insert(0, E); import seeds
from multiprocessing import Pool
ic = (0.0, 1.8518); wseed = (0j, 1.071822516416917, 1.710337353176786)
g0 = np.arange(-40, 40.1, 1.0); TPI = (g0[:, None] + 1j*g0[None]).ravel()
rng = np.random.default_rng(0); ZW = rng.uniform(-30, 30, 20000) + 1j*rng.uniform(-30, 30, 20000)
def job(a):
    t = time.time()
    if a[0] == 'tree':
        out, m, T = seeds.tree(a[1]); return (a, out, m, 0, 0, time.time()-t, np.nan)
    prob, kernel, g = a
    if prob == 'wp': ch, C, Rr, SK = grow2(30, wseed, 0.0, kernel, g=g, exact=wp); Z = ZW
    else:            ch, C, Rr, SK = grow2(40, (0j, ic[0], ic[1]), 1.0, kernel, g=g); Z = TPI
    out, own, rat = evaluate(ch, C, Rr, Z, 1.15)
    return (a, out, len(ch), int(SK.sum()), max(c.depth for c in ch), time.time()-t, max(c.gerr for c in ch))
if __name__ == '__main__':
    jobs = [('tree', ('pade', .3, 1, 40, ic, 30)), ('tree', ('pade', .3, 2, 40, ic, 30))]
    jobs += [(p, k, g) for p in ('wp', 'pi') for k in ('pade', 'tau') for g in (0.5, 0.6, 0.75)]
    with Pool(8) as p: R = p.map(job, jobs, chunksize=1)
    ref = R[0][1]; left = TPI.real < 0; ex = wp(ZW)
    rel = lambda a, b: np.abs(a-b)/np.maximum(1, np.minimum(np.abs(a), np.abs(b)))
    q = lambda x: "  ".join(f"{np.nanquantile(x, p):.0e}" for p in (.5, .99, 1.0))
    print("Weierstrass P, box 60x60 (~560 poles), exact reference.   error quantiles: 50% 99% max")
    for a, out, n, nsk, dep, t, ge in R:
        if a[0] == 'wp':
            e = rel(out, ex); print(f"  valley-skeleton atlas {a[1]:4s} germ<= {a[2]:4.2f}R: charts {n:5d} ({n/560:4.1f}/pole; {nsk} skeleton) depth<= {dep:3d} {t:4.0f}s | field error {q(e)} | worst germ error {ge:.0e} | uncovered {np.isnan(e).mean()*100:.2f}%")
    print("Painleve I, u(0)=0, u'(0)=1.8518, box 80x80, vs reference (random tree, step 0.3, seed 1)")
    print(f"  {'method':42s} {'nodes':>6s} {'depth':>5s} {'time':>5s} | median diff | off by >1e-6: all / left / right | uncovered")
    for a, out, n, nsk, dep, t, ge in R[1:]:
        if a[0] == 'wp': continue
        d = rel(out, ref); name = f"random tree step {a[1][1]} seed {a[1][2]}" if a[0] == 'tree' else f"valley-skeleton atlas {a[1]} germ<= {a[2]}R"
        print(f"  {name:42s} {n:6d} {dep:5d} {t:4.0f}s | {np.nanmedian(d):.0e} | {np.nanmean(d>1e-6)*100:5.2f}% / {np.nanmean(d[left]>1e-6)*100:5.2f}% / {np.nanmean(d[~left]>1e-6)*100:5.2f}% | {np.isnan(d).mean()*100:.2f}%" + (f"   ({nsk} skeleton)" if nsk else ""))
    P = {a: out for a, out, *_ in R if a[0] == 'pi'}
    d = rel(P[('pi', 'pade', 0.5)], P[('pi', 'tau', 0.6)]); e = rel(P[('pi', 'pade', 0.5)], ref)
    print(f"  self-check without a reference: pade-0.5 atlas vs tau-0.6 atlas disagree by >1e-6 on {np.nanmean(d>1e-6)*100:.2f}% of points; pade-0.5 is truly off on {np.nanmean(e>1e-6)*100:.2f}%")
