import sys, time, numpy as np
A = sys.argv[1]; E = sys.argv[2]
sys.path.insert(0, A); from atlas import *
sys.argv[1] = E; sys.path.insert(0, E); import seeds
from multiprocessing import Pool
ic = (0.0, 1.8518)
g0 = np.arange(-40, 40.1, 1.0); TPI = (g0[:, None] + 1j*g0[None]).ravel()
def job(a):
    if a[0] == 'tree':
        out, m, T = seeds.tree(a[1]); return (a, out, None, None, None)
    kernel, g, src = a
    r = grow(40, (0j, ic[0], ic[1]), 1.0, kernel, g=g, source=src); ch, C, Rr = r[0], r[1], r[2]
    out, own, rat = evaluate(ch, C, Rr, TPI, 1.15)
    P = np.concatenate([c.c + c.R*c.poles if hasattr(c, 'c') else c.poles for c in ch if len(c.poles)]) if False else None
    return (a, out, rat, np.array(C), np.array(Rr))
if __name__ == '__main__':
    jobs = [('tree', ('pade', .3, 1, 40, ic, 30)), ('pade', 0.5, 'shallowest'), ('tau', 0.5, 'shallowest'), ('pade', 0.4, 'shallowest')]
    with Pool(4) as p: R = p.map(job, jobs, chunksize=1)
    ref = R[0][1]
    rel = lambda a, b: np.abs(a-b)/np.maximum(1, np.minimum(np.abs(a), np.abs(b)))
    ang = np.angle(TPI); sect = np.round(ang/(2*np.pi/5)).astype(int) % 5     # five 72-degree sectors centred on arg = 0, 72, 144, 216, 288
    rad = np.abs(TPI)
    for a, out, rat, C, Rr in R[1:]:
        d = rel(out, ref); nan = np.isnan(d); bad = d > 1e-6
        print(f"\n{a}: charts {len(C)}, uncovered {nan.mean()*100:.2f}%, off by >1e-6 {np.nanmean(bad)*100:.2f}% of covered")
        print("  by 72-degree sector (centre angle): " + "  ".join(f"{k*72:3d}deg unc {nan[sect==k].mean()*100:5.1f}% bad {np.nanmean(bad[sect==k])*100:5.2f}%" for k in range(5)))
        print("  by radius: " + "  ".join(f"|z| {lo}-{hi}: unc {nan[(rad>=lo)&(rad<hi)].mean()*100:5.1f}% bad {np.nanmean(bad[(rad>=lo)&(rad<hi)])*100:5.2f}%" for lo, hi in ((0,10),(10,20),(20,30),(30,40),(40,57))))
        ok = ~nan
        print("  by depth of the point inside its chart (|z-c|/R): " + "  ".join(f"{lo}-{hi}: {ok[(rat>=lo)&(rat<hi)].sum():5d} pts, bad {np.mean(bad[ok&(rat>=lo)&(rat<hi)])*100:5.2f}%" for lo, hi in ((0,.5),(.5,.8),(.8,1.0),(1.0,1.16))))
        print("  by |u| at the point: " + "  ".join(f"{lo:g}-{hi:g}: {(ok&(np.abs(ref)>=lo)&(np.abs(ref)<hi)).sum():5d} pts, bad {np.mean(bad[ok&(np.abs(ref)>=lo)&(np.abs(ref)<hi)])*100:5.2f}%" for lo, hi in ((0,3),(3,30),(30,1e9))))
        # chart radii where the front is: is R large (smooth region) in the uncovered part?
        if nan.mean() > 0.05:
            zc = TPI[nan]; print(f"  uncovered points: real part range [{zc.real.min():.0f},{zc.real.max():.0f}], imag [{zc.imag.min():.0f},{zc.imag.max():.0f}], |ref u| median there {np.median(np.abs(ref[nan])):.2f} (elsewhere {np.median(np.abs(ref[~nan])):.2f})")
            # nearest chart to a few uncovered points and its radius
            for z in zc[:: max(1, len(zc)//6)][:6]:
                j = np.argmin(np.abs(C - z)); print(f"    uncovered z={z:.0f}: nearest chart centre {C[j]:.2f}, R={Rr[j]:.2f}, distance/R={abs(C[j]-z)/Rr[j]:.2f}")
