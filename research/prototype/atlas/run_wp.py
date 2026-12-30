import sys, time, numpy as np
sys.path.insert(0, sys.argv[1]); from atlas import *
seed = (0j, 1.071822516416917, 1.710337353176786)
rng = np.random.default_rng(0)
for L in (15, 30):
    Z = (rng.uniform(-L, L, 20000) + 1j*rng.uniform(-L, L, 20000)); ex = wp(Z)
    npoles = (2*L)**2/(np.sqrt(3)/2*(2*1.3630)**2)
    for kernel in ('pade', 'tau'):
        for g in (0.6, 0.8, 1.0):
            try:
                t0 = time.time(); ch, C, Rr = grow(L, seed, 0.0, kernel, g=g, exact=wp); tg = time.time()-t0
            except Exception as e:
                print(f"L={L} {kernel} g={g}: FAILED {type(e).__name__}: {e}"); continue
            dep = np.array([c.depth for c in ch]); dfc = np.array([c.defect for c in ch[1:]]); ge = np.array([c.gerr for c in ch[1:]])
            out, own, rat = evaluate(ch, C, Rr, Z, 1.15)
            cov = np.isfinite(out); err = np.abs(out[cov]-ex[cov])/np.maximum(1, np.abs(ex[cov]))
            ok = np.isfinite(dfc) & (dfc > 0) & (ge > 0)
            print(f"L={L:2d} {kernel:4s} germ<= {g:4.2f}R  charts={len(ch):5d} ({len(ch)/npoles:4.1f} per pole)  depth<= {dep.max():3d}  build {tg:5.1f}s | "
                  f"covered {cov.mean()*100:6.2f}%  err median {np.median(err):.1e}  99% {np.quantile(err,.99):.1e}  max {err.max():.1e} | "
                  f"germ err max {ge.max():.1e}; defect seen on {ok.mean()*100:3.0f}% of charts, median(defect/true germ err) {np.median(dfc[ok]/ge[ok]):.1f}", flush=True)
