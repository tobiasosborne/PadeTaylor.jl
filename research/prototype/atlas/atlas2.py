# Variant: germs are taken only from "skeleton" charts, whose centres sit in the valleys between poles
# (well-conditioned states). Other charts are leaves: they extend the cover but never have children.
from atlas import *

def grow2(L, seed, lam, kernel, g=0.6, trust=1.15, nang=12, exact=None, valley=0.9):
    charts = []; C = []; Rr = []; SK = []; heap = []; tick = itertools.count(); H = Hash()
    ring = np.exp(2j*np.pi*np.arange(nang)/nang)
    inbox = lambda w: abs(w.real) <= L and abs(w.imag) <= L
    covered = lambda x: any(abs(x - C[i]) <= trust*Rr[i] for i in H.near(x))
    def add(z, u, up, depth, skel, gerr):
        ch = Chart(z, u, up, lam, kernel); ch.depth, ch.defect, ch.gerr = depth, float(skel), gerr
        if not np.isfinite(ch.R): raise FloatingPointError(f"jet overflow at {z}")
        i = len(charts); charts.append(ch); C.append(z); Rr.append(ch.R); SK.append(skel); H.add(i, z, trust*ch.R)
        if not skel: return
        cand = [w for w in z + g*ch.R*ring if abs(w.real) <= L+0.5 and abs(w.imag) <= L+0.5]
        clear = [min(float(np.min(np.abs(w - ch.poles))) if len(ch.poles) else np.inf, (1.6 - g)*ch.R) for w in cand]
        if not cand: return
        best = max(clear)
        for w, c in zip(cand, clear):
            sk = c >= valley*best                      # among the ring, the directions that stay in the valleys
            heapq.heappush(heap, (0 if sk else 1, depth+1, -c/ch.R, next(tick), w, c, sk))
    add(seed[0], seed[1], seed[2], 0, True, 0.0)
    while heap:
        _, _, _, _, w, clear, sk = heapq.heappop(heap)
        probe = [w] + [x for x in w + 0.95*trust*clear*ring if inbox(x)]
        if all(covered(x) for x in probe): continue
        src = [(charts[i].depth, abs(w - C[i])/Rr[i], i) for i in H.near(w) if SK[i] and abs(w - C[i]) <= g*1.0001*Rr[i]]
        if not src: continue
        d, _, j = min(src); u, up = charts[j](w)
        gerr = abs(u - exact(w))/max(1, abs(u)) if exact else np.nan
        add(w, u, up, d+1, sk, gerr)
    return charts, np.array(C), np.array(Rr), np.array(SK)
