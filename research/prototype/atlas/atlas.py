# Prototype: an atlas of charts grown by a deterministic front (no random path tree).
# ODE: u'' = 6u^2 + lam*z   (lam=0: Weierstrass P with exact solution; lam=1: Painleve I)
import numpy as np, heapq, itertools, math
N = 30

def jet(z0, u, up, lam, n=N):
    c = np.zeros(n+1, complex); c[0] = u; c[1] = up
    for k in range(n-1):
        r = 6*np.dot(c[:k+1], c[k::-1])
        if k == 0: r += lam*z0
        if k == 1: r += lam
        c[k+2] = r/((k+1)*(k+2))
    return c

def radius(c):
    # distance to the nearest singularity, read off the jet (root test for a double pole)
    n = len(c)-1; ks = np.arange(n-5, n+1)
    with np.errstate(divide='ignore'):
        return float(np.min(((ks+1)/np.abs(c[ks]))**(1.0/(ks+2))))

class Chart:
    __slots__ = ('c', 'R', 'a', 'b', 'poles', 'depth', 'defect', 'gerr')
    def __init__(s, c, u, up, lam, kernel):
        co = jet(c, u, up, lam); R = radius(co); sc = co*R**np.arange(N+1)
        s.c, s.R = c, R
        if kernel == 'pade':
            m = N//2; i = np.arange(1, m+1)
            T = sc[m + i[:, None] - i[None, :]]
            s.b = np.concatenate([[1], np.linalg.solve(T, -sc[m+1:2*m+1])])
            s.a = np.convolve(s.b, sc)[:m+1]; rt = np.roots(s.b[::-1])
        else:                                   # tau = exp(-iint u): entire, zeros = poles of u
            k = np.arange(N+1); jl = np.zeros(N+3, complex); jl[2:] = -sc*R*R/(k+1)
            t = np.zeros(N+3, complex); t[0] = 1
            for q in range(1, N+3): t[q] = np.dot(jl[1:q+1], t[q-1::-1][:q])/q
            s.a, s.b = t, None; rt = np.roots(t[::-1])
        s.poles = c + R*rt[np.abs(rt) < 1.6]
    def __call__(s, z):
        t = (z - s.c)/s.R
        if s.b is not None:
            pa, pb = s.a[::-1], s.b[::-1]
            p, q = np.polyval(pa, t), np.polyval(pb, t)
            dp, dq = np.polyval(np.polyder(pa), t), np.polyval(np.polyder(pb), t)
            return p/q, (dp*q - p*dq)/q**2/s.R
        p = s.a[::-1]; p1 = np.polyder(p); p2 = np.polyder(p1); p3 = np.polyder(p2)
        T, A, B, C = (np.polyval(x, t) for x in (p, p1, p2, p3))
        L1 = A/T; L2 = B/T - L1**2; L3 = C/T - 3*L1*B/T + 2*L1**3
        return -L2/s.R**2, -L3/s.R**3

class Hash:
    def __init__(s, h=1.0): s.h, s.d = h, {}
    def add(s, i, c, r):
        h = s.h
        for ix in range(math.floor((c.real-r)/h), math.floor((c.real+r)/h)+1):
            for iy in range(math.floor((c.imag-r)/h), math.floor((c.imag+r)/h)+1):
                s.d.setdefault((ix, iy), []).append(i)
    def near(s, z): return s.d.get((math.floor(z.real/s.h), math.floor(z.imag/s.h)), ())

def grow(L, seed, lam, kernel, g=0.6, trust=1.15, nang=12, exact=None, source='deepest'):
    """Cover the box |Re z|,|Im z| <= L with trust discs of radius trust*R.
    Rule: a chart is added only if its disc would extend the cover. Order: breadth-first,
    larger pole clearance first. Germ: taken from the chart the new centre sits deepest inside."""
    charts = []; C = []; Rr = []; heap = []; tick = itertools.count(); H = Hash()
    ring = np.exp(2j*np.pi*np.arange(nang)/nang)
    inbox = lambda w: abs(w.real) <= L and abs(w.imag) <= L
    def covered(x):
        return any(abs(x - C[i]) <= trust*Rr[i] for i in H.near(x))
    def add(z, u, up, depth, defect, gerr):
        ch = Chart(z, u, up, lam, kernel); ch.depth, ch.defect = depth, defect; ch.gerr = gerr
        if not np.isfinite(ch.R): raise FloatingPointError(f"jet overflow at {z}")
        i = len(charts); charts.append(ch); C.append(z); Rr.append(ch.R); H.add(i, z, trust*ch.R)
        for w in z + g*ch.R*ring:
            if abs(w.real) > L+0.5 or abs(w.imag) > L+0.5: continue
            clear = min(float(np.min(np.abs(w - ch.poles))) if len(ch.poles) else np.inf, (1.6 - g)*ch.R)
            heapq.heappush(heap, (depth+1, -clear/ch.R, next(tick), w, clear))
    add(seed[0], seed[1], seed[2], 0, 0.0, 0.0)
    while heap:
        _, _, _, w, clear = heapq.heappop(heap)
        probe = [w] + [x for x in w + 0.95*trust*clear*ring if inbox(x)]
        if all(covered(x) for x in probe): continue          # this chart would add nothing
        near = list(H.near(w))
        ratio = np.array([abs(w - C[i])/Rr[i] for i in near])
        if source == 'deepest': k = int(np.argmin(ratio))
        else:                                             # shallowest lineage among accurate sources
            ok = [o for o in range(len(near)) if ratio[o] <= g*1.0001]
            if not ok: continue
            k = min(ok, key=lambda o: (charts[near[o]].depth, ratio[o]))
        j = near[k]
        if ratio[k] > g*1.0001: continue                     # no chart may germinate it accurately
        u, up = charts[j](w)
        defect = max((abs(charts[near[o]](w)[0] - u)/max(1, abs(u)) for o in range(len(near)) if o != k and ratio[o] <= 0.8), default=np.nan)
        gerr = abs(u - exact(w))/max(1, abs(u)) if exact else np.nan
        add(w, u, up, charts[j].depth+1, defect, gerr)
    return charts, np.array(C), np.array(Rr)

def evaluate(charts, C, Rr, Z, trust):
    """Value at each Z from the chart it sits deepest inside; NaN if outside every trust disc."""
    out = np.full(len(Z), np.nan+0j); own = np.full(len(Z), -1); rat = np.full(len(Z), np.inf)
    for s in range(0, len(Z), 400):
        r = np.abs(Z[s:s+400, None] - C[None, :])/Rr[None, :]
        j = np.argmin(r, axis=1); rr = r[np.arange(len(j)), j]
        own[s:s+400] = np.where(rr <= trust, j, -1); rat[s:s+400] = rr
    for i in np.unique(own[own >= 0]):
        msk = own == i; out[msk] = charts[i](Z[msk])[0]
    return out, own, rat

# ---- exact Weierstrass P (g2=0, g3=2), u(z) = P(z-1) ----
_om = math.gamma(1/3)**3/(4*math.pi)/2**(1/6); _P1 = 2*_om; _P2 = 2*_om*np.exp(1j*np.pi/3)
_ck = {2: 0.0, 3: 2/28}
for _k in range(4, 61): _ck[_k] = 3/((2*_k+1)*(_k-3))*sum(_ck[m]*_ck[_k-m] for m in range(2, _k-1))
def wp(z):
    w = np.asarray(z, complex) - 1
    b = w.imag/_P2.imag; a = (w.real - b*_P2.real)/_P1; fa, fb = np.floor(a), np.floor(b)
    best = None
    for da in (0, 1):
        for db in (0, 1):
            c = w - ((fa+da)*_P1 + (fb+db)*_P2)
            best = c if best is None else np.where(np.abs(c) < np.abs(best), c, best)
    w2 = best*best; s = 1/w2
    for k in range(60, 2, -3): pass
    acc = np.zeros_like(best)
    for k in sorted(_ck):
        if _ck[k] != 0.0: acc = acc + _ck[k]*best**(2*k-2)
    return s + acc
