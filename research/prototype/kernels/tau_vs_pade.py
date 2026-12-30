# Independent check: one local step for u'' = 6u^2 (Weierstrass P, g2=0, g3=2, pole at z=1).
# Reference: the Laurent series of P about its pole (converges for |z-1| < 2.726).
# Compare, from the SAME order-n Taylor jet at z=0:
#   Taylor polynomial | diagonal Pade (n/2,n/2) by LU | tau quotient, tau = exp(-iint u)
import numpy as np, mpmath as mp
mp.mp.dps = 60

def wp_coeffs(K, g2=mp.mpf(0), g3=mp.mpf(2)):
    c = {2: g2/20, 3: g3/28}
    for k in range(4, K+1):
        c[k] = mp.mpf(3)/((2*k+1)*(k-3))*sum(c[m]*c[k-m] for m in range(2, k-1))
    return c
C = wp_coeffs(80)
def wp(w):  return 1/w**2 + sum(C[k]*w**(2*k-2) for k in C)
def dwp(w): return -2/w**3 + sum((2*k-2)*C[k]*w**(2*k-3) for k in C)
u_exact = lambda z: wp(mp.mpc(z)-1)

def jet(n):
    u = [wp(mp.mpf(-1)), dwp(mp.mpf(-1))]
    for k in range(n-1):
        u.append(6*sum(u[j]*u[k-j] for j in range(k+1))/((k+1)*(k+2)))
    return u[:n+1]

def horner(p, t):
    s = 0
    for a in reversed(p): s = s*t + a
    return s
def deriv(p): return [k*p[k] for k in range(1, len(p))]

def pade_float(c, m):          # c scaled, float64/complex128; classical Toeplitz LU
    c = np.array(c, dtype=np.complex128)
    T = np.array([[c[m+i-j] if m+i-j >= 0 else 0 for j in range(1, m+1)] for i in range(1, m+1)])
    b = np.concatenate(([1.0], np.linalg.solve(T, -c[m+1:2*m+1])))
    a = np.array([sum(b[j]*c[k-j] for j in range(k+1)) for k in range(m+1)])
    return a, b
def pade_mp(c, m):
    T = mp.matrix(m, m)
    for i in range(1, m+1):
        for j in range(1, m+1):
            T[i-1, j-1] = c[m+i-j] if m+i-j >= 0 else 0
    rhs = mp.matrix([-c[m+i] for i in range(1, m+1)])
    bb = mp.lu_solve(T, rhs)
    b = [mp.mpf(1)] + [bb[i] for i in range(m)]
    a = [sum(b[j]*c[k-j] for j in range(k+1)) for k in range(m+1)]
    return a, b

def tau_series(c, s, one):     # c = scaled jet u_k s^k; L'' (in t) = -s^2 u ; tau = exp(L)
    n = len(c)-1
    L = [0*one, 0*one] + [-(s*s)*c[k]/((k+1)*(k+2)) for k in range(n+1)]
    tau = [one]
    for k in range(1, len(L)):
        tau.append(sum(j*L[j]*tau[k-j] for j in range(1, k+1))/k)
    return tau
def u_from_tau(tau, t, s):
    t0, t1, t2 = horner(tau, t), horner(deriv(tau), t), horner(deriv(deriv(tau)), t)
    return (t1*t1 - t0*t2)/(t0*t0)/(s*s)

n = 30; m = n//2
U = jet(n)
print(f"order n={n}; nearest pole at z=1 (R=1), next at z=-1.726")
print(f"{'h/R':>4} {'arg':>6} | {'Taylor':>9} {'Pade f64':>9} {'tau f64':>9} | {'Pade exact':>10} {'tau exact':>10}")
for r in (0.5, 0.75, 1.0, 1.25, 1.5):
    for th in (np.pi/8, np.pi/4, np.pi/2):
        z = r*np.exp(1j*th); ref = u_exact(z); s = r; t = z/s
        cs_mp = [U[k]*mp.mpf(s)**k for k in range(n+1)]
        cs = [complex(x) for x in cs_mp]
        rel = lambda v: float(abs(mp.mpc(v)-ref)/abs(ref))
        e_tay = rel(horner(cs, t))
        a, b = pade_float(cs, m);  e_pf = rel(horner(list(a), t)/horner(list(b), t))
        e_tf = rel(u_from_tau(tau_series(cs, s, 1.0+0j), t, s))
        a, b = pade_mp(cs_mp, m);  tm = mp.mpc(t); e_pm = rel(horner(a, tm)/horner(b, tm))
        e_tm = rel(u_from_tau(tau_series(cs_mp, mp.mpf(s), mp.mpf(1)), tm, mp.mpf(s)))
        print(f"{r:4.2f} {th/np.pi:5.3f}pi | {e_tay:9.1e} {e_pf:9.1e} {e_tf:9.1e} | {e_pm:10.1e} {e_tm:10.1e}")

# pole location from the one jet (scale s=1): true pole at z=1 (double)
cs = [complex(x) for x in U]
a, b = pade_float(cs, m)
rq = np.roots(b[::-1]); rt = np.roots(np.array(tau_series(cs, 1.0, 1.0+0j))[::-1])
print("nearest Pade denominator roots to z=1:", sorted(abs(rq-1))[:2])
print("nearest tau zeros to z=1:            ", sorted(abs(rt-1))[:2])
print("tau zero nearest z=-1.726:", min(abs(rt-(-1.7263))), " Pade:", min(abs(rq-(-1.7263))))
