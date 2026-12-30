import numpy as np, mpmath as mp
# PI: u''=6u^2+lam*z ; coefficients c_k at z0
def jet(z0,u,up,n,lam=1.0,ctx=np):
    if ctx is np: c=np.zeros(n+1,complex)
    else: c=[mp.mpc(0)]*(n+1)
    c[0]=u;c[1]=up
    for k in range(n-1):
        s=sum(c[j]*c[k-j] for j in range(k+1)) if ctx is not np else np.dot(c[:k+1],c[k::-1])
        r=6*s
        if k==0:r+=lam*z0
        if k==1:r+=lam
        c[k+2]=r/((k+1)*(k+2))
    return c
def pade(c,h):
    """classical (m,m) Pade in t=z/h; returns a,b (coeffs in t)"""
    n=len(c)-1;m=n//2
    s=c*np.power(h,np.arange(n+1))
    T=np.array([[s[m+i-j] for j in range(1,m+1)] for i in range(1,m+1)])
    b=np.concatenate([[1],np.linalg.solve(T,-s[m+1:2*m+1])])
    a=np.array([np.dot(b[:k+1],s[k::-1]) for k in range(m+1)])
    return a,b
def ev(a,b,t):
    p=np.polyval(a[::-1],t);q=np.polyval(b[::-1],t)
    return p/q,(np.polyval(np.polyder(a[::-1]),t)*q-p*np.polyval(np.polyder(b[::-1]),t))/q**2
