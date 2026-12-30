# (1) PII/PIV one-step with density phi, u=(u tau)/tau vs Pade ; (2) exact-arith truncation vs n at h/R for wp: Taylor,Pade,tau ; 
import sys;sys.path.insert(0,sys.argv[1])
from common import *
mp.mp.dps=120
Z0=mp.mpf(0)
def cv(a,b,k):return sum(a[j]*b[k-j] for j in range(k+1))
def jetP(eq,z0,u,up,n,X):
    u_=[X(0)]*(n+3);d=[X(0)]*(n+3);u_[0]=u;d[0]=up
    z=[z0,X(1)]+[X(0)]*(n+1);a=X(1)/2 # PII mu ; 
    A=X(3)/10;B=-X(7)/10
    u2=[X(0)]*(n+3);u3=[X(0)]*(n+3)
    r=[X(0)]*(n+3) # u''
    rhsN=[X(0)]*(n+3)
    for k in range(n+1):
        if k>=1:pass
        u2[k]=cv(u_,u_,k);u3[k]=cv(u2,u_,k)
        if eq=='PII': r[k]=2*u3[k]+cv(z,u_,k)+(a if k==0 else 0)
        elif eq=='PIV': # u u''= u'^2/2+3/2u^4+4z u^3+2(z^2-A)u^2+B
            u4=cv(u2,u2,k);zu3=cv(z,u3,k)
            z2=[z0*z0,2*z0,X(1)]+[X(0)]*(n+1)
            N=cv(d,d,k)/2+3*u4/2+4*zu3+2*(cv(z2,u2,k)-A*u2[k])+(B if k==0 else 0)
            r[k]=(N-sum(u_[j]*r[k-j] for j in range(1,k+1)))/u_[0]
        d[k+1]=r[k]/(k+1);u_[k+1]=d[k]/(k+1)
    return u_[:n+1],z
def tau_from(phi,X):
    n=len(phi)-1;t=[X(1)]+[X(0)]*(n+2);jl=[X(0),X(0)]+[-phi[k]/(k+1) for k in range(n+1)]
    for m in range(1,n+3):t[m]=sum(jl[j]*t[m-j] for j in range(1,m+1))/m
    return t
def hor(c,h):
    s=c[-1]
    for a in c[-2::-1]:s=s*h+a
    return s
def padeX(c,H,x):
    n=len(c)-1;m=n//2;s=[c[k]*mp.mpf(H)**k for k in range(n+1)]
    T=mp.matrix(m,m);rh=mp.matrix(m,1)
    for i in range(m):
        rh[i]=-s[m+i+1]
        for j in range(m):T[i,j]=s[m+i-j]
    b=[mp.mpf(1)]+list(mp.lu_solve(T,rh));a=[cv(b,s,k) for k in range(m+1)]
    return hor(a,x/H)/hor(b,x/H),a,b
rng=np.random.default_rng(3)
def density(eq,c,z,n,X):
    u2=[cv(c,c,k) for k in range(n+1)]
    return u2 if eq=='PII' else [u2[k]+2*cv(z,c,k) for k in range(n+1)]
for eq in('PII','PIV'):
    res={}
    for tr in range(40):
        z0=complex(*rng.uniform(-2,2,2));u=complex(*rng.uniform(-2,2,2));up=complex(*rng.uniform(-3,3,2))
        X=lambda x:mp.mpc(x)
        cr,z=jetP(eq,mp.mpc(z0),mp.mpc(u),mp.mpc(up),240,X)
        R=float(min(1/abs(cr[k])**(mp.mpf(1)/k) for k in(236,237,238,239,240)))
        tR=tau_from(density(eq,cr,z,240,X),X);uR=[cv(tR,cr,k) for k in range(241)]
        cd,zd=jetP(eq,z0,u,up,30,complex);td=tau_from(density(eq,cd,zd,30,complex),complex);ud=[cv(td,cd,k) for k in range(31)]
        th=np.exp(2j*np.pi*rng.uniform())
        for f in(.5,1.0,1.25,1.5):
            h=f*R*th;ref=hor(uR,mp.mpc(h))/hor(tR[:241],mp.mpc(h))
            if abs(ref)*R>8:continue
            a,b=pade(np.array(cd),abs(h));e=lambda x:float(abs(mp.mpc(x)-ref)/max(1,abs(ref)))
            res.setdefault(f,[]).append((e(ev(a,b,th)[0]),e(hor(ud,h)/hor(td[:31],h)),float(abs(hor(uR[:200],mp.mpc(h))/hor(tR[:200],mp.mpc(h))-ref))))
    for f,v in res.items():
        v=np.array(v);print(eq,'h/R',f,'n=30 dbl: Pade med %.1e p90 %.1e | tau med %.1e p90 %.1e | ref check %.0e'%(np.median(v[:,0]),np.percentile(v[:,0],90),np.median(v[:,1]),np.percentile(v[:,1],90),v[:,2].max()),flush=True)
# truncation, PI at 120 digits
print('PI truncation error (median of 12), 120-digit arithmetic')
for n in(30,60,90,120):
    out={}
    rng=np.random.default_rng(5)
    for tr in range(12):
        z0=complex(*rng.uniform(-3,3,2));u=complex(*rng.uniform(-2,2,2));up=complex(*rng.uniform(-3,3,2));th=np.exp(2j*np.pi*rng.uniform())
        c=jet(mp.mpc(z0),mp.mpc(u),mp.mpc(up),300,1,mp);R=float(min(1/abs(c[k])**(mp.mpf(1)/k) for k in(297,298,299,300)))
        TR=tau_from(c,lambda x:mp.mpc(x));U=lambda t,h:(lambda a,b,d:(b*b-a*d)/a**2)(hor(t,h),hor([k*t[k] for k in range(1,len(t))],h),hor([k*(k-1)*t[k] for k in range(2,len(t))],h))
        tn=tau_from(c[:n+1],lambda x:mp.mpc(x))
        for f in(.35,.5,1.0,1.5):
            h=mp.mpc(f*R*th);ref=U(TR,h)
            if abs(ref)*R*R>30:continue
            e=lambda x:float(mp.log10(abs(x-ref)/max(1,abs(ref))+mp.mpf(10)**-118))
            out.setdefault(f,[]).append((e(hor(c[:n+1],h)),e(padeX(c[:n+1],abs(h),h)[0]),e(U(tn,h))))
    for f,v in out.items():print(' n',n,'h/R',f,'log10 err Taylor %.0f Pade %.0f tau %.0f'%tuple(np.median(np.array(v),0)),flush=True)
