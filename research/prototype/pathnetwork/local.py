# one-step comparison: Pade LU, Pade GGT-ish SVD, epsilon alg, local-tau quotient, AAA on circle; double prec, reference via wp function (exact shift) computed by mp charts -> use PI-free wp problem with high-precision jets
import sys;sys.path.insert(0,sys.argv[1])
from common import *
from scipy.linalg import svd
mp.mp.dps=50
g=mp.gamma(mp.mpf(1)/3);om=g**3/(mp.mpf(2)**(mp.mpf(13)/6)*mp.pi)  # half period; u=wp(z;0,2), pole lattice 2om, 2om e^{i pi/3}
# wp from lattice: use Laurent (g2=0,g3=2) + duplication
g3=mp.mpf(2)
L=[mp.mpf(0)]*40;L[3]=g3/28
for k in range(4,40):L[k]=mp.mpf(3)/((2*k+1)*(k-3))*sum(L[m]*L[k-m] for m in range(2,k-1))
def wp(z):
    w1=2*om;w2=2*om*mp.expjpi(mp.mpf(1)/3)
    b=mp.im(z)/mp.im(w2);b=mp.nint(b);z=z-b*w2;z=z-mp.nint(mp.re(z)/w1)*w1
    k=5;t=z/2**k;p=t**-2+sum(L[j]*t**(2*j-2) for j in range(2,40));dp=-2*t**-3+sum((2*j-2)*L[j]*t**(2*j-3) for j in range(3,40))
    for _ in range(k):
        lam=6*p*p/dp;x=-2*p+lam**2/4;y=-(dp+lam*(x-p));p,dp=x,y
    return p,dp
def dist(z):
    return min(abs(z-(a*2*om+b*2*om*mp.expjpi(mp.mpf(1)/3))) for a in range(-3,4) for b in range(-3,4))
assert abs(wp(mp.mpf(30)-1)[0]-mp.mpf('1.095098255959744'))<1e-13
def svdpade(c,h,tol=1e-14):
    n=len(c)-1;m=k=n//2;s=c*np.power(h,np.arange(n+1))
    while True:
        C=np.array([[s[m+i-j] if m+i-j>=0 else 0 for j in range(0,k+1)] for i in range(1,k+1)])
        U,S_,V=svd(C);r=int(np.sum(S_>tol*np.linalg.norm(s)))
        if r==k or k==0:break
        m-=k-r;k=r
    b=V[-1].conj();a=np.array([sum(b[j]*s[i-j] for j in range(min(i,k)+1)) for i in range(m+1)])
    return a,b
def eps(c,h):
    e0=np.zeros(len(c)+1,complex);e1=np.cumsum(c*h**np.arange(len(c)))
    while len(e1)>1:
        e0,e1=e1,e0[1:len(e1)]+1/(e1[1:]-e1[:-1])
    return e1[0]
def tau(c,h):
    n=len(c)-1; # L=-iint u ; tau=exp(L): t'=L' t
    s=c*h**np.arange(n+1)*h*h
    l=np.zeros(n+3,complex);l[2:]=-s/((np.arange(n+1)+1)*(np.arange(n+1)+2))
    t=np.zeros(n+3,complex);t[0]=1
    for k in range(1,n+3):t[k]=sum(j*l[j]*t[k-j] for j in range(1,k+1))/k
    p=t[::-1];T,T1,T2=np.polyval(p,1),np.polyval(np.polyder(p),1),np.polyval(np.polyder(p,2),1)
    return (T1**2-T*T2)/T**2/h/h
def aaa(Z,F,tol,mm=20):
    M=len(Z);J=list(range(M));zs=[];fs=[];R=np.full(M,F.mean())
    for m in range(mm):
        j=J[int(np.argmax(abs(F[J]-R[J])))];zs.append(Z[j]);fs.append(F[j]);J.remove(j)
        Cc=1/(Z[J][:,None]-np.array(zs)[None]);A=(F[J][:,None]-np.array(fs)[None])*Cc
        w=svd(A)[2][-1].conj();N=Cc@(w*fs);D=Cc@w;R=F.copy();R[J]=N/D
        if np.max(abs(F-R))<=tol*np.max(abs(F)):break
    zs=np.array(zs);fs=np.array(fs)
    return lambda x:np.sum(w*fs/(x-zs))/np.sum(w/(x-zs))
rng=np.random.default_rng(1);n=30
rows={}
for trial in range(300):
    z0=mp.mpc(rng.uniform(-2.7,2.7),rng.uniform(-2.7,2.7));R=float(dist(z0))
    if R<.7:continue
    u,up=wp(z0);cx=jet(z0,u,up,n,0,mp);c=jet(0,complex(u),complex(up),n,0.0)
    th=np.exp(2j*np.pi*rng.uniform())
    for f in(.35,.5,.75,1.0,1.25,1.5,2.0):
        h=f*R*th;zz=z0+mp.mpc(h);
        if dist(zz)<.25:continue
        ref=complex(wp(zz)[0]);er=lambda x:abs(x-ref)/max(1,abs(ref))
        H=abs(h);d=rows.setdefault(f,{})
        def add(k,x):d.setdefault(k,[]).append(er(x))
        add('taylor',np.polyval(c[::-1],h))
        a,b=pade(c,H);add('padeLU',ev(a,b,h/H)[0])
        with np.errstate(all='ignore'):
            a,b=svdpade(c,H);add('padeSVD',np.polyval(a[::-1],h/H)/np.polyval(b[::-1],h/H));add('eps',eps(c,h))
        add('tau',tau(c,h))
        # exact-arithmetic Pade(15,15): truncation only
        if trial<60:
            s=[cx[k]*mp.mpf(H)**k for k in range(n+1)];m=15
            T=mp.matrix(m,m);rh=mp.matrix(m,1)
            for i in range(m):
                rh[i]=-s[m+i+1]
                for j in range(m):T[i,j]=s[m+i-j]
            bb=[mp.mpf(1)]+list(mp.lu_solve(T,rh));aa=[sum(bb[j]*s[k-j] for j in range(k+1)) for k in range(m+1)]
            t=mp.mpc(h/H);add('padeExact',complex(mp.polyval(aa[::-1],t)/mp.polyval(bb[::-1],t)))
        for rr in(.35,.5):
            Z=rr*R*np.exp(2j*np.pi*np.arange(64)/64);F=np.polyval(c[::-1],Z);add('AAA r=%.2fR'%rr,aaa(Z,F,1e-13)(h))
for f,d in rows.items():
    print('h/R=',f);[print('   %-12s median %.1e  p90 %.1e max %.1e'%(k,np.nanmedian(v),np.nanpercentile(v,90),np.nanmax(v))) for k,v in d.items()]
