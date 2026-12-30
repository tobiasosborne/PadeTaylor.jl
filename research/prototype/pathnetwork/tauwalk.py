import sys;sys.path.insert(0,sys.argv[1])
from common import *
import cmath,time
def taupoly(phi,h):
    # phi: series (in z) of density with principal part 1/(z-z0)^2 -> tau=exp(-iint phi), in t=z/h
    n=len(phi)-1;s=phi*h**np.arange(n+1)*h*h;k=np.arange(n+1)
    jl=np.zeros(n+3,complex);jl[2:]=-s/(k+1)   # j*l_j
    t=np.zeros(n+3,complex);t[0]=1
    for m in range(1,n+3):t[m]=np.dot(jl[1:m+1],t[m-1::-1][:m])/m
    return t
def tauev(tp,x,h):
    p=tp[::-1];d=[np.polyval(p,x)]
    for _ in range(3):p=np.polyder(p);d.append(np.polyval(p,x))
    T,a,b,c=d;L1=a/T;L2=b/T-L1**2;L3=c/T-3*L1*b/T+2*L1**3
    return -L2/h**2,-L3/h**3
def walk(T,u,up,n,h,deg,meth,lam):
    z=0j;N=0;t0=time.time()
    while True:
        c=jet(z,u,up,n,lam);d=T-z;last=abs(d)<=h
        dirs=[d] if last else [h*d/abs(d)*np.exp(1j*x) for x in np.radians(deg)]
        if meth=='tau':
            tp=taupoly(c,h);v=[tauev(tp,x/h,h) for x in dirs]
        else:
            a,b=pade(c,h);v=[ev(a,b,x/h) for x in dirs];v=[(p,q/h) for p,q in v]
        i=min(range(len(v)),key=lambda j:abs(v[j][0]));z+=dirs[i];u,up=v[i];N+=1
        if last:return u,N,time.time()-t0
D5=[0,22.5,-22.5,45,-45]
if __name__=='__main__':
    print('wp walks')
    for T,ref in((30,1.095098255959744),(10000,21.02530339471055)):
        for h in(.5,.75,1.0,1.5):
            print(T,'h',h,*['%s %.1e (%d, %.1fs)'%(m,abs(r[0]-ref)/ref,r[1],r[2]) for m in('pade','tau') for r in [walk(T,1.071822516416917,1.710337353176786,30,h,D5,m,0.0)]],flush=True)
    print('PI, straight along real axis through poles, IC(1,1),(0.5,0.9)')
    exec(open(sys.argv[1]+'/charts.py').read().split('import cmath\nfor u0')[0])
    for u0,up0 in((1.0,1.0),(.5,.9)):
        for T in(10.3,20.3,40.3):
            ref=run(mp.mpf(T),mp.mpf(u0),mp.mpf(up0),70,mp.mpf,mp.sqrt,mp.mpf('0.12'))[0];r=lambda x:float(abs(mp.mpc(x)-ref)/abs(ref))
            out=[]
            for f in(1.2,2.0):out.append('chart e^-%.1f %.1e'%(f,r(run(complex(T),complex(u0),complex(up0),30,complex,cmath.sqrt,np.exp(-f))[0])))
            for h in(.25,.5):
                for m in('pade','tau'):
                    out.append('%s-straight h%.2f %.1e'%(m,h,r(walk(T,u0,up0,30,h,[0],m,1.0)[0])))
                    out.append('%s-5dir h%.2f %.1e'%(m,h,r(walk(T,u0,up0,30,h,D5,m,1.0)[0])))
            print(u0,T,' | '.join(out),flush=True)
