# straight through real poles of PI: (a) Pade fixed h, (b) chart-switching Taylor, (c) Pade 5-direction; reference = mpmath chart switching 60 digits
import sys;sys.path.insert(0,sys.argv[1])
from common import *
mp.mp.dps=60
def wjet(z0,w0,v0,n,X):
    # w'=1+z w^4/4+w^5/4-v w^6/2 ; v'=w(z/4+w/4-v w^2/2)(z/2+w-3 v w^2); u=w^-2,u'=-2w^-3-(z/2)w-w^2/2+v w^3
    zero=X(0);w=[w0]+[zero]*n;v=[v0]+[zero]*n;z=[z0,X(1)]+[zero]*(n-1)
    nm=['w2','w4','A','vw2','B','w4A','wA','P'];W={k:[zero]*(n+1) for k in nm}
    cv=lambda a,b,k:sum((a[j]*b[k-j] for j in range(k+1)),zero)
    q=X(1)/4;hf=X(1)/2
    for k in range(n):
        W['w2'][k]=cv(w,w,k);W['w4'][k]=cv(W['w2'],W['w2'],k);W['vw2'][k]=cv(v,W['w2'],k)
        W['A'][k]=z[k]*q+w[k]*q-W['vw2'][k]*hf;W['B'][k]=z[k]*hf+w[k]-3*W['vw2'][k]
        W['w4A'][k]=cv(W['w4'],W['A'],k);W['wA'][k]=cv(w,W['A'],k);W['P'][k]=cv(W['wA'],W['B'],k)
        w[k+1]=((1 if k==0 else 0)+W['w4A'][k])/(k+1);v[k+1]=W['P'][k]/(k+1)
    return w,v
def hor(c,h):
    s=c[-1]
    for a in c[-2::-1]:s=s*h+a
    return s
def dhor(c,h):return hor([k*c[k] for k in range(1,len(c))],h)
def tou(z,w,v):return w**-2,-2*w**-3-z*w/2-w*w/2+v*w**3
def tow(z,u,up,sq):
    w=1/sq(u)
    if abs(-2*w**-3-up)>abs(2*w**-3-up):w=-w
    return w,(up+2*w**-3+z*w/2+w*w/2)/w**3
def run(target,u,up,n,X,sq,fac,Uin=4.0):
    z=X(0);chart='u';w=v=None;N=0;poles=[];sw=0
    while abs(target-z)>0:
        if chart=='u':
            cs=[jet(z,u,up,n,1 if X is not complex else 1.0,mp if X is not complex else np)]
        else:cs=wjet(z,w,v,n,X)
        h=1e9
        for c in cs:
            m=max(abs(c[0]),abs(c[1]),X(1).real)
            for k in(n-1,n):
                if c[k]!=0:h=min(h,float((m/abs(c[k]))**(X(1).real/k)))
        h=X(h)*fac
        if abs(target-z)<=abs(h):h=target-z
        if chart=='u':u,up=hor(cs[0],h),dhor(cs[0],h)
        else:w2,v=hor(cs[0],h),hor(cs[1],h);poles+=[z] if (w2.real>0)!=(w.real>0) else [];w=w2
        z=target if h==target-z else z+h;N+=1
        if chart=='u' and abs(u)>Uin: w,v=tow(z,u,up,sq);chart='w';sw+=1
        elif chart=='w' and abs(w)**-2<Uin*.7: u,up=tou(z,w,v);chart='u'
    return (u if chart=='u' else tou(z,w,v)[0]),N,len(poles)
def padewalk(target,u,up,n,h,dirsdeg):
    z=0j;N=0
    while True:
        c=jet(z,u,up,n);a,b=pade(c,h);d=target-z;last=abs(d)<=h
        dirs=[d] if last else [h*d/abs(d)*np.exp(1j*x) for x in np.radians(dirsdeg)]
        v=[ev(a,b,x/h) for x in dirs];i=min(range(len(v)),key=lambda j:abs(v[j][0]))
        z+=dirs[i];u,up=v[i][0],v[i][1]/h;N+=1
        if last:return u,N
import cmath
for u0,up0 in((1.0,1.0),(0.5,0.9)):
  for T in(5,10.3,20.3,40.3):
    ref,Nr,npol=run(mp.mpf(T),mp.mpf(u0),mp.mpf(up0),70,mp.mpf,lambda x:mp.sqrt(x),mp.mpf('0.1')) if T<=20.3 else run(mp.mpf(T),mp.mpf(u0),mp.mpf(up0),70,mp.mpf,mp.sqrt,mp.mpf('0.12'))
    r=lambda x:float(abs(mp.mpc(x)-ref)/abs(ref))
    e1,N1,_=run(complex(T),complex(u0),complex(up0),30,complex,cmath.sqrt,np.exp(-1.2))
    e2,N2=padewalk(T,complex(u0),complex(up0),30,.5,[0]);e4,N4=padewalk(T,complex(u0),complex(up0),30,.25,[0])
    e3,N3=padewalk(T,complex(u0),complex(up0),30,.5 if T<21 else .25,[0,22.5,-22.5,45,-45])
    print('IC',u0,up0,'T',T,'npoles',npol,'u=%.4g'%float(ref.real),'| chart %.1e (%d) | Pade straight h.5 %.1e (%d) h.25 %.1e (%d) | Pade 5dir %.1e (%d)'%(r(e1),N1,r(e2),N2,r(e4),N4,r(e3),N3),flush=True)
