import sys;sys.path.insert(0,sys.argv[1])
from common import *
import time
def Rad(c):
    n=len(c)-1
    return min((abs(c[0])/abs(c[k]) if 0 else (k+1)/abs(c[k]))**(1/(k+2)) for k in (n-1,n))  # double pole: c_k ~ (k+1) R^-(k+2)
def walk(target,n,rho,hmax=.5,crit='minu'):
    z=0j;u=1.071822516416917;up=1.710337353176786;N=0;t0=time.time()
    while True:
        c=jet(z,u,up,n,0.0);h=min(hmax,rho*Rad(c));d=target-z;last=abs(d)<=h
        dirs=[d] if last else [h*d/abs(d)*np.exp(1j*a) for a in np.radians([0,22.5,-22.5,45,-45])]
        p=c[::-1];q=np.polyder(p);v=[np.polyval(p,x) for x in dirs]
        i=min(range(len(v)),key=lambda j:abs(v[j]))
        z+=dirs[i];u,up=v[i],np.polyval(q,dirs[i]);N+=1
        if last:return u,N,time.time()-t0
for tgt,ref in((30,1.095098255959744),(10000,21.02530339471055)):
    for n,rho,hm in((30,.33,.5),(30,.37,2),(40,.42,2),(50,.5,2),(24,.25,2)):
        u,N,t=walk(tgt,n,rho,hm);print(tgt,'taylor-adapt n',n,'rho',rho,'hmax',hm,'relerr %.2e steps %d t %.2f'%(abs(u-ref)/ref,N,t),flush=True)
