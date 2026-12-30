# valley walk: Taylor-30 vs Pade(15,15) on wp test problem of FW2011, h=0.5, 5 directions min|u|
import sys;sys.path.insert(0,sys.argv[1])
from common import *
import time
def walk(target,method,n=30,h=.5,trace=False):
    z=0j;u=1.071822516416917;up=1.710337353176786;N=0;t0=time.time();R=[]
    while True:
        c=jet(z,u,up,n,0.0)
        d=target-z
        last=abs(d)<=h
        dirs=[d] if last else [h*d/abs(d)*np.exp(1j*a) for a in np.radians([0,22.5,-22.5,45,-45])]
        if method=='pade':
            a,b=pade(c,h);v=[ev(a,b,x/h) for x in dirs]; v=[(p,q/h) for p,q in v]
        else:
            v=[(np.polyval(c[::-1],x),np.polyval(np.polyder(c[::-1]),x)) for x in dirs]
        i=min(range(len(v)),key=lambda j:abs(v[j][0]))
        R.append(abs(dirs[i])*abs(c[n])**(1/n));
        z+=dirs[i];u,up=v[i];N+=1
        if last:break
        if N>60000: return None
    return u,N,time.time()-t0,np.median(R),max(R)
for tgt,ref in((30,1.095098255959744),(10000,21.02530339471055)):
    for m in('pade','taylor'):
        for n,h in ((30,.5),(30,.4),(40,.5)):
            u,N,t,r,rm=walk(tgt,m,n,h);print(tgt,m,'n',n,'h',h,'relerr %.2e steps %d t %.2f  h/R med %.2f max %.2f'%(abs(u-ref)/ref,N,t,r,rm),flush=True)
