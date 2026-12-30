import sys;sys.path.insert(0,sys.argv[1])
src=open(sys.argv[1]+'/hp.py').read().split("for eq in('PII','PIV')")[0];exec(src)
def jetP12(z0,I,n,X):
    U=[X(0)]*(n+5)
    for k in range(4):U[k]=I[k]
    z=[z0,X(1)]+[X(0)]*(n+3);u2=[X(0)]*(n+3)
    for k in range(n+1):
        u2[k]=cv(U,U,k);u3=cv(u2,U,k)
        d=lambda j:(j+1)*U[j+1];dd=lambda j:(j+1)*(j+2)*U[j+2]
        r=240*(-z[k]-u3/6-(sum(d(j)*d(k-j) for j in range(k+1))+2*sum(U[j]*dd(k-j) for j in range(k+1)))/24)
        U[k+4]=r/((k+1)*(k+2)*(k+3)*(k+4))
    return U[:n+1]
def study(name,make,dens,trials=30,gauges=(0,1,2)):
    rng=np.random.default_rng(3);res={};rej=0
    for tr in range(trials):
        z0,I=make(rng);X=lambda x:mp.mpc(x)
        cr,zr=dens['jet'](mp.mpc(z0),[mp.mpc(i) for i in I],240,X);R=float(min(1/abs(cr[k])**(mp.mpf(1)/k) for k in(237,238,239,240)))
        ph=dens['phi'](cr,zr,240,X);tR=tau_from(ph,X);uR=[cv(tR,cr,k) for k in range(241)]
        cd,zd=dens['jet'](z0,I,30,complex);pd=dens['phi'](cd,zd,30,complex)
        th=np.exp(2j*np.pi*rng.uniform())
        for f in(.5,1.0,1.25,1.5):
            h=f*R*th;q=mp.mpc(h);ref=hor(uR,q)/hor(tR[:241],q);chk=hor(uR[:200],q)/hor(tR[:200],q)
            if abs(ref)*R>8 or abs(ref-chk)>1e-18:rej+=1;continue
            a,b=pade(np.array(cd),abs(h));e=lambda x:float(abs(mp.mpc(x)-ref)/max(1,abs(ref)));row=[e(ev(a,b,th)[0])]
            for g in gauges: # remove first g coefficients of density (entire gauge factor)
                p=list(pd)
                for j in range(g):p[j]=0j
                td=tau_from(p,complex);ud=[cv(td,cd,k) for k in range(31)];row.append(e(hor(ud,h)/hor(td[:31],h)))
            res.setdefault(f,[]).append(row)
    print(name,'rejected',rej)
    for f,v in res.items():
        v=np.array(v);print('  h/R %.2f N=%d'%(f,len(v)),'Pade med %.0e p90 %.0e'%(np.median(v[:,0]),np.percentile(v[:,0],90)),*['| tau gauge%d %.0e %.0e'%(g,np.median(v[:,1+i]),np.percentile(v[:,1+i],90)) for i,g in enumerate(gauges)],flush=True)
c2=lambda r,s:complex(*r.uniform(-s,s,2))
study('PIV',lambda r:(c2(r,2),[c2(r,2),c2(r,3)]),dict(jet=lambda z,I,n,X:jetP('PIV',z,I[0],I[1],n,X),phi=lambda c,z,n,X:density('PIV',c,z,n,X)))
study('PII',lambda r:(c2(r,2),[c2(r,2),c2(r,3)]),dict(jet=lambda z,I,n,X:jetP('PII',z,I[0],I[1],n,X),phi=lambda c,z,n,X:density('PII',c,z,n,X)))
study('P_I^(2)',lambda r:(c2(r,2),[c2(r,2),c2(r,3),c2(r,4),c2(r,5)]),dict(jet=lambda z,I,n,X:(jetP12(z,I,n,X),None),phi=lambda c,z,n,X:[-x for x in c]))
# poles from one PI jet: tau zeros vs Pade denominator roots, within 1.3R; truth: high-order tau
rng=np.random.default_rng(9);T=[];sp=[0,0];miss=[0,0];tot=0;er=[[],[]]
mp.mp.dps=60
for tr in range(60):
    z0,u,up=c2(rng,3),c2(rng,2),c2(rng,3);c=jet(mp.mpc(z0),mp.mpc(u),mp.mpc(up),160,1,mp)
    R=float(min(1/abs(c[k])**(mp.mpf(1)/k) for k in(157,158,159,160)));t=tau_from(c,lambda x:mp.mpc(x))
    cd=jet(z0,u,up,30);td=np.array(tau_from([cd[k]*R**(k+2) for k in range(31)],complex));rt=np.roots(td[::-1]);a,b=pade(cd,R);rp=np.roots(b[::-1])
    f=lambda x:hor(t,x);tru=[]
    for s in list(rt)+list(rp):
        if abs(s)<1.6:
            try:x=mp.findroot(f,mp.mpc(s)*R,tol=1e-40,maxsteps=30)
            except Exception:continue
            x=complex(x)/R
            if abs(x)<1.5 and all(abs(x-y)>1e-8 for y in tru):tru.append(x)
    inn=[x for x in tru if abs(x)<1.3];tot+=len(inn)
    for i,r in enumerate((rt,rp)):
        for x in inn:
            d=min(abs(r-x));er[i].append(d);miss[i]+=d>1e-2
        sp[i]+=sum(1 for s in r if abs(s)<1.3 and min([abs(s-x) for x in tru]+[9])>5e-2)
print('PI poles |zeta|<1.3R: true',tot,'tau: median err %.0e p90 %.0e missed %d spurious %d'%(np.median(er[0]),np.percentile(er[0],90),miss[0],sp[0]),'| Pade-denominator: median %.0e p90 %.0e missed %d spurious %d'%(np.median(er[1]),np.percentile(er[1],90),miss[1],sp[1]))
