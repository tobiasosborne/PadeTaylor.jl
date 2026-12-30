import sys;sys.path.insert(0,sys.argv[1])
exec(open(sys.argv[1]+'/gen.py').read().split("study('PIV'")[0])
X=lambda x:mp.mpc(x)
rng=np.random.default_rng(3);res={}
def U_of(t,q):
    t1=[k*t[k] for k in range(1,len(t))];t2=[k*t1[k] for k in range(1,len(t1))]
    a,b,d=hor(t,q),hor(t1,q),hor(t2,q);return (a*d-b*b)/a**2
for tr in range(24):
    z0,I=c2(rng,2),[c2(rng,1),c2(rng,1),c2(rng,1),c2(rng,1)]
    c=jetP12(mp.mpc(z0),[mp.mpc(i) for i in I],300,X);R=float(min(1/abs(c[k])**(mp.mpf(1)/k) for k in range(290,301)))
    t=tau_from([-x for x in c],X);cd=jetP12(z0,I,30,complex);td=tau_from([-x for x in cd],complex)
    tex=tau_from([-x for x in c[:31]],X)
    if tr<3: print('R',R,'log10|t_k|R^k k=50,100,200,300',[float(mp.log10(abs(t[k])*mp.mpf(R)**k+mp.mpf(10)**-200)) for k in(50,100,200,300)],'u:',[float(mp.log10(abs(c[k])*mp.mpf(R)**(k+2))) for k in(50,100,200,300)])
    th=np.exp(2j*np.pi*rng.uniform())
    for f in(.5,1.0,1.25):
        h=f*R*th;q=mp.mpc(h);ref=U_of(t,q);chk=U_of(t[:250],q)
        if abs(ref)*R*R>20 or abs(ref-chk)>1e-15*abs(ref):continue
        a,b=pade(np.array(cd),abs(h));e=lambda x:float(abs(mp.mpc(x)-ref)/max(1,abs(ref)))
        ex=padeX(c[:31],abs(h),q)[0]
        res.setdefault(f,[]).append([e(ev(a,b,th)[0]),e(U_of([complex(x) for x in td],h)),e(ex),e(U_of(tex,q))])
for f,v in res.items():v=np.array(v);print('h/R',f,'N',len(v),'median: Pade dbl %.0e tau dbl %.0e | exact arithmetic Pade %.0e tau %.0e'%tuple(np.median(v,0)),' p90',['%.0e'%x for x in np.percentile(v,90,axis=0)])
