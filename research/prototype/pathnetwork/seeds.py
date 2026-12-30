# two random trees over [-L,L]^2, PI tritronquee-like/NIST IC: disagreement fraction, Pade vs tau kernels, min|u| rule; stage-2 at coarse nodes
import sys;sys.path.insert(0,sys.argv[1])
from tauwalk import *
from multiprocessing import Pool
D=np.exp(1j*np.radians([0,22.5,-22.5,45,-45]))
def tree(a):
    meth,h,seed,L,ic,n=a
    g=np.arange(-L,L+.1,1.0);T=(g[:,None]+1j*g[None]).ravel();rng=np.random.default_rng(seed);out=np.full(len(T),np.nan+0j)
    cap=60000;Z=np.zeros(cap,complex);K=[None]*cap;S=[None]*cap;S[0]=ic;m=1
    def ker(i):
        if K[i] is None:
            c=jet(Z[i],*S[i],n,1.0);K[i]=taupoly(c,h) if meth=='tau' else pade(c,h)
        return K[i]
    E=(lambda k,x:tauev(k,x,h)) if meth=='tau' else (lambda k,x:(lambda p,q:(p,q/h))(*ev(k[0],k[1],x)))
    for j in rng.permutation(len(T)):
        i=int(np.argmin(abs(Z[:m]-T[j])))
        while abs(Z[i]-T[j])>h:
            d=T[j]-Z[i];d/=abs(d);k=ker(i);v=[E(k,d*x) for x in D];b=min(range(5),key=lambda q:abs(v[q][0]))
            Z[m]=Z[i]+h*d*D[b];S[m]=v[b];i=m;m+=1
        out[j]=E(ker(i),(T[j]-Z[i])/h)[0]
    return out,m,T
if __name__=='__main__':
    ic=(0.0,1.8518);jobs=[(m,h,s,L,ic,30) for L in(20,40) for h in(.5,.3) for m in('pade','tau') for s in(1,2)]
    with Pool(8) as p:R=p.map(tree,jobs,chunksize=1)
    for q in range(0,len(jobs),2):
        a,b=R[q][0],R[q+1][0];r=abs(a-b)/np.maximum(1,np.minimum(abs(a),abs(b)));z=R[q][2]
        print(jobs[q][:2],'L',jobs[q][3],'nodes',R[q][1],'median diff %.0e'%np.median(r),'frac>1e-6 %.3f frac>1e-2 %.3f'%(np.mean(r>1e-6),np.mean(r>1e-2)),' right half-plane only: frac>1e-6 %.3f >1e-2 %.3f'%(np.mean(r[z.real>0]>1e-6),np.mean(r[z.real>0]>1e-2)),flush=True)
