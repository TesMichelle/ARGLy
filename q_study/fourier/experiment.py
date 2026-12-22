"""Local study using the existing ARGLy Q snapshots. No external dependencies except numpy."""
from pathlib import Path
import csv,math
from time import perf_counter as clock
from functools import lru_cache
import numpy as np
out=Path(__file__).resolve().parent
def read(n):return list(csv.DictReader(open(out.parent/(n+'.csv'))))
def off(Q):return Q-np.diag(Q.diagonal())
def rank(Q):
    s=np.linalg.eigvalsh(Q)
    return int(sum(s>1e-10*s[-1]))
def low(Q,r):
    s,U=np.linalg.eigh(Q)
    return U[:,-r:][:,::-1]*np.sqrt(s[-r:][::-1].clip(0))
def complete(Q,r):
    M=Q.copy()
    for i in range(80):
        B=low(M,r)
        diag=(B*B).sum(1)
        if max(abs(diag-M.diagonal()))<1e-12:break
        np.fill_diagonal(M,diag)
    return B
def downdate(Q):
    # Subtract largest PSD-safe single diagonal entry. Singular case uses range test.
    s,U=np.linalg.eigh(Q);keep=s>1e-12*s[-1]
    viable=np.sum(U[:,~keep]**2,1)<1e-18
    D=np.where(viable,1/((U[:,keep]**2)@(1/s[keep])),0)
    i=np.argmax(D);V=Q.copy();V[i,i]-=D[i]
    return V
def tilt(h,B):
    # Strongly convex dual in r dimensions with Armijo line search.
    y=np.zeros(B.shape[1])
    for _ in range(60):
        b=h-2*B@y
        x=1/(1+np.exp(-np.clip(b,-600,600)))
        g=y-B.T@x
        if np.linalg.norm(g)<1e-10:break
        d=np.linalg.solve(np.eye(len(y))+2*B.T@((x*(1-x))[:,None]*B),g)
        old=y@y+np.logaddexp(0,b).sum()
        t=1.
        while t>1e-10:
            v=y-t*d
            if v@v+np.logaddexp(0,h-2*B@v).sum()<=old-.1*t*(g@d)+1e-13:break
            t*=.5
        y=v
    return x
@lru_cache(None)
def rule(ns):
    pairs=[np.polynomial.hermite_e.hermegauss(n) for n in ns]
    def grid(i):return np.stack(np.meshgrid(*[p[i] for p in pairs],indexing='ij'),axis=-1).reshape(-1,len(ns))
    return grid(0),np.prod(grid(1)/np.sqrt(2*np.pi),axis=1)
def correction(u,t,spin):
    # Edge subsets of size zero, one and two. Shared vertex u_i^2 -> 1 or u_i.
    S=u@t
    first=(S*u).sum(1)*.5
    u2=u*u
    second=.5*first**2-.25*((u2@(t*t))*u2).sum(1)
    second+=.5*((S*S-u2@(t*t))*((1 if spin else u)-u2)).sum(1)
    return np.array([np.ones(len(u)),1+first,1+first+second])
def evaluate(h,B,R,ns,kind):
    # Effective fields already compensate diagonal; R hollow.
    F=B@B.T
    b=h.copy();base=0.
    if kind=='walsh':
        b-=R.sum(1)
        t=-R/2
        base=R.sum()/4+.5*(np.logaddexp(t,-t)-math.log(2)).sum()
        t=np.tanh(t)
    elif kind=='binary':t=np.expm1(-2*R)
    x=tilt(b,B)
    b-=2*F@x
    base+=x@F@x+np.logaddexp(0,b).sum()
    mu=1/(1+np.exp(-np.clip(b,-600,600)))
    if ns:
        nodes,w=rule(ns)
        angle=np.sqrt(2)*nodes@B.T
    else:angle=np.zeros((1,len(h)));w=np.ones(1)
    a=mu*np.exp(1j*angle)
    v=1-mu+a
    weight=w*np.exp(-1j*(angle@x))*v.prod(1)
    if kind=='plain':ans=np.array([weight.real.sum()])
    else:
        u=a/v
        if kind=='walsh':u=2*u-1
        ans=(correction(u,t,kind=='walsh')@weight).real
    return base+np.log(np.where(ans>0,ans,np.nan))
def run():
    exact={r['case']:float(r['ll']) for r in read('exact')}
    rows=[];diag=[]
    for row in read('cases'):
        key=row['case'];m=int(row['m'])
        if m<2:continue
        obj=np.load(out.parent/'matrices'/(key+'.npz'))
        Q,h,C=obj['Q'],obj['h'],float(obj['C'])
        lo=exact.get(key,float(row['lower']))
        width=0 if key in exact else float(row['certificate'])
        V=downdate(Q)
        assert np.linalg.eigvalsh(V)[0]>-1e-9
        z=np.random.default_rng(42).integers(2,size=(64,m))
        err=max(abs(z@(Q-V).diagonal()-(z@(Q-V)*z).sum(1)))
        assert err<1e-9
        rec=dict(case=key,m=m,rank=rank(Q),after=rank(V),min_eig=np.linalg.eigvalsh(V)[0],identity=err)
        def trial(name,B,ns,kind,prep,comp=True):
            R=Q-B@B.T
            a=h-R.diagonal() if comp else h
            R=off(R)
            if ns:rule(ns)
            times=[]
            for _ in range(3):
                start=clock();val=evaluate(a,B,R,ns,kind)
                times.append(1e6*(clock()-start))
            for k,y in enumerate(val):
                delta=y+C-lo
                rows.append(dict(case=key,m=m,method=name,kind=kind,order=k,nodes=math.prod(ns),
                    setup_us=prep,eval_us=np.median(times),exact=int(key in exact),delta=delta,width=width,
                    upper=max(abs(delta),abs(delta-width))))
        for kind in ['walsh','binary']:trial('direct',np.zeros((m,0)),(),kind,0.)
        for r,ns in [(1,(25,)),(2,(19,9)),(3,(15,7,5))]:
            if r>m:continue
            for name,fn in [('eig',low),('fit',complete)]:
                start=clock();B=fn(Q,r);prep=(clock()-start)*1e6
                rec[name+str(r)]=np.linalg.norm(off(Q-B@B.T))
                if name=='eig':trial('raw'+str(r),B,ns,'plain',prep,False)
                trial(name+str(r),B,ns,'plain',prep)
                for kind in ['walsh','binary']:trial(name+str(r),B,ns,kind,prep)
                if name=='fit':
                    if r==1:
                        for n in [7,13,49]:trial('fit1',B,(n,),'binary',prep)
        if rank(Q)<=3:
            B=low(Q,rank(Q))
            trial('full',B,(25,)*B.shape[1],'plain',0)
        diag.append(rec)
    for name,data in [('diag',diag),('scores',rows)]:
        with open(out/(name+'.csv'),'w') as f:
            w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
if __name__=='__main__':run()
