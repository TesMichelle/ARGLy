from experiment import *
from itertools import combinations
def save(name,data):
    with open(out/(name+'.csv'),'w') as f:
        w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
def logsum(x):
    return np.logaddexp.reduce(x)
def bits(m):
    return ((np.arange(1<<m)[:,None]>>np.arange(m))&1).astype(float)
def discrete(h,Q,B,Z):
    F=B@B.T;R=off(Q-F);a=h-(Q-F).diagonal()
    v=Z@a-((Z@F)*Z).sum(1)
    # Independent evaluation of the edge expansion for every assignment.
    t=np.expm1(-2*R)
    s=((Z@t)*Z).sum(1)/2
    s2=((Z@(t*t))*Z).sum(1)/2
    approx=v.max()+np.log(np.exp(v-v.max())@(1+s+(s*s-s2)/2))
    return approx
def sparse(h,Q):
    # First mode integrated in full. Anchored expansion up to pairs on remaining axes.
    B=low(Q,rank(Q));x=tilt(h,B);b=h-2*Q@x
    mu=1/(1+np.exp(-np.clip(b,-600,600)))
    pref=x@Q@x+np.logaddexp(0,b).sum()
    n=0
    def integ(I):
        nonlocal n
        nodes,w=rule((25,)+(5,)*len(I));n+=len(w)
        a=np.sqrt(2)*nodes@B[:,[0,*I]].T
        return w@(np.exp(-1j*(a@x))*np.prod(1-mu+mu*np.exp(1j*a),1)).real
    I=range(1,B.shape[1])
    zero=integ([])
    s={i:integ([i])-zero for i in I}
    one=zero+sum(s.values())
    two=one+sum(integ([i,j])-zero-s[i]-s[j] for i,j in combinations(I,2))
    return pref+np.log(np.where(np.array([one,two])>0,[one,two],np.nan)),n
def masses(h,Q,f):
    # Exact coefficients at the original p, grouping identical inactive lines.
    J=np.argsort(-f);Q=Q[np.ix_(J,J)];f=f[J];h=h[J]
    d=int((f>1).sum());u=len(h)-d
    Z=bits(d);l=Z@h[:d]-((Z@Q[:d,:d])*Z).sum(1);cnt=(Z@f[:d]).astype(int)
    a=np.full(int(sum(f))+1,-np.inf)
    for k in range(u+1):
        v=l if k==0 else l+math.log(math.comb(u,k))+k*h[d]-k*k*Q[d,d]-2*k*(Z@Q[:d,d])
        np.logaddexp.at(a,cnt+k,v)
    return a
def main():
    checks=[];series=[];quadr=[]
    for row in read('exact'):
        case=row['case'];a=np.load(out.parent/'matrices'/(case+'.npz'))
        Q,h,C,f=a['Q'],a['h'],float(a['C']),a['B'][-1];m=len(h)
        ref=float(row['ll'])-C
        if case.endswith(('_m6','_m10','_m12','_m20','_m40','_m64','_hard','_smallN','_rare40')):
            start=clock();val,n=sparse(h,Q)
            quadr.append(dict(case=case,n=n,us=(clock()-start)*1e6,single=val[0]-ref,pair=val[1]-ref))
        if case.endswith(('_smallN','_long','_m12','_balanced','_steps')):
            Z=bits(m);B=complete(Q,2);R=Q-B@B.T
            direct=discrete(h,Q,B,Z)
            for ns in [(19,9),(45,19),(99,35),(199,65)]:
                y=evaluate(h-R.diagonal(),B,off(R),ns,'binary')[-1]
                checks.append(dict(case=case,n=math.prod(ns),quad=y-direct,edges=direct-ref,total=y-ref))
        if not case.endswith(('_m12','_m20')):continue
        coeff=masses(h,Q,f);K=np.arange(len(coeff))
        assert abs(logsum(coeff)-ref)<1e-8
        B=complete(Q,2);res=Q-B@B.T;R=off(res);a=h-res.diagonal()
        for p in [.01,.02,.05,.1,.15,.2,.3,.5]:
            shift=math.log(9*p/(1-p));ll=logsum(coeff+K*shift)
            grad=K@np.exp(coeff+K*shift-ll)
            for kind in ['binary','walsh']:
                def get(t):
                    return evaluate(a+t*f,B,R,(19,9),kind)[-1]
                start=clock();est=get(shift);us=(clock()-start)*1e6
                d=(get(shift+1e-4)-get(shift-1e-4))/2e-4
                series.append(dict(case=case,p=p,kind=kind,dl=est-ll,dp=(d-grad)/(p*(1-p)),us=us))
    save('check',checks);save('reuse',series);save('sparse',quadr)
if __name__=='__main__':main()
