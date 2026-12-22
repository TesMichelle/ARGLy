"""Run from repository root via sh q_study/run.sh."""
import gzip,sys,glob,csv,subprocess,math,itertools
from pathlib import Path
from time import perf_counter as clock
import numpy as np
import tskit
tmp=Path(sys.argv[1])
out=Path('q_study')
rows={}
rng=np.random.default_rng(42)
def save(table,**kw):
    rows.setdefault(table,[]).append(dict(case=case,**kw))
def dump():
    for name,data in rows.items():
        with (out/(name+'.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
def lse(x):
    return np.logaddexp.reduce(x.ravel())
def pairs(k):return k*(k-1)/2
def bits(m):
    return ((np.arange(1<<m)[:,None]>>np.arange(m))&1).astype(float)
def energy(z,h,q):return z@h-((z@q)*z).sum(1)
def rank(s,tol=1e-8):return int((s>s[0]*tol).sum())
def construct(tree,S,T,p,n,g):
    stack=[tree.root];front=[]
    while stack:
        u=stack.pop()
        if tree.time(u)<=S:front.append(u)
        else:
            for v in tree.children(u):
                if tree.time(v)<=S:front.append(v)
                else:stack.append(v)
    m=len(front)
    owner={u:i for i,v in enumerate(front) for u in tree.nodes(v) if tree.time(u)>T}
    ev={}
    for u in tree.nodes():
        if tree.is_internal(u):ev.setdefault(tree.time(u),[]).append(u)
    times=sorted({0,T,S,S/2,*ev},reverse=True)
    b=np.ones(m);k=1;C=0;B=[];W=[];D=[];h=np.zeros(m);events=[]
    for a,d in zip(times,times[1:]):
        U=ev.get(a,[]);k+=len(U)
        i=int(a>S/2)
        r=0.5/n[i] if a<=S else .5/10000
        C+=len(U)*np.log(r)-pairs(k)*(a-d)*r
        if T<a<=S:
            c=np.bincount([owner[u] for u in U],minlength=m)
            b+=c
            assert b.sum()==k
            r1=.5/g[i]
            h+=c*np.log(r1/r)+.5*(a-d)*((2*k-1)*r+r1)*b
            B.append(b.copy());W.append(.5*(a-d)*(r+r1));D.append(a-d);events.append(c)
    B=np.array(B)
    Q=B.T@(np.array(W)[:,None]*B)
    return C+b.sum()*np.log1p(-p),h+b*np.log(p/(1-p)),Q,B,np.array(D),np.array(events),front
def ordering(Q,B,D,front,tree):
    m=len(Q);f=B[-1];dist=np.maximum(0,Q.diagonal()[:,None]+Q.diagonal()-2*Q)
    A=np.exp(-dist/max(1e-12,dist.max()))
    spec=np.linalg.eigh(np.diag(A.sum(1))-A)[1][:,1]
    def split(I):
        if len(I)<2:return list(I)
        v=np.linalg.svd((B[:,I]-B[:,I].mean(1,keepdims=True))*np.sqrt(D[:,None]),full_matrices=False)[2][0]
        J=I[v.argsort()];i=len(I)//2
        return split(J[:i])+split(J[i:])
    clusters=[[i] for i in range(m)]
    # average linkage, cached distances
    M=dist.copy();np.fill_diagonal(M,np.inf)
    while len(clusters)>1:
        i,j=sorted(np.unravel_index(M.argmin(),M.shape))
        a,b=len(clusters[i]),len(clusters[j])
        M[i]=(a*M[i]+b*M[j])/(a+b);M[:,i]=M[i]
        clusters[i]+=clusters.pop(j);M=np.delete(np.delete(M,j,0),j,1)
    return dict(native=np.arange(m),random=rng.permutation(m),random2=rng.permutation(m),
        dfs=np.array([front.index(u) for u in tree.nodes() if u in front]),
        count=f.argsort(kind='stable'),history=np.lexsort(B[::-1]),cluster=np.array(clusters[0]),
        spectral=spec.argsort(),recursive=np.array(split(np.arange(m))))
def optimal(Q):
    # minimax path through subsets, complementary cuts have the same rank
    m=len(Q);Z=bits(m).astype(bool);cost=[0];prev=[0];r={}
    for mask,x in enumerate(Z[1:],1):
        key=min(mask,len(Z)-1-mask)
        if key not in r:r[key]=rank(np.linalg.svd(Q[x][:,~x],compute_uv=False)) if key else 0
        c,i=min((cost[mask^(1<<int(i))],int(i)) for i in np.flatnonzero(x))
        cost.append(max(c,r[key]));prev.append(i)
    order=[]
    while mask:
        i=prev[mask];order.append(i);mask^=1<<i
    return np.array(order[::-1])
def tt(F,tol):
    m=int(np.log2(F.size));a=F;cores=[];ranks=[]
    for j in range(m-1):
        u,s,v=np.linalg.svd(a.reshape(-1,2**(m-j-1)),full_matrices=False)
        r=max(1,rank(s,tol));ranks.append(r)
        cores.append(u[:,:r].reshape(-1,2,r));a=s[:r,None]*v[:r]
    cores.append(a.reshape(-1,2,1))
    w=np.ones(1)
    for c in cores:w=w@c.sum(1)
    A=np.ones((1,1))
    for c in cores:A=(A@c.reshape(c.shape[0],-1)).reshape(-1,c.shape[2])
    return ranks,A.ravel(),w.item(),sum(c.size for c in cores)*8
def kernel(h,q,k,label):
    m=len(q);X=bits(k);Y=bits(m-k)
    cross=-2*(X@q[:k,k:]@Y.T)
    ax=energy(X,h[:k],q[:k,:k]);by=energy(Y,h[k:],q[k:,k:])
    logF=cross+ax[:,None]+by
    for kind,M in [('H',cross),('weighted',logF)]:
        u,s,v=np.linalg.svd(np.exp(M-M.max()),full_matrices=False)
        for r in sorted(set(min(len(s),i) for i in [1,2,4,8,16,32])):
            a,b=(np.exp(ax-ax.max()),np.exp(by-by.max())) if kind=='H' else (np.ones(len(X)),np.ones(len(Y)))
            val=((a@u[:,:r])*s[:r])@(v[:r]@b)
            err=np.log(val)+M.max()-lse(logF)+(ax.max()+by.max() if kind=='H' else 0) if val>0 else np.nan
            save('kernel',order=label,kind=kind,k=k,r=r,r8=rank(s),r12=rank(s,1e-12),dl=err,sv=' '.join(map(str,s)))
def metrics(Z,B,D,events,p,n,g):
    f=B[-1];G=Z@B.T;A=B.sum(1)-G
    # Within an open interval varying T replaces structured survival by base survival.
    return np.array([G[:,-1]/p-A[:,-1]/(1-p),
        (pairs(A[:,-1])-pairs(f.sum()))/(2*n)+pairs(G[:,-1])/(2*g),
        pairs(G)@D,pairs(A)@D,Z@events.sum(0),(1-Z)@events.sum(0)]).T
def small(C,h,Q,B,D,events,orders,p,n,g):
    m=len(Q);Z=bits(m);L=energy(Z,h,Q);l=lse(L);w=np.exp(L-l)
    stats=metrics(Z,B,D,events,p,n,g)
    s,V=np.linalg.eigh(Q);s=s[::-1];V=V[:,::-1]
    for r in range(1,m+1):
        x=L+((Z@V[:,r:])**2)@s[r:].clip(0)
        dl=lse(x)-l;bound=m*max(s[r],0) if r<m else 0
        assert -1e-10<=dl<=bound+1e-9
        save('truncation',r=r,bound=bound,dl=dl,rel=np.expm1(dl))
    for label,I in orders.items():
        idx=(Z[:,I]@(2**np.arange(m-1,-1,-1))).astype(int)
        F=np.empty(len(Z));F[idx]=np.exp(L-L.max())
        kernel(h[I],Q[np.ix_(I,I)],m//2,label)
        for tol in (1e-13,1e-6,1e-3):
            start=clock();rr,v,total,size=tt(F,tol)
            err=(v[idx]/total-w)@stats
            save('tt',order=label,tol=tol,ranks=' '.join(map(str,rr)),peak=max(rr),bytes=size,
                 us=1e6*(clock()-start),dl=np.log(total/F.sum()),rel=total/F.sum()-1,
                 negative=(v<0).sum(),**dict(zip(['dp','dT','Eg','Ea','Cg','Ca'],err)))
    return C+l,C+L
def grouped(h,Q,B,cap=100000):
    # For each active cardinality bound its total via elementary symmetric polynomials.
    a=np.flatnonzero(B[-1]>1);f=np.flatnonzero(B[-1]==1);d=len(a);u=len(f)
    q=Q[np.ix_(a,a)];v=h[a]-q.diagonal()
    # The row bound below uses distinct neighbours.
    # lower bound for each subset: sum the k-1 cheapest interactions in every selected row
    costs=np.sort(q+np.diag(np.full(d,np.inf)),axis=1)[:,:max(0,d-1)].cumsum(1)
    K=np.arange(u+1)
    alpha=np.array([math.log(math.comb(u,i)) for i in K])
    beta=np.zeros((u+1,d))
    if u:
        i=f[0];alpha+=K*h[i]-K**2*Q[i,i];beta=-2*K[:,None]*Q[i,a]
    ub=[]
    for k in range(d+1):
        H=v+beta-(costs[:,k-2] if k>1 else 0)
        dp=np.full((u+1,k+1),-np.inf);dp[:,0]=alpha
        for col in H.T:dp[:,1:]=np.logaddexp(dp[:,1:],dp[:,:-1]+col[:,None])
        ub.append(lse(dp[:,k]))
    val=-np.inf;used=0;left=np.array(ub)
    for k in np.argsort(ub)[::-1]:
        k=int(k);num=math.comb(d,k)
        if used+num>cap:continue
        if k<=1 or k==d and d>1:
            val=np.logaddexp(val,ub[k])
        else:
            it=itertools.combinations(range(d),k)
            while chunk:=list(itertools.islice(it,1024)):
                X=np.zeros((len(chunk),d));X[np.arange(len(chunk))[:,None],np.array(chunk)]=1
                val=np.logaddexp(val,lse(energy(X,h[a],q)[:,None]+alpha+X@beta.T))
        left[k]=-np.inf;used+=num
        if lse(left)<val+np.log(1e-9):break
    return val,np.logaddexp(0,lse(left)-val),used
def run(t,S,T,p,n,g,ref=False):
    start=clock()
    C,h,Q,B,D,events,front=construct(t,S,T,p,n,g)
    setup=(clock()-start)*1e6
    m=len(Q);u=int((B[-1]==1).sum())
    np.savez(out/'matrices'/case,Q=Q,h=h,C=C,B=B,D=D,events=events,front=front)
    s=np.linalg.eigvalsh(Q)[::-1];w=s.clip(0)/s.sum()
    for r in range(1,m+1):
        save('spectrum',r=r,eig=s[r-1],norm=w[r-1],trace=w[:r].sum(),gap=s[r-1]-s[r] if r<m else 0,
            op=max(0,s[r]) if r<m else 0,frob=np.linalg.norm(s[r:]))
    start=clock();val,cert,used=grouped(h,Q,B);us=(clock()-start)*1e6
    orders=ordering(Q,B,D,front,t) if m>1 else {}
    if 2<=m<=10:orders['optimal']=optimal(Q)
    for label,I in orders.items():
        for k in range(1,m):
            singular=np.linalg.svd(Q[np.ix_(I[:k],I[k:])],compute_uv=False)
            save('cuts',order=label,k=k,r4=rank(singular,1e-4),r8=rank(singular),r12=rank(singular,1e-12),
                sv=' '.join(map(str,singular)),indices=' '.join(map(str,I)))
    dl=np.nan
    if 2<=m<=13:
        l,L=small(C,h,Q,B,D,events,orders,p,n[int(T>=S/2)],g[int(T>=S/2)])
        dl=l-(C+val)
        assert -1e-8<=dl<=cert+1e-8
        if ref:
            path=tmp/'one.trees'
            ts=t.tree_sequence.keep_intervals([t.interval],simplify=False).trim()
            ts.dump(path)
            a=np.fromstring(subprocess.check_output([tmp/'ref',path,*map(str,[S,T,p,*n,*g])]),sep=' ')
            assert len(a)==6+len(L)
            # Trimming rebuilds the edge table, which may reorder siblings.
            F=construct(ts.first(),S,T,p,n,g)[-1]
            I=[front.index(v) for v in F]
            codes=(bits(m)[:,I]@(2**np.arange(m))).astype(int)
            err=np.max(abs(L-a[6:][codes]))
            save('reference',m=m,dl=l-a[0],max_scenario=err,sorted_err=np.max(abs(np.sort(L)-np.sort(a[6:]))),
                build_us=a[1],prefix_us=a[2],eval_us=a[3],bytes=a[4])
            assert err<1e-8 and abs(l-a[0])<1e-8,(case,err,l-a[0])
    save('cases',tree=t.index,S=S,T=T,p=p,N0=n,N1=g,m=m,inactive=u,events=int(events.sum()),largest=int(B[-1].max()),
        exact_rank=1+int(np.any(np.diff(B,axis=0)!=0,axis=0).sum()) if u else m,
        numeric=np.linalg.matrix_rank(Q),effective=np.exp(-sum(x*np.log(x) for x in w if x>0)),trace1=w[0],
        r99=np.searchsorted(w.cumsum(),.99)+1,setup_us=setup,q_bytes=Q.nbytes,
        grouped_states=(u+1)*2**(m-u),visited=used,lower=C+val,certificate=cert,dl=dl,group_us=us)
def main():
    global case
    (out/'matrices').mkdir(exist_ok=True)
    for tag in ['split_constant','split_bottleneck','ooa','singer']:
        if tag=='singer':
            path=tmp/'singer.trees'
            path.write_bytes(gzip.open('test_data/singer-pole-trees/arg_0.trees.gz').read())
        else:path=glob.glob('test_data/'+tag+'*.trees')[0]
        ts=tskit.load(path)
        for j in range(5):
            t=ts.at(ts.sequence_length*(j+.5)/5)
            times=sorted([t.time(u) for u in t.nodes() if t.is_internal(u)],reverse=True)
            def age(m):return (times[m-2]+times[m-1])/2
            N=[10000]*2;G=[15000]*2
            configs=[('m'+str(m),age(m),age(m)*.35,.1,N,G) for m in [6,10,12,20,40,64]]
            configs+=[('fixed',20000,1000,.02,N,G)]
            if j==0:
                S=age(10)
                configs += [('rare',S,S*.35,.02,N,G),('balanced',S,S*.35,.5,N,G),
                  ('short',S,S*.9,.1,N,G),('long',S,S*.05,.1,N,G),
                  ('smallN',S,S*.35,.1,[1000]*2,[1500]*2),('largeN',S,S*.35,.1,[100000]*2,[150000]*2),
                  ('steps',S,S*.35,.1,[5000,13000],[20000,7500]),('tie',S,times[14],.1,N,G),
                  ('hard',age(40),age(40)*.35,.5,N,G),('rare40',age(40),age(40)*.35,.02,N,G)]
            for label,S,T,p,n,g in configs:
                case=f'{tag}_{j}_{label}'
                if S<=T:continue
                print(case,flush=True)
                run(t,S,T,p,n,g,j==0)
            dump()
if __name__=='__main__':main()
