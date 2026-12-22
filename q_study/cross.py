"""Nested interpolative TT via sampled two-site blocks, no full tensor."""
from study import *
def pivots(U):
    P=U.copy();idx=[]
    for _ in range(U.shape[1]):
        i=(P*P).sum(1).argmax()
        v=P[i]/np.linalg.norm(P[i])
        P-=np.outer(P@v,v)
        idx.append(i)
    return idx
def extend(X,left):
    v=np.repeat(X,2,axis=0);bit=np.tile([0.,1.],len(X))[:,None]
    return np.hstack((v,bit) if left else (bit,v))
def sweep(h,q,r,tol=1e-10,export=False):
    m=len(h);empty=np.zeros((1,0));L={0:empty};R={m:empty};calls=0
    # Suffix beam initialized with prefix zero
    for i in reversed(range(1,m)):
        y=extend(R[i+1],False)
        R[i]=y[np.argsort(-energy(y,h[i:],q[i:,i:]))[:r]]
        calls+=len(y)
    def block(X,Y,i):
        nonlocal calls
        calls+=len(X)*len(Y)
        return energy(X,h[:i],q[:i,:i])[:,None]+energy(Y,h[i:],q[i:,i:])-2*X@q[:i,i:]@Y.T
    for direction in [1,-1,1,-1,2]:
        cores=[];ranks=[]
        for i in (range(1,m) if direction>0 else range(m-1,0,-1)):
            if direction>0:M=block(X:=extend(L[i-1],True),R[i] if direction==2 else extend(R[i+1],False),i)
            else:M=block(extend(L[i-1],True),Y:=extend(R[i+1],False),i).T
            u,s,_=np.linalg.svd(np.exp(M-M.max()),full_matrices=False)
            k=min(r,rank(s,tol));U=u[:,:k];J=pivots(U)
            if direction>0:
                L[i]=X[J];ranks.append(k)
                if direction==2:cores.append(np.linalg.solve(U[J].T,U.T).T.reshape(-1,2,k))
            else:R[i]=Y[J]
    e=energy(extend(L[m-1],True),h,q);calls+=len(e)
    cores.append(np.exp(e-e.max()).reshape(-1,2,1))
    if export:return cores,e.max()
    start=clock();w=np.ones(1)
    for c in cores:w=w@c.sum(1)
    value=w.item()
    return (e.max()+np.log(value) if value>0 else np.nan),max(ranks),calls,sum(c.nbytes for c in cores),1e6*(clock()-start)
def main():
    read=lambda n:csv.DictReader(open(out/(n+'.csv')))
    orders={(x['case'],x['order']):np.fromstring(x['indices'],sep=' ',dtype=int) for x in read('cuts') if x['k']=='1'}
    exact={x['case']:float(x['dl_vs_lower']) for x in read('gray')}
    with open(out/'cross.csv','w') as f:
        w=csv.writer(f);w.writerow('case order r peak calls bytes build_us contract_us delta_lower cert error_upper'.split())
        for row in read('cases'):
            case=row['case'];m=int(row['m'])
            if m<2:continue
            data=np.load(out/'matrices'/(case+'.npz'));Q,h,C=data['Q'],data['h'],float(data['C'])
            for label in ('native','history'):
                I=orders[case,label]
                for r in (4,8,16):
                    start=clock();l,k,c,b,t=sweep(h[I],Q[np.ix_(I,I)],r)
                    elapsed=1e6*(clock()-start)
                    d=C+l-float(row['lower']);width=float(row['certificate'])
                    error=abs(d-exact[case]) if case in exact else max(abs(d),abs(d-width))
                    w.writerow([case,label,r,k,c,b,elapsed-t,t,d,width,error])
if __name__=='__main__':main()
