from study import *
def read(name):return list(csv.DictReader(open(out/(name+'.csv'))))
def tilt(h,Q):
    # Minimize Bernoulli free energy by damped Newton in logit coordinates
    b=h-Q.sum(1)
    for _ in range(120):
        x=1/(1+np.exp(-np.clip(b,-600,600)))
        y=b-h+2*Q@x
        if max(abs(y))<1e-10:break
        b-=.5*np.linalg.solve(np.eye(len(b))+2*Q*(x*(1-x)),y)
    b=h-2*Q@x
    return x,b,x@Q@x+np.logaddexp(0,b).sum()
def mc(h,Q,Z,G):
    x,b,c=tilt(h,Q)
    mu=1/(1+np.exp(-np.clip(b,-600,600)))
    start=clock()
    R=(Z<mu)-x
    a=np.exp(-((R@Q)*R).sum(1))
    us=(clock()-start)*1e6
    s,V=np.linalg.eigh(Q)
    U=(G*np.sqrt(2*s.clip(0)))@V.T
    f=(np.exp(-1j*(U@x))*(1-mu+mu*np.exp(1j*U)).prod(1)).real
    return c,a,f,us
def aca(h,q,I,r=8):
    # Adaptive row/column sampling of the weighted kernel. Row zero first.
    m=len(I);k=m//2;X,Y=bits(k),bits(m-k)
    h=h[I];q=q[np.ix_(I,I)]
    a=energy(X,h[:k],q[:k,:k]);b=energy(Y,h[k:],q[k:,k:])
    B=q[:k,k:];i=a.argmax();U=np.zeros((len(a),0));V=np.zeros((0,len(b)))
    for _ in range(r):
        row=np.exp(a[i]+b-2*(X[i]@B@Y.T))-U[i]@V
        j=np.argmax(abs(row))
        if abs(row[j])<1e-14:break
        col=np.exp(a+b[j]-2*(X@B@Y[j]))-U@V[:,j]
        U=np.column_stack([U,col]);V=np.vstack([V,row/row[j]])
        col[i]=0;i=abs(col).argmax()
    return U.sum(0)@V.sum(1),len(V)
results=[];cross=[];gray=[];order={}
for row in read('cuts'):
    if row['order']=='history':order[row['case']]=np.fromstring(row['indices'],sep=' ',dtype=int)
for row in read('cases'):
    case=row['case'];data=np.load(out/'matrices'/(case+'.npz'))
    h,Q,C=data['h'],data['Q'],float(data['C']);m=len(h)
    lo=float(row['lower']);width=float(row['certificate'])
    if m<=20:gray.append((case,h,Q,C,lo,width))
    if 2<=m<=13:
        exact=lo+float(row['dl'])
        for r in [2,4,8,16]:
            start=clock();v,t=aca(h,Q,order[case],r)
            cross.append(dict(case=case,r=r,used=t,calls=t*((1<<(m//2))+(1<<(m-m//2))),
                us=(clock()-start)*1e6,dl=C+np.log(v)-exact if v>0 else np.nan))
    for rep in range(4):
        z=rng.random((4096,m));g=rng.standard_normal(z.shape)
        start=clock();c,a,f,us=mc(h,Q,z,g);total=(clock()-start)*1e6
        for method,s in [('positive',a),('fourier',f)]:
            for count in (256,4096):
                v=s[:count];est=C+c+np.log(v.mean()) if v.mean()>0 else np.nan
                results.append(dict(case=case,method=method,rep=rep,n=count,estimate=est,
                    dl_vs_lower=est-lo,width=width,se=v.std()/np.sqrt(count)/v.mean(),positive_us=us,both_us=total))
inp=''.join(' '.join(map(str,[len(h),*h,*Q.ravel()]))+'\n' for _,h,Q,*_ in gray)
lines=subprocess.check_output([tmp/'gray'],input=inp.encode()).splitlines()
timings=[]
for (case,h,Q,C,lo,width),line in zip(gray,lines,strict=True):
    val,us=map(float,line.split())
    assert -1e-7<=C+val-lo<=width+1e-7
    timings.append(dict(case=case,m=len(h),us=us,dl_vs_lower=C+val-lo,width=width))
for name,data in [('sampling',results),('aca',cross),('gray',timings)]:
    with open(out/(name+'.csv'),'w') as f:
        w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
