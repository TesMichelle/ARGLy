from cross import sweep
from study import *
orders={x['case']:np.fromstring(x['indices'],sep=' ',dtype=int) for x in csv.DictReader(open(out/'cuts.csv')) if x['order']=='history' and x['k']=='1'}
def coeff(cores,f):
    w=np.ones((1,1))
    for c,k in zip(cores,f.astype(int)):
        z=np.zeros((len(w)+k,c.shape[2]))
        z[:len(w)]+=w@c[:,0];z[k:]+=w@c[:,1];w=z
    return w[:,0]
def main():
    with open(out/'reuse.csv','w') as file:
        w=csv.writer(file);w.writerow('case rank p dl dp min_coeff coeff_us query_us'.split())
        for row in csv.DictReader(open(out/'cases.csv')):
            case=row['case'];m=int(row['m'])
            if not case.endswith(('_m10','_m12','_m20')):continue
            a=np.load(out/'matrices'/(case+'.npz'));I=orders[case]
            Q=a['Q'][np.ix_(I,I)];h=a['h'][I];f=a['B'][-1,I]
            d=int((f>1).sum());u=m-d
            # positive constant terms common to both answers cancel
            J=np.argsort(-f);Q=Q[np.ix_(J,J)];h=h[J];f=f[J]
            Z=bits(d);l=energy(Z,h[:d],Q[:d,:d]);cnt=(Z@f[:d]).astype(int)
            K=np.arange(int(sum(f))+1);y=np.full(len(K),-np.inf)
            for i in range(u+1):
                v=l if i==0 else l+math.log(math.comb(u,i))+i*h[d]-i*i*Q[d,d]-2*i*(Z@Q[:d,d])
                np.logaddexp.at(y,cnt+i,v)
            for r in (8,16):
                cores,c=sweep(h,Q,r,export=True)
                start=clock();b=coeff(cores,f);us=1e6*(clock()-start)
                for p in [.01,.02,.05,.1,.15,.2,.3,.5]:
                    start=clock();z=K*math.log(9*p/(1-p));x=b*np.exp(z);mass=x.sum()
                    val=np.log(mass)+c if mass>0 else np.nan
                    grad=K@x/mass/(p*(1-p))
                    t=1e6*(clock()-start)
                    ref=lse(y+z)
                    w.writerow([case,r,p,val-ref,grad-K@np.exp(y+z-ref)/(p*(1-p)),min(b),us,t])
if __name__=='__main__':main()
