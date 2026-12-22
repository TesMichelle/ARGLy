from study import *
proc=subprocess.Popen([tmp/'group'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
with open(out/'exact.csv','w') as f:
    w=csv.writer(f);w.writerow('case m d states ll us delta_lower'.split())
    for r in csv.DictReader(open(out/'cases.csv')):
        m=int(r['m']);d=m-int(r['inactive']);states=int(r['grouped_states'])
        if states>700000000:continue
        a=np.load(out/'matrices'/(r['case']+'.npz'));I=np.argsort(-a['B'][-1])
        print(m,d,*a['h'][I],*a['Q'][np.ix_(I,I)].ravel(),file=proc.stdin,flush=True)
        l,t=map(float,proc.stdout.readline().split());l+=float(a['C'])
        dl=l-float(r['lower'])
        assert -1e-7<=dl<=float(r['certificate'])+1e-7
        w.writerow([r['case'],m,d,states,l,t,dl])
proc.stdin.close()
assert proc.wait()==0
