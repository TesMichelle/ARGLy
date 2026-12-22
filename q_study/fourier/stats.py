from experiment import *
def get(n):return list(csv.DictReader(open(out/(n+'.csv'))))
def col(R,k):return np.array([float(x[k]) for x in R])
D=get('diag');R=get('scores')
def subset(m,name,k='plain',i=0,n=None):
    return [x for x in R if x['case'].endswith('_'+m) and x['method']==name and x['kind']==k and int(x['order'])==i and (n==None or int(x['nodes'])==n)]
if __name__=='__main__':
    print(len(D),sum(col(D,'rank')>col(D,'after')))
    for m in ['m12','m20','m40','m64','hard','smallN','rare40']:
        print(m)
        for t in [('raw1',),('eig1',),('fit1',),('fit3',),('direct','walsh',2),('direct','binary',2),('fit1','walsh',2),('fit1','binary',2,25),('fit2','binary',2),('fit3','binary',2)]:
            v=subset(m,*t);a=col(v,'upper')
            print(t,' '.join('%.2g'%z for z in [np.nanmedian(a),np.nanmax(a),sum(np.isnan(a)),np.median(col(v,'eval_us'))]))
