import csv,numpy as np
from pathlib import Path
out=Path(__file__).parent
def read(n):return list(csv.DictReader(open(out/(n+'.csv'))))
def col(R,k):return np.array([float(r[k]) for r in R])
def med(R,*keys):return np.array([np.median(col(R,k)) for k in keys]).round(6)
C=read('cases');cuts=read('cuts');tr=read('truncation');tt=read('tt');K=read('kernel')
ref=read('reference')
print(len(ref),max(abs(col(ref,'dl'))),max(col(ref,'max_scenario')),sum(2**col(ref,'m')))
for m in [6,10,12,20,40,64]:
 R=[r for r in C if r['case'].endswith('_m'+str(m))]
 print(m,med(R,'inactive','exact_rank','effective','trace1','r99','visited','group_us'),sum(col(R,'certificate')<1e-8),np.quantile(col(R,'certificate'),[.5,1]))
 for o in ['native','history','cluster','optimal']:
    peak=[max([int(x['r8']) for x in cuts if x['case']==r['case'] and x['order']==o],default=0) for r in R]
    print(o,np.median(peak),max(peak),end=' ')
 print()
for r in [1,2,4,8]:
 R=[x for x in tr if x['case'].endswith('_m12') and int(x['r'])==r]
 print('trunc',r,med(R,'dl','bound'),max(col(R,'dl')))
for kind in ['weighted','H']:
 R=[x for x in K if x['case'].endswith('_m12') and x['order']=='history' and x['kind']==kind and x['r']=='8']
 print(kind,med(R,'r8','r12'),np.quantile(abs(col(R,'dl')),[.5,1]))
for tol in [1e-13,1e-6,1e-3]:
 R=[x for x in tt if x['case'].endswith('_m12') and x['order']=='history' and float(x['tol'])==tol]
 print(tol,med(R,'peak','us','bytes'),[max(abs(col(R,k))) for k in ['dl','dp','dT','Eg','Cg']])
print('ref',med([x for x in ref if x['m']=='12'],'build_us','prefix_us','eval_us','bytes'))
for key in ['_hard','_rare40','_fixed']:
 R=[x for x in C if x['case'].endswith(key)]
 print(key,col(R,'m'),col(R,'certificate'))
for n,k in [('gray','us'),('aca','dl'),('sampling','dl_vs_lower')]:
 R=[x for x in read(n) if x['case'].endswith('_m12') and x.get('r','8')=='8' and x.get('n','4096')=='4096']
 for meth in (['positive','fourier'] if n=='sampling' else ['']):
    print(n,meth,np.quantile(abs(col([x for x in R if x.get('method','')==meth],k)),[.5,1]))
X=read('cross');E={x['case']:x for x in read('exact')}
for m in ['m6','m10','m12','m20','m40','m64','rare40','hard','smallN']:
 R=[v for v in X if v['case'].endswith('_'+m) and v['r']=='16' and v['order']=='history']
 err=[abs(float(v['delta_lower'])-float(E[v['case']]['delta_lower'])) for v in R if v['case'] in E]
 print(m,'cross',med(R,'peak','calls','build_us','contract_us','error_upper'),max(col(R,'error_upper')),'exact',len(err),np.median([float(E[v['case']]['us']) for v in R if v['case'] in E]) if err else '-',max(err,default='-'))
print('nan',sum(not np.isfinite(float(v['error_upper'])) for v in X))
