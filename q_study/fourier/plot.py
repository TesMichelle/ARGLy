from stats import *
import matplotlib.pyplot as plt
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.alpha':.2,'axes.titlelocation':'left','axes.titleweight':'bold'})
fig,(a,b,c)=plt.subplots(1,3,figsize=(14,4.6),layout='constrained')
colors=['#13596b','#d45325','#8356a5','#388651']
M=[6,10,12,20,40]
for j,(t,label) in enumerate([(('direct','walsh',2),'Уолш без интеграла'),(('fit2',),'Только ранг 2'),(('fit2','walsh',2),'Ранг 2 + Уолш'),(('fit2','binary',2),'Ранг 2 + биты')]):
    y=[np.median(col([x for x in subset('m'+str(m),*t) if x['exact']=='1'],'upper')) for m in M]
    a.semilogy(M,y,'.-',color=colors[j],label=label)
a.set(title='01   Сравнение при p = 0,1',xlabel='Линии на split',ylabel='Медиана |Δ log L|')
a.legend(fontsize=9)
P=[.01,.02,.05,.1,.15,.2,.3,.5]
for j,k in enumerate(['walsh','binary']):
    v=[x for x in get('reuse') if x['case'].endswith('_m20') and x['kind']==k]
    z=[abs(col([x for x in v if float(x['p'])==p],'dl')) for p in P]
    b.semilogy(P,np.median(z,axis=1),'.-',color=colors[j+2],label=['Уолш','Биты'][j])
b.set(title='02   Повторное использование',xlabel='Доля миграции p при m = 20',ylabel='Медиана |Δ log L|')
b.legend()
N=[171,855,3465,12935]
for j,k in enumerate(['quad','edges']):
    z=[abs(col([x for x in get('check') if x['case'].endswith('_smallN') and int(x['n'])==n],k)) for n in N]
    c.loglog(N,np.median(z,axis=1),'.-',color=colors[j],label=['Квадратура','Рёбра выше 2-го порядка'][j])
c.set(title='03   Малые N, m = 10',xlabel='Число узлов интегрирования',ylabel='Медиана |Δ log L|')
c.legend(fontsize=9)
fig.savefig(out/'results.png',dpi=180)
fig.savefig(out/'results.pdf')
