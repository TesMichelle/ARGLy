import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
out=Path(__file__).parent
def read(n):return list(csv.DictReader(open(out/(n+'.csv'))))
def sel(R,m,**kw):
    return [r for r in R if r['case'].endswith('_m'+str(m)) and all(r[k]==str(v) for k,v in kw.items())]
def col(R,k):return np.array([float(r[k]) for r in R])
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'font.size':10,'axes.titleweight':'bold','axes.titlelocation':'left','axes.grid':True,'grid.alpha':.18})
colors=['#13596b','#d45325','#8356a5','#388651']
fig,axes=plt.subplots(2,3,figsize=(14,7.8),layout='constrained')
a,b,c,d,e,f=axes.flat
S=read('spectrum');B=read('cuts');T=read('truncation');K=read('kernel');C=read('cases');X=read('cross')
for i,m in enumerate([12,20,40,64]):
    v=col(sel(S,m),'eig').reshape(-1,m)
    a.semilogy(np.arange(1,m+1),np.median(v,axis=0),color=colors[i],label=f'm = {m}')
a.set(title='Спектр Q • медианы',xlabel='Номер компоненты',ylabel='Собственное значение',ylim=(1e-6,100),xlim=(1,38));a.legend()
for i,o in enumerate(['native','random','history','cluster']):
    v=col(sel(B,64,order=o),'r8').reshape(-1,63)
    b.plot(np.arange(1,64),np.median(v,axis=0),color=colors[i],label=['ARGLy','Случайный','История','Кластеры'][i])
b.set(title='Ранг блока B • m = 64',xlabel='Позиция разреза',ylabel='Медиана ранга');b.legend()
for i,key in enumerate(['bound','dl']):
    v=col(sel(T,12),key).reshape(-1,12)
    c.semilogy(range(1,11),np.median(v,axis=0)[:10],'.-',color=colors[i],label=['Граница','Ошибка'][i])
c.set(title='Усечение Q • m = 12',xlabel='Оставлено компонент',ylabel='Медиана Δ log L');c.legend()
for i,kind in enumerate(['H','weighted']):
    v=np.array([np.fromstring(r['sv'],sep=' ') for r in sel(K,12,order='history',kind=kind,r=1)])
    d.semilogy(np.arange(1,65),np.median(v/v[:,0,None],axis=0),color=colors[i],label=['H','С весами'][i])
d.axhline(1e-8,color='grey',ls='--');d.set(title='Ядро • разрез 6 + 6',xlabel='Номер компоненты',ylabel='Медиана σᵢ / σ₁',ylim=(1e-14,2),xlim=(1,40));d.legend()
for i,r in enumerate([4,8,16]):
    M=[12,20,40,64]
    u=[col(sel(X,m,order='history',r=r),'error_upper') for m in M]
    e.semilogy(M,np.median(u,axis=1),'o-',color=colors[i],label=f'r ≤ {r}')
e.set(title='TT-cross • ошибка log L',xlabel='Число линий m',ylabel='Медиана верхней оценки');e.legend()
for i,m in enumerate([20,40,64]):
    v=np.sort(col(sel(C,m),'certificate'))
    f.semilogy(range(1,21),v,'.-',color=colors[i],label=f'm = {m}')
f.axhline(1e-8,color='grey',ls='--');f.set(title='Группировка • бюджет 100 000',xlabel='Деревья по возрастанию границы',ylabel='Верхняя граница Δ log L');f.legend()
fig.suptitle('ARGLy   /   20 локальных генеалогий на каждый размер  ·  p = 0,1  ·  Tₐ = 0,35 Tₛ',fontsize=15)
fig.savefig(out/'results.png',dpi=180)
fig.savefig(out/'results.pdf')
