from pathlib import Path
import subprocess as sp,time,sys
long='--long' in sys.argv
root=Path(__file__).resolve().parents[2]
for name,S,T,lo,hi,n,mode in [('constant',4000,1400,800,2300,12,[]),('epochs',4000,1400,800,2300,12,['--base-boundaries','0,1000,4000','--ghost-boundaries','0,2500,4000','--truncate-below-time-bound']),('wide',500,230,150,350,12,[]),('bottleneck',19275.862068965518,1700,800,3000,500,['--base-boundaries','0,1241.3793103448277,2093.103448275862,19275.862068965518','--base-sizes','10000,1500,10000'])]:
 if '--wide' in sys.argv and name!='wide':continue
 if long and name=='epochs':continue
 if long:name+='_long'
 for fast in [True,False]:
    if not fast and name.startswith('wide'):continue
    dest=Path(__file__).parent/(name+('_fast' if fast else '_exact')+'.tsv')
    f=next((root/'test_data').glob('split_'+('bottleneck' if name.startswith('bottleneck') else 'constant')+'*trees'))
    cmd=[root/'build/argly-epoch-fit','--input',f,'--sample-population',','.join(['0']*200),'--params',f'{T},{S*.8},{S},0.1,0.5,0.5,10000,12000,10000','--tree-num',str(n),'--time-bounds',f'{lo},{hi}','--prob-bounds','0.001,0.5','--output',dest,'--iterations',('150' if name.startswith('wide') else '60') if long else '12','--threads','4','--maxeval','80' if long else '40','--restarts','4' if long else '2',*mode]+(['--fast'] if fast else [])
    t=time.perf_counter();p=sp.run(cmd,capture_output=True,text=True)
    dest.with_suffix('.log').write_text(p.stderr)
    print(dest.name,round(time.perf_counter()-t,3),p.returncode, p.stderr[-300:] if p.returncode else dest.read_text().splitlines()[-1],flush=True)
