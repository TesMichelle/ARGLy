"""Regression with existing genealogies. Times are stress-test settings."""
from pathlib import Path
import subprocess as sp,csv
out=Path(__file__).parent.resolve()
root=out.parents[1]
common=[root/'build/argly-epoch-fit','--input',next((root/'test_data').glob('split_constant*trees')),'--sample-population',','.join(['0']*200),'--tree-num','12','--threads','4','--prob-bounds','0.001,0.5']
for tag,S,T,lo,hi,mt in [('normal',4000,1400,3000,5000,'800,2300'),('wide',500,230,400,700,'150,350')]:
    cmd=common+['--params',f'{T},300,{S},0.1,0.5,0.5,10000,12000,10000','--time-bounds',mt,'--split-bounds',f'{lo},{hi}','--fast','--restarts','2','--maxeval','50','--iterations','350']
    with (out/(tag+'.log')).open('w') as log:
        sp.run(cmd+['--output',out/(tag+'.tsv')],check=True,stderr=log)
    r=list(csv.DictReader(open(out/(tag+'.tsv')),delimiter='\t'))[-1]
    params=f"{r['T_adm']},300,{r['T_split']},{r['p']},0.5,0.5,10000,12000,10000"
    fixed=common+['--params',params,'--evaluate-only','--base-sizes',r['Nbase_0'],'--ghost-sizes',r['Nghost_0']]
    if tag=='wide':fixed+=['--fast']
    v=sp.run(fixed,check=True,capture_output=True,text=True)
    ref=float(v.stdout.strip().splitlines()[-1].split()[1])
    print(tag,r,'fixed split reference',ref,'error',float(r['log_llh'])-ref,flush=True)
