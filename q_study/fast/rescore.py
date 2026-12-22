from pathlib import Path
import subprocess as sp,csv
out=Path(__file__).parent.resolve()
root=out.parents[1]
def rescore(path,n,stem,S):
    with (out/(stem+'_rescore.tsv')).open('w') as dst:
        print('source','logL_original','logL_exact','delta',sep='\t',file=dst)
        for tag in ['fast','exact']:
            r=list(csv.DictReader(open(out/(stem+'_'+tag+'.tsv')),delimiter='\t'))[-1]
            cmd=[root/'build/argly-epoch-fit','--input',path,'--sample-population',','.join(['0']*n),'--params',f"{r['T_adm']},{S*.8},{S},{r['p']},0.5,0.5,10000,10000,10000",'--evaluate-only','--base-sizes',r['Nbase_0'],'--ghost-sizes',r['Nghost_0']]
            if n==200:cmd.extend(['--tree-num','12'])
            p=sp.run(cmd,capture_output=True,text=True,check=True)
            exact=float(p.stdout.strip().splitlines()[-1].split()[1])
            print(tag,r['log_llh'],exact,float(r['log_llh'])-exact,sep='\t',file=dst)
if __name__=='__main__':
    for stem in ['constant','constant_long']:
        rescore(next((root/'test_data').glob('split_constant*trees')),200,stem,4000)
