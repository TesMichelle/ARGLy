"""Generate independent unlinked genealogies and fit both methods to identical inputs."""
import csv,sys
import msprime as ms,tskit,tempfile,subprocess as sp
from pathlib import Path
out=Path(__file__).parent.resolve()
exe=out.parents[1]/'build/argly-epoch-fit'
d=ms.Demography()
d.add_population(name='base',initial_size=10000)
d.add_population(name='ghost',initial_size=6000)
d.add_population(name='anc',initial_size=10000)
d.add_mass_migration(time=700,source='base',dest='ghost',proportion=.18)
d.add_population_split(time=2200,derived=['base','ghost'],ancestral='anc')
n=int(sys.argv[1]) if len(sys.argv)>1 else 120
ns=int(sys.argv[2]) if len(sys.argv)>2 else 18
tables=tskit.TableCollection(n)
for _ in range(ns):tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE,time=0)
for i,ts in enumerate(ms.sim_ancestry(samples={'base':ns//2},demography=d,random_seed=127,num_replicates=n)):
    ids=list(range(ns))
    for node in list(ts.nodes())[ns:]:ids.append(tables.nodes.add_row(time=node.time))
    for e in ts.edges():tables.edges.add_row(i,i+1,ids[e.parent],ids[e.child])
tables.sort()
with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)/'sim.trees';tables.tree_sequence().dump(path)
    shared=[exe,'--input',path,'--sample-population',','.join(['0']*ns),'--threads','4']
    for mode in ('joint','fixedN','splitOnly'):
        dest=out/f'{mode}_{n}_{ns}.tsv'
        params='900,1200,2700,0.12,0.5,0.5,10000,10000,10000' if mode=='joint' else '700,1200,2700,0.18,0.5,0.5,10000,6000,10000'
        cmd=shared+['--params',params,'--fast','--split-bounds','1500,3400','--time-bounds','700,700' if mode=='splitOnly' else '300,1600','--prob-bounds','0.18,0.18' if mode=='splitOnly' else '0.001,0.5','--output',dest,'--iterations','300','--restarts','4','--maxeval','65']
        if mode!='joint':cmd.extend(['--fixed-base','--fixed-ghost'])
        with dest.with_suffix('.log').open('w') as f:sp.run(cmd,stderr=f,check=True)
        rows=list(csv.DictReader(dest.open(),delimiter='\t'))
        assert all(float(r['T_split'])>float(r['T_adm']) and float(r['improvement'])>=0 for r in rows)
        r=rows[-1]
        args=shared+['--params',','.join([r['T_adm'],'1200',r['T_split'],r['p'],'0.5','0.5','10000','6000','10000']),'--base-sizes',r['Nbase_0'],'--ghost-sizes',r['Nghost_0'],'--evaluate-only']
        v=sp.run(args,capture_output=True,text=True,check=True)
        exact=float(v.stdout.strip().splitlines()[-1].split()[1])
        print(dest.name,r,'exact',exact,'error',float(r['log_llh'])-exact,flush=True)
