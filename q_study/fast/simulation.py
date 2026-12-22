"""Generate independent unlinked genealogies and fit both methods to identical inputs."""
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
n=120
tables=tskit.TableCollection(n)
for _ in range(18):tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE,time=0)
for i,ts in enumerate(ms.sim_ancestry(samples={'base':9},demography=d,random_seed=127,num_replicates=n)):
    ids=list(range(18))
    for node in list(ts.nodes())[18:]:ids.append(tables.nodes.add_row(time=node.time))
    for e in ts.edges():tables.edges.add_row(i,i+1,ids[e.parent],ids[e.child])
tables.sort()
with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)/'sim.trees';tables.tree_sequence().dump(path)
    cmd=[exe,'--input',path,'--sample-population',','.join(['0']*18),'--params','900,1500,2200,0.12,0.5,0.5,10000,10000,10000','--time-bounds','300,1500','--prob-bounds','0.001,0.5','--iterations','50','--restarts','2','--maxeval','50','--threads','4']
    for fast in [True,False]:
        dest=out/('sim_'+('fast' if fast else 'exact')+'.tsv')
        with dest.with_suffix('.log').open('w') as f:
            sp.run(cmd+['--output',dest]+(['--fast'] if fast else []),stderr=f,check=True)
        print(dest,dest.read_text().splitlines()[-1],flush=True)
    from rescore import rescore
    rescore(path,18,'sim',2200)
