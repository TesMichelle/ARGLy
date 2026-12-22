from pathlib import Path
import tempfile,subprocess as sp,csv
out=Path(__file__).parent.resolve()
root=out.parents[1]
common=[root/'build/argly-epoch-fit','--input',next((root/'test_data').glob('split_bottleneck*trees')),'--sample-population',','.join(['0']*200),'--tree-num','500','--threads','4','--params','1700,2093,16000,0.05,0.5,0.5,10000,10000,10000','--time-bounds','800,3000','--prob-bounds','0.001,0.2']
args=common+['--fast','--split-bounds','10000,28000','--base-boundaries','0,1241.3793103448277,2093.103448275862,28000','--base-sizes','10000,1500,10000']
for bad in [['--split-bounds','17000,28000'],['--split-bounds','-1,28000'],['--split-bounds','10000,28000'],['--fast','--split-bounds','10000,12000']]:
    p=sp.run(common+bad+['--evaluate-only'],capture_output=True,text=True)
    assert p.returncode and '--split-bounds' in p.stderr,p
with tempfile.TemporaryDirectory() as tmp:
    path=Path(tmp)/'eval.tsv'
    sp.run(args+['--evaluate-only','--ghost-boundaries','0,18000,28000','--output',path],check=True,capture_output=True)
    assert float(next(csv.DictReader(path.open(),delimiter='\t'))['T_split'])==16000
    r=list(csv.DictReader(open(str(path)+'.epochs.tsv'),delimiter='\t'))[-1]
    assert r['status']=='above_split' and float(r['exposure'])==0 and float(r['expected_coalescences'])==0
with (out/'bottleneck.log').open('w') as log:
    sp.run(args+['--output',out/'bottleneck.tsv','--restarts','4','--maxeval','70','--iterations','120'],stderr=log,check=True)
