"""Execute synthetic raw-count and RSEM model tests and metadata failure tests."""
import argparse
import json
from pathlib import Path
import subprocess
import os
import numpy as np
import pandas as pd

p=argparse.ArgumentParser(description=__doc__); p.add_argument('--rscript',default='Rscript'); p.add_argument('--out',required=True)
a=p.parse_args(); out=Path(a.out).resolve(); out.mkdir(parents=True,exist_ok=True)
script=Path(__file__).resolve().parents[2]/'src/chromatin_vus/study/models.R'
rng=np.random.default_rng(97); samples=[f'{c}{i}' for c in ['WT','M'] for i in range(3)]
means=rng.uniform(20,300,160)
x=rng.negative_binomial(10,10/(10+means[:,None]),size=(160,6)); x[:35,3:]*=3
df=pd.DataFrame(x,columns=samples); df.insert(0,'id',[f'ENSG{i:011d}' for i in range(160)])
df.to_csv(out/'counts.tsv',sep='\t',index=False)
meta=pd.DataFrame(dict(sample=samples,condition=['WT']*3+['M']*3,replicate_kind=['biological']*6,biological_unit=samples))
meta.to_csv(out/'samples.tsv',sep='\t',index=False)
base=dict(task='fit',samples=str(out/'samples.tsv'),counts=str(out/'counts.tsv'),reference='WT',design_terms=['condition'],expected_libraries=6,expected_conditions=2,replicates_per_condition=3,minimum_sum=10,contrasts=[dict(name='M',numerator='M',denominator='WT')])
def execute(name,cfg,success):
    cfg=dict(cfg,out=str(out/name)); fn=out/(name+'.json'); fn.write_text(json.dumps(cfg))
    env=os.environ.copy()
    if os.name=='nt': env['LC_ALL']='English_United States.utf8'
    run=subprocess.run([a.rscript,'--vanilla',str(script),str(fn)],capture_output=True,text=True,encoding='utf-8',env=env)
    (out/(name+'.log')).write_text(run.stdout+run.stderr,encoding='utf-8')
    assert (run.returncode==0)==success,(name,run.stderr[-2000:])
    if success:
        d=pd.read_csv(out/name/'M.tsv',sep='\t')
        assert d.log2FoldChange.iloc[:35].median()>1
    print(name,'PASS')
execute('integer_counts',base,True)
spike=pd.DataFrame(dict(sample=samples,aligned_pairs=[100,120,80,100,120,80],input_pg=[5]*6))
spike.to_csv(out/'spike.tsv',sep='\t',index=False)
import hashlib
execute('external_spike',dict(base,spikein=str(out/'spike.tsv'),spikein_identity='SYNTHETIC_REFERENCE',
                             spikein_reference_sha256=hashlib.sha256(b'SYNTHETIC').hexdigest()),True)
sf=pd.read_csv(out/'external_spike/size_factors.tsv',sep='\t').size_factor
assert np.allclose(sf,[1,1.2,.8,1,1.2,.8])
execute('wrong_cohort',dict(base,expected_libraries=26),False)
bad=meta.copy(); bad.replicate_kind='technical'; bad.biological_unit=['WT']*3+['M']*3
bad.to_csv(out/'technical.tsv',sep='\t',index=False)
execute('technical_guard',dict(base,samples=str(out/'technical.tsv')),False)
files={}
for s in samples:
    z=pd.DataFrame()
    z['gene_id']=df.id; z['transcript_id(s)']=df.id
    z['length']=1000; z['effective_length']=800; z.loc[0,'effective_length']=0
    z['expected_count']=df[s]+.2; z['TPM']=z.expected_count/z.expected_count.sum()*1e6; z['FPKM']=z.TPM
    f=out/(s+'.genes.results'); z.to_csv(f,sep='\t',index=False); files[s]=str(f)
rsem=dict(base,rsem_files=files); rsem.pop('counts')
execute('rsem_tximport',rsem,True)
