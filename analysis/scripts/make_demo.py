"""Create synthetic inputs exercising study analyses. These are NOT paper data."""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd

p=argparse.ArgumentParser(description=__doc__); p.add_argument('out'); p.add_argument('--rscript')
a=p.parse_args(); out=Path(a.out).resolve()
if out.exists() and any(out.iterdir()): raise SystemExit('Output must be empty')
out.mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(42)
def save(d,name):
    d.to_csv(out/name,sep='\t',index=False,na_rep='NA'); return name
n=180; ids=[f'p{i}' for i in range(n)]
reg=pd.DataFrame(dict(chrom=['chr1']*n,start=np.arange(n)*100,end=np.arange(n)*100+80,region_id=ids))
reg.to_csv(out/'regions.bed',sep='\t',index=False,header=False)
reg.iloc[:140].to_csv(out/'wt.bed',sep='\t',index=False,header=False)
reg.iloc[::2,:3].to_csv(out/'public.bed',sep='\t',index=False,header=False)
variants=['Y4800A','V4834A','D4832N','N4848S']; cut={}; rna={}
genes=[f'ENSG{i:011d}' for i in range(80)]
for v,mean in zip(variants,[-1.5,-1.3,-.8,-.1]):
    cut[v]=save(pd.DataFrame(dict(PeakID=ids,log2FoldChange=rng.normal(mean,.35,n),padj=rng.choice([.001,.01,.04,.2,np.nan],n))),v+'_ct.tsv')
    rna[v]=save(pd.DataFrame(dict(gene_id=genes,SYMBOL=[f'GENE{i}' if i%4 else g for i,g in enumerate(genes)],log2FoldChange=rng.normal(0,1.4,80),padj=rng.choice([1e-60,.001,.01,.2,np.nan],80))),v+'_rna.tsv')
save(pd.DataFrame(dict(region_id=ids,chrom=reg.chrom,length_hg38=[80]*n,wt_signal=rng.uniform(0,200,n),tss_distance=rng.integers(0,100000,n))),'covariates.tsv')
save(pd.DataFrame(dict(region_id=ids,state=['EnhA1' if i%3 else 'TssA' for i in range(n)])),'states.tsv')
save(pd.DataFrame(dict(region_id=ids,gene_id=[genes[i%80] for i in range(n)],score=rng.uniform(.1,.9,n))),'links.tsv')
save(pd.DataFrame({'gene_id':genes}),'universe.tsv')
(out/'terms.gmt').write_text('synapse\tSYNTHETIC\t'+'\t'.join(genes[:30])+'\nother\tSYNTHETIC\t'+'\t'.join(genes[30:60])+'\n')
cfg=dict(schema_version=1,analysis_id='SYNTHETIC-NOT-PAPER-DATA',assembly='GRCh38',permutations=99,
         cuttag=dict(contrasts=cut,regions='regions.bed'),enhancer=dict(assembly='GRCh38',wt_supported='wt.bed',h3k27ac='public.bed'),
         rnaseq=dict(D0=dict(model_id='SYNTHETIC',contrasts=rna,ora=dict(universe='universe.tsv',gmt=dict(GO='terms.gmt')))),
         developmental=dict(covariates='covariates.tsv',iterations=100,references=[dict(name='E081_demo',sample_label='Synthetic reference',assembly='GRCh38',query_bed='regions.bed',beds=['public.bed'])]),
         epimap=dict(biosample='BSS01562',assembly='GRCh38',aggregation='minimum_lfc',state_table='states.tsv',links='links.tsv',rna_module='D0'))
if a.rscript:
    cfg['rscript']=a.rscript
    fields=[]
    for i,v in enumerate(['WT']+variants):
        for batch in range(3):
            for field in range(6):
                fields.append(dict(genotype=v,experiment=f'b{batch}',field=field,marker='MAP2',day=7,total=100,positive=int(rng.integers(10,25)+3*i+batch)))
    save(pd.DataFrame(fields),'fields.tsv'); cfg['immunofluorescence']=dict(fields='fields.tsv',reference='WT')
(out/'study.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
print(out/'study.json')
