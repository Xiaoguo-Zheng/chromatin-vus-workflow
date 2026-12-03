"""Adapt the author's local October figure-code data without publishing it.

Usage: python analysis/scripts/import_legacy_20261027.py SOURCE_DATA OUT
SOURCE_DATA is the data/ directory of KMT2C_figure_code, not arbitrary current data.
"""
from pathlib import Path
import json
import sys
import pandas as pd
import numpy as np

source,out=map(lambda p:Path(p).resolve(),sys.argv[1:3])
if out.exists() and any(out.iterdir()): raise SystemExit('Output must be empty')
out.mkdir(parents=True,exist_ok=True)
def save(d,name):
    d.to_csv(out/name,sep='\t',index=False,na_rep='NA')
    return name
order=['Y4800A','V4834A','D4832N','R4828H','R4779G','E4808K','E4792D','T4803A','R4777W','N4848S','Y4774H','Y4884C']
ct=pd.read_csv(source/'cuttag/consensus_peak_counts.tsv.gz',sep='\t')
regions=ct[['Chr','Start','End','PeakID']].copy()
regions.Chr='chr'+regions.Chr.astype(str).str.replace('^chr','',regex=True)
regions.to_csv(out/'consensus.bed',sep='\t',index=False,header=False)
counts=ct.drop(columns=['Chr','Start','End','Length_bp']).rename(columns={'PeakID':'region_id'})
save(counts,'counts.tsv.gz')
def normalize_bed(path,name):
    d=pd.read_csv(path,sep='\t',header=None)
    d[0]='chr'+d[0].astype(str).str.replace('^chr','',regex=True)
    d.to_csv(out/name,sep='\t',index=False,header=False)
    return name
wt=normalize_bed(source/'cuttag/WT_supported_regions.bed','wt.bed')
public=normalize_bed(source/'cuttag/public_SHSY5Y_H3K27ac.bed.gz','public.bed.gz')
sf=pd.read_csv(source/'cuttag/spikein_size_factors.tsv',sep='\t').set_index('sample').DESeq2_sizeFactor
tss=pd.read_csv(source/'fetal/consensus_TSS_distance.tsv',sep='\t').set_index('PeakID')
cv=pd.DataFrame(dict(region_id=ct.PeakID,chrom=regions.Chr,length_hg38=ct.Length_bp,
                    wt_signal=(ct.SY5Y_WT_1/sf.SY5Y_WT_1+ct.SY5Y_WT_2/sf.SY5Y_WT_2)/2,
                    tss_distance=np.abs(tss.loc[ct.PeakID,'Distance_bp'].to_numpy())))
save(cv,'covariates.tsv.gz')
cfg=dict(schema_version=1,analysis_id='archive-20261027-28-libraries-not-current-D0',assembly='GRCh38',
         cuttag=dict(contrasts={v:str(source/'cuttag'/f'{v}_vs_WT.tsv.gz') for v in order},expected_regions=27373,
                     regions='consensus.bed',counts='counts.tsv.gz'),
         enhancer=dict(assembly='GRCh38',wt_supported=wt,h3k27ac=public,
                       expected=dict(universe=27373,wt_supported=15262,public_peaks=105436,active=8568,reference=7426,wt_supported_reference_loss=13148)),
         rnaseq={'archive_D0':dict(model_id='historical-28-WT-WT2',contrasts={v:str(source/'rnaseq'/f'{v}_vs_{"WT" if v=="Y4800A" else "WT2"}.tsv.gz') for v in order})},
         developmental=dict(covariates='covariates.tsv.gz',iterations=10000,references=[]),checks=[])
fg=pd.read_csv(source/'fetal/figure_FG_all_values.tsv',sep='\t')
bg=pd.read_csv(source/'fetal/figure_H_all_values.tsv',sep='\t')
for file in ['fetal_per_region.tsv.gz','cortical_per_region.tsv.gz']:
    d=pd.read_csv(source/'fetal'/file,sep='\t')
    if file.startswith('cortical'):
        d=d[d.reference.str.startswith('GSE63648')]
    for ref,z in d.groupby('reference',sort=False):
        name=save(z.rename(columns={'PeakID':'region_id'}),ref+'.tsv.gz')
        cfg['developmental']['references'].append(dict(name=ref,assembly='GRCh38' if ref.startswith('E0') else 'hg19',
             sample_label=bg[bg.reference==ref].iloc[0].sample_label,per_region=name,
             seed=20261021 if ref.startswith('GSE63648') else 20261016))
save(fg,'expected_developmental.tsv')
save(bg,'expected_background.tsv')
expected=pd.read_csv(source/'expected/enhancer_burdens.tsv',sep='\t').rename(columns={'Variant':'variant','Loss_regions':'Loss','Gain_regions':'Gain','Loss_overlapping_reference':'reference_loss','Differential_overlapping_WT_annotation':'active_differential'})
save(expected,'expected_enhancer.tsv')
threshold=pd.read_csv(source/'expected/threshold_sensitivity.tsv',sep='\t').rename(columns={'Genotype':'variant','abs_log2FC_cutoff':'cutoff'})
save(threshold,'expected_thresholds.tsv')
cfg['checks']=[dict(output='developmental_overlap.tsv',expected='expected_developmental.tsv',keys=['reference','definition','set'],columns=['n','hits','percent']),
               dict(output='developmental_matched_background.tsv',expected='expected_background.tsv',keys=['reference','definition'],columns=['observed_hits','expected_hits','observed_over_expected'],tolerance=1e-8),
               dict(output='enhancer_burdens.tsv',expected='expected_enhancer.tsv',keys=['variant'],columns=['Loss','Gain','reference_loss','active_differential']),
               dict(output='cuttag_thresholds.tsv',expected='expected_thresholds.tsv',keys=['variant','cutoff'],columns=['Loss','Gain'])]
(out/'study.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
print(out/'study.json')
