"""Write manuscript input templates. These are not verified sample identities."""
from pathlib import Path
import json
import sys
import pandas as pd

out=Path(sys.argv[1]).resolve()
if out.exists() and any(out.iterdir()): raise SystemExit('Output must be empty')
out.mkdir(parents=True,exist_ok=True)
variants=['Y4800A','V4834A','D4832N','R4828H','R4779G','E4808K','E4792D','T4803A','R4777W','N4848S','Y4774H','Y4884C']
cfg=dict(schema_version=1,analysis_id='KMT2C_CURRENT_REQUIRES_VERIFIED_INPUTS',assembly='GRCh38',rnaseq={})
for day,groups in [('D0',variants),('D7',variants[:4])]:
    rows=[]; files={}
    for group in ['WT']+groups:
        for rep in [1,2]:
            sample=f'{group}_{day}_{rep}'
            rows.append(dict(sample=sample,condition=f'{group}-{day}',replicate_kind='CONFIRM',biological_unit='CONFIRM',clone=group))
            files[sample]=f'input/rsem/{sample}.genes.results'
    pd.DataFrame(rows).to_csv(out/f'samples_{day}.tsv',sep='\t',index=False)
    cfg['rnaseq'][day]=dict(model_id=f'{day}-{len(rows)}-single-WT',gene_symbols='input/gene_symbols.tsv',fit=dict(samples=f'samples_{day}.tsv',rsem_files=files,
       reference=f'WT-{day}',design_terms=['condition'],expected_libraries=len(rows),expected_conditions=len(groups)+1,
       allowed_conditions=[f'{g}-{day}' for g in ['WT']+groups],replicates_per_condition=2,minimum_sum=10,alpha=.05,
       contrasts=[dict(name=v,numerator=f'{v}-{day}',denominator=f'WT-{day}') for v in groups]))
cfg['cuttag']=dict(id_column='PeakID',expected_regions=27373,regions='input/consensus_hg38.bed',
                  contrasts={v:f'input/cuttag/{v}_vs_WT.tsv' for v in variants})
cfg['enhancer']=dict(assembly='GRCh38',wt_libraries=['input/WT_1.stringent.bed','input/WT_2.stringent.bed'],h3k27ac='input/GSE165749_hg38.bed',
                     expected=dict(wt_supported=15262,active=8568,reference=7426,wt_supported_reference_loss=13148))
cfg['epimap']=dict(biosample='BSS01562',assembly='GRCh38',aggregation='minimum_lfc',state_table='input/BSS01562_midpoint_states.tsv',
                    links='input/BSS01562_region_links.tsv',neuro_gene_ids='input/neuro_GOALL_genes.tsv',rna_module='D0',display_genes=40)
cfg['immunofluorescence']=dict(fields='input/immunofluorescence_fields.tsv',reference='WT')
cfg['rnaseq']['D7']['ora']=dict(universe='input/D7_expressed_genes.tsv',id_mapping='input/Ensembl_Entrez.tsv',
                               gmt={k:f'input/{k}.gmt' for k in ['GO_BP','GO_CC','GO_MF','Reactome','KEGG_LEGACY','WikiPathways']},min_size=10,max_size=500)
cfg['developmental']=dict(covariates='input/consensus_covariates.tsv',iterations=10000,references=[])
refs=[('E081_Enhancer15','GRCh38','17 GW fetal brain; male enhancer states'),('E082_Enhancer15','GRCh38','17 GW fetal brain; female enhancer states'),
      ('GSE63634_H3K27ac','hg19','12-week fetal brain; H3K27ac'),('GSE63634_H3K4me1','hg19','12-week fetal brain; H3K4me1'),
      ('GSE63634_dual_marked','hg19','12-week fetal brain; both marks'),('GSE63648_7pcw','hg19','7 pcw cortex; H3K27ac'),
      ('GSE63648_8_5pcw','hg19','8.5 pcw cortex; H3K27ac'),('GSE63648_12Fpcw','hg19','12 pcw frontal cortex; H3K27ac'),
      ('GSE63648_12Opcw','hg19','12 pcw occipital cortex; H3K27ac'),('GSE63648_any_stage','hg19','7-12 pcw stage/region union; H3K27ac')]
for ref,assembly,label in refs:
    cfg['developmental']['references'].append(dict(name=ref,assembly=assembly,sample_label=label,query_bed=f'input/consensus_{assembly}.bed',beds=[f'input/{ref}.bed'],seed=20261021 if ref.startswith('GSE63648') else 20261016))
(out/'study.json').write_text(json.dumps(cfg,indent=2),encoding='utf-8')
(out/'README.txt').write_text('TEMPLATES ONLY. Replace sample IDs and paths with verified records. Confirm biological_unit and replicate_kind explicitly. The latest D0 and D7 files are not provided here. EpiMap aggregation must be reconciled with the final manuscript. Do not relabel an old 28-library fit. Remove only modules you intentionally exclude and document why.\n')
print(out/'study.json')
