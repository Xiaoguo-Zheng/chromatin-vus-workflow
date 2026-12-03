import json
from pathlib import Path
import numpy as np
import pandas as pd
import pytest
from chromatin_vus.study.core import (overlaps, intersection_intervals, conditional_background,
                                     differential, calls, Context, validate_regions, quantile_bin)
from chromatin_vus.study.analysis import rna, variant_selection, ora, epimap


def regions(rows):
    return pd.DataFrame(rows,columns=['chrom','start','end','region_id'])


def test_half_open_coverage_and_union():
    q=regions([('chr1',10,20,'a'),('chr1',20,30,'b'),('chr2',0,10,'c')])
    ref=regions([('chr1',12,15,'x'),('chr1',14,18,'y'),('chr1',0,10,'z')])
    d=overlaps(q,ref)
    assert d.overlap_bp.tolist()==[6,0,0]
    assert d.midpoint_overlap.tolist()==[True,False,False]
    assert d.overlap_fraction.tolist()==[.6,0,0]


def test_base_pair_replicate_intersection():
    a=regions([('chr1',0,10,'a'),('chr1',8,15,'b')])
    b=regions([('chr1',5,12,'c'),('chr1',15,20,'d')])
    assert intersection_intervals(a,b).to_dict('records')==[dict(chrom='chr1',start=5,end=12)]


def test_validation_and_constant_covariates():
    with pytest.raises(ValueError): validate_regions(regions([('1',0,10,'x')]))
    with pytest.raises(ValueError): validate_regions(regions([('chr1',0,10,'x'),('chr1',1,9,'x')]))
    assert quantile_bin([1,1,1]).tolist()==[0,0,0]
    assert quantile_bin([0,1,2,3]).tolist()==[0,0,1,2]


def test_conditional_expectation_hand_calculation():
    cv=pd.DataFrame(dict(chrom=['chr1']*4+['chr2']*2,length_hg38=[10]*6,wt_signal=[1]*6,tss_distance=[10]*6))
    d=conditional_background(cv,[1,1,0,0,1,0],[1,0,1,0,1,0],iterations=100,seed=42)
    assert d['expected_hits']==1.5
    assert d['observed_hits']==2
    assert d['observed_over_expected']==pytest.approx(4/3)


def test_na_padj_and_threshold_boundaries(tmp_path):
    p=tmp_path/'de.tsv'
    pd.DataFrame(dict(id=['a','b','c','d'],log2FoldChange=[-1,-2,1,1],padj=[.049,np.nan,.05,0])).to_csv(p,sep='\t',index=False)
    d=differential(p,'id'); lo,ga=calls(d)
    assert lo.tolist()==[True,False,False,False]
    assert ga.tolist()==[False,False,False,True]


def context(tmp_path):
    p=tmp_path/'config.json'; p.write_text('{}')
    return Context(p,tmp_path/'out')


def test_rna_direction_unions_ens_only_excluded_from_labels(tmp_path):
    for variant,lfc in [('A',[-2,2,2]),('B',[2,2,0])]:
        pd.DataFrame(dict(gene_id=['ENSG1','ENSG2','ENSG3'],SYMBOL=['ENSG1','ABC','DEF'],log2FoldChange=lfc,padj=[.01,.02,.01])).to_csv(tmp_path/(variant+'.tsv'),sep='\t',index=False)
    ctx=context(tmp_path)
    result=rna(ctx,dict(model_id='synthetic',contrasts={'A':'A.tsv','B':'B.tsv'}),'D0')
    assert result['counts'].total.tolist()==[3,2]
    assert 'ENSG1' in set(result['sig'].id)
    assert 'ENSG1' not in set(result['labels'].id)
    assert result['memberships'].set_index('gene_id').loc['ENSG1','direction']=='discordant'
    assert result['memberships'].set_index('gene_id').loc['ENSG3','direction']=='up'


def test_missing_af_not_absence_or_numeric_selection(tmp_path):
    p=tmp_path/'v.tsv'
    pd.DataFrame(dict(variant=['a','b','c'],clinvar=['VUS']*3,REVEL=[.9]*3,ConSurf=[9]*3,AF=[0,np.nan,np.nan],manual_include=[False,False,True],manual_reason=['','','historical evidence'])).to_csv(p,sep='\t',index=False)
    d=variant_selection(context(tmp_path),dict(table='v.tsv',clinvar_snapshot='2025-01',gnomad_version='2.1.1'))
    assert d.numeric_pass.tolist()==[True,False,False]
    assert d.selected.tolist()==[True,False,True]


def test_ora_includes_zero_hit_terms_in_bh(tmp_path):
    pd.DataFrame({'gene_id':['a','b','c','d']}).to_csv(tmp_path/'u.tsv',sep='\t',index=False)
    (tmp_path/'g.gmt').write_text('hit\tdesc\ta\nbg\tdesc\tb\n')
    result={'results':{'A':pd.DataFrame(index=['a','b','c','d'])},'memberships':pd.DataFrame(dict(gene_id=['a'],direction=['up']))}
    ctx=context(tmp_path)
    ora(ctx,dict(universe='u.tsv',gmt={'GO':'g.gmt'},min_size=1,max_size=10),result,'D7')
    d=pd.read_csv(ctx.out/'tables/D7_ORA.tsv',sep='\t').query('direction == "up"')
    assert d.set_index('term').loc['hit','pvalue']==.25
    assert d.set_index('term').loc['hit','padj']==.5


def test_epimap_requires_state_filter_and_explicit_aggregation(tmp_path):
    pd.DataFrame(dict(region_id=['p1','p2','p3'],state=['EnhA1','EnhA2','TssA'])).to_csv(tmp_path/'s.tsv',sep='\t',index=False)
    pd.DataFrame(dict(region_id=['p1','p2','p3'],gene_id=['ENSG1','ENSG1','ENSG2'],score=[.8,.9,1])).to_csv(tmp_path/'l.tsv',sep='\t',index=False)
    ids=['p1','p2','p3']
    ct={'regions':regions([('chr1',0,10,'p1'),('chr1',10,20,'p2'),('chr1',20,30,'p3')]),
        'loss':pd.DataFrame({'Y4800A':[True]*3},index=ids),
        'results':{'Y4800A':pd.DataFrame(dict(id=ids,log2FoldChange=[-3,-1,-5]),index=ids)}}
    en={'reference_ids':ids}
    for mode,expected in [('minimum_lfc',-3),('highest_link_score',-1)]:
        ctx=context(tmp_path)
        epimap(ctx,dict(biosample='BSS01562',assembly='GRCh38',aggregation=mode,state_table='s.tsv',links='l.tsv'),ct,en,None)
        d=pd.read_csv(ctx.out/'tables/epimap_active_reference_paired_effects.tsv',sep='\t')
        assert d.gene_id.tolist()==['ENSG1']
        assert d.cuttag_log2FC.tolist()==[expected]


def test_ora_entrez_deduplication(tmp_path):
    pd.DataFrame({'gene_id':['a','b','c']}).to_csv(tmp_path/'u.tsv',sep='\t',index=False)
    pd.DataFrame(dict(gene_id=['a','b','c'],analysis_id=['1','1','2'])).to_csv(tmp_path/'map.tsv',sep='\t',index=False)
    (tmp_path/'g.gmt').write_text('one\tdesc\t1\ntwo\tdesc\t2\n')
    result={'results':{'A':pd.DataFrame(index=['a','b','c'])},'memberships':pd.DataFrame(dict(gene_id=['a','b'],direction=['up','up']))}
    ctx=context(tmp_path)
    ora(ctx,dict(universe='u.tsv',id_mapping='map.tsv',gmt={'GO':'g.gmt'},min_size=1),result,'D7')
    d=pd.read_csv(ctx.out/'tables/D7_ORA.tsv',sep='\t').query('direction == "up"')
    assert d.N.tolist()==[2,2]
    assert d.n.tolist()==[1,1]


def test_structure_rotation_translation_invariance(tmp_path):
    from chromatin_vus.study.structure import run_structure
    rng=np.random.default_rng(4); coords=rng.normal(size=(11,3))*4
    rot=np.array([[0,1,0],[-1,0,0],[0,0,1]])
    for name,x in [('wt',coords),('mut',coords@rot+np.array([3,4,2]))]:
        lines=[]
        for i,(a,b,c) in enumerate(x,1):
            lines.append(f'ATOM  {i:5d}  CA  ALA A{i:4d}    {a:8.3f}{b:8.3f}{c:8.3f}  1.00 90.00           C  ')
        (tmp_path/(name+'.pdb')).write_text('\n'.join(lines)+'\nEND\n')
    pd.DataFrame([dict(variant='synthetic',seed=1,wt_file='wt.pdb',mutant_file='mut.pdb',chain='A',model_residue=6)]).to_csv(tmp_path/'manifest.tsv',sep='\t',index=False)
    ctx=context(tmp_path);run_structure(ctx,dict(manifest='manifest.tsv'))
    d=pd.read_csv(ctx.out/'tables/structure_seed_metrics.tsv',sep='\t')
    assert d.local_CA_RMSD.iloc[0]<.002


def test_prepare_epimap_midpoint_not_any_state_overlap(tmp_path):
    from chromatin_vus.study.prepare import epimap_links
    (tmp_path/'q.bed').write_text('chr1\t0\t10\tp1\nchr1\t10\t20\tp2\n')
    (tmp_path/'states.bed').write_text('chr1\t0\t5\t7_EnhA1\nchr1\t5\t20\t1_TssA\n')
    pd.DataFrame([dict(chrom='chr1',start=8,end=12,gene_id='ENSG1',score=.8)]).to_csv(tmp_path/'links.tsv',sep='\t',index=False)
    epimap_links(tmp_path/'q.bed',tmp_path/'states.bed',tmp_path/'links.tsv',tmp_path/'prepared')
    states=pd.read_csv(tmp_path/'prepared/midpoint_states.tsv',sep='\t')
    assert states.state.tolist()==['TssA','TssA']
    assert len(pd.read_csv(tmp_path/'prepared/region_links.tsv',sep='\t'))==2
