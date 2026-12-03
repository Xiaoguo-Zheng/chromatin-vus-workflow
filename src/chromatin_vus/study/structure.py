"""Seed-matched C-alpha geometry from author-supplied PDB/mmCIF files.

This computes geometry, not affinity, catalysis, AlphaFold models or DynaMut2.
Residue numbering must be supplied explicitly; no hidden sequence alignment.
"""
import numpy as np
import pandas as pd
from Bio.PDB import PDBParser, MMCIFParser, Superimposer
from .core import require, table


def atoms(path, chain):
    parser=MMCIFParser(QUIET=True) if path.suffix.lower() in [".cif",".mmcif"] else PDBParser(QUIET=True)
    model=parser.get_structure("model",str(path))[0]
    require(chain in model,"Missing requested structural chain")
    result={r.id[1]:r["CA"] for r in model[chain] if r.id[0]==" " and r.id[2]==" " and "CA" in r}
    require(len(result)>2,"Too few C-alpha atoms")
    return result


def run_structure(ctx,cfg):
    d=table(ctx.path(cfg["manifest"]),["variant","seed","wt_file","mutant_file","chain","model_residue"],None)
    require(not d.duplicated(["variant","seed"]).any(),"Duplicate structure variant/seed")
    rows=[]
    for row in d.itertuples():
        wt,mut=atoms(ctx.path(row.wt_file),str(row.chain)),atoms(ctx.path(row.mutant_file),str(row.chain))
        require(set(wt)==set(mut),"WT/mutant residue numbers must match; supply matched SET/post-SET models")
        keys=sorted(wt); fit=Superimposer(); fit.set_atoms([wt[k] for k in keys],[mut[k] for k in keys])
        rot,tran=fit.rotran
        local=[k for k in keys if abs(k-int(row.model_residue))<=5]
        require(int(row.model_residue) in local,"Variant not in supplied model numbering")
        a=np.array([wt[k].coord for k in local]); b=np.array([mut[k].coord@rot+tran for k in local])
        rows.append(dict(variant=row.variant,seed=row.seed,global_CA_RMSD=fit.rms,
                         local_CA_RMSD=np.sqrt(np.mean(np.sum((a-b)**2,axis=1))),n_local_CA=len(local)))
    values=pd.DataFrame(rows); ctx.save(values,"structure_seed_metrics")
    ctx.save(values.groupby("variant",sort=False).agg(n_seeds=("seed","nunique"),local_RMSD_median=("local_CA_RMSD","median"),global_RMSD_median=("global_CA_RMSD","median")).reset_index(),"structure_summary")
