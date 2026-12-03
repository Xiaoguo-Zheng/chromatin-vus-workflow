"""Explicit interval preprocessing. No automatic assembly guessing."""
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
from .core import bed, table, require, write, sha256


def unique_liftover(input_bed, chain, output_bed, executable="liftOver", min_match=.95):
    q = bed(input_bed, ids=True)
    out = Path(output_bed)
    require(not out.exists(), "liftOver output exists")
    out.parent.mkdir(parents=True, exist_ok=True)
    raw, unmapped = out.with_suffix(".raw.bed"), out.with_suffix(".unmapped.bed")
    # -multiple exposes mappings that must then be excluded, not chosen arbitrarily.
    cmd = [executable, f"-minMatch={min_match}", "-multiple", str(input_bed), str(chain), str(raw), str(unmapped)]
    subprocess.run(cmd, check=True)
    d = pd.read_csv(raw, sep="\t", header=None, names=["chrom","start","end","region_id"])
    dup = d.region_id.duplicated(keep=False)
    canonical = d.chrom.str.match(r"^chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)$")
    keep = d.loc[~dup & canonical & (d.end>d.start)]
    require(set(keep.region_id) <= set(q.region_id), "liftOver changed region IDs")
    keep.to_csv(out, sep="\t", index=False, header=False)
    write(pd.DataFrame({"region_id":sorted(set(q.region_id)-set(keep.region_id)),"status":"unmapped_noncanonical_or_multimapped"}),out.with_suffix(".excluded.tsv"))
    import json
    out.with_suffix(".provenance.json").write_text(json.dumps(dict(command=cmd,input_sha256=sha256(input_bed),chain_sha256=sha256(chain),input_n=len(q),retained_n=len(keep)),indent=2),encoding="utf-8")


def interval_pairs(query, reference):
    rows = []
    for chrom, q in query.groupby("chrom",sort=False):
        r = reference[reference.chrom==chrom].sort_values("start")
        starts, ends, rix = r.start.to_numpy(), r.end.to_numpy(), r.index.to_numpy()
        for ix, z in q.iterrows():
            hi = np.searchsorted(starts,z.end,side="left")
            use = rix[:hi][ends[:hi]>z.start]
            rows.extend((ix,j) for j in use)
    return rows


def epimap_links(regions, states_bed, links_table, out):
    """Produce midpoint states and region-to-gene links from explicit hg38 inputs."""
    q = bed(regions,ids=True)
    states = pd.read_csv(states_bed,sep="\t",header=None,usecols=range(4),names=["chrom","start","end","state"])
    from .core import validate_regions
    states = validate_regions(states,ids=False)
    mid = q.copy(); mid.start=(q.start+q.end)//2; mid.end=mid.start+1
    state_hits=interval_pairs(mid,states)
    annotated = pd.DataFrame([(q.iloc[i].region_id, str(states.loc[j,"state"]).split("_",1)[-1]) for i,j in state_hits],columns=["region_id","state"])
    require(not annotated.region_id.duplicated().any(), "Overlapping ChromHMM segments assign multiple midpoint states")
    annotated=q[["region_id"]].merge(annotated,on="region_id",how="left").fillna({"state":"Unannotated"})
    links=table(links_table,["chrom","start","end","gene_id","score"])
    links=validate_regions(links,ids=False)
    pairs=interval_pairs(q,links)
    result=pd.DataFrame([(q.iloc[i].region_id,links.loc[j,"gene_id"],links.loc[j,"score"]) for i,j in pairs],columns=["region_id","gene_id","score"])
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    require(not (out/"region_links.tsv").exists(),"EpiMap output exists")
    write(annotated,out/"midpoint_states.tsv"); write(result,out/"region_links.tsv")


def main(argv=None):
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="task",required=True)
    lo=sub.add_parser("liftover")
    lo.add_argument("input"); lo.add_argument("chain"); lo.add_argument("output")
    lo.add_argument("--executable",default="liftOver"); lo.add_argument("--min-match",type=float,default=.95)
    ep=sub.add_parser("epimap")
    ep.add_argument("regions"); ep.add_argument("states"); ep.add_argument("links"); ep.add_argument("out")
    a=p.parse_args(argv)
    if a.task=="liftover": unique_liftover(a.input,a.chain,a.output,a.executable,a.min_match)
    else: epimap_links(a.regions,a.states,a.links,a.out)

if __name__=="__main__": main()
