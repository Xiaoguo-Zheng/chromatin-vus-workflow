"""Manuscript numerical analyses; no reported results are substituted for inputs."""
import numpy as np
import pandas as pd
from scipy import stats
from .core import (require, table, bed, validate_regions, differential, calls, overlaps,
                   conditional_background, intersection_intervals, merged_intervals)


def cuttag(ctx, cfg):
    results = {v: differential(ctx.path(p), cfg.get("id_column", "PeakID"))
               for v, p in cfg["contrasts"].items()}
    require(len(results) > 0, "No CUT&Tag contrasts")
    ids = next(iter(results.values())).index
    for v, d in results.items():
        require(set(d.index) == set(ids), f"{v}: inconsistent consensus universe")
        results[v] = d.loc[ids]
    if "expected_regions" in cfg:
        require(len(ids) == cfg["expected_regions"], "Unexpected consensus size")
    alpha, cutoff = cfg.get("alpha", .05), cfg.get("lfc_cutoff", 1.)
    loss = pd.DataFrame({v: calls(d, cutoff, alpha)[0] for v, d in results.items()})
    gain = pd.DataFrame({v: calls(d, cutoff, alpha)[1] for v, d in results.items()})
    burden = pd.DataFrame({"variant": list(results), "Loss": loss.sum(), "Gain": gain.sum()}).reset_index(drop=True)
    burden["median_log2FC"] = [d.log2FoldChange.median() for d in results.values()]
    ctx.save(burden, "cuttag_burdens")
    ctx.save(loss.rename_axis("region_id").reset_index(), "cuttag_loss_membership")
    threshold = []
    for v, d in results.items():
        for c in cfg.get("cutoffs", [.5, 1, 1.5, 2]):
            lo, ga = calls(d, c, alpha)
            threshold.append(dict(variant=v, cutoff=c, Loss=int(lo.sum()), Gain=int(ga.sum())))
    ctx.save(pd.DataFrame(threshold), "cuttag_thresholds")
    jac = pd.DataFrame(np.nan, index=loss.columns, columns=loss.columns)
    for a in jac.index:
        for b in jac.columns:
            union = (loss[a] | loss[b]).sum()
            jac.loc[a, b] = (loss[a] & loss[b]).sum() / union if union else np.nan
    ctx.save(jac.rename_axis("variant").reset_index(), "cuttag_jaccard")
    masks = loss.apply(lambda row: "|".join(loss.columns[row.to_numpy()]), axis=1)
    exact = masks[masks != ""].value_counts().rename_axis("members").reset_index(name="count")
    ctx.save(exact, "cuttag_exact_intersections")
    shared_names = cfg.get("shared_loss", ["Y4800A", "V4834A"])
    require(set(shared_names) <= set(loss), "Missing named Shared Loss contrasts")
    shared = loss[shared_names].all(axis=1)
    ctx.save(pd.DataFrame({"region_id": ids[shared]}), "shared_loss_ids")
    regions = None
    if cfg.get("regions"):
        regions = bed(ctx.path(cfg["regions"]), ids=True).set_index("region_id", drop=False)
        require(set(regions.index) == set(ids), "Consensus BED IDs differ from differential universe")
        regions = regions.loc[ids].reset_index(drop=True)
    if cfg.get("counts"):
        require(regions is not None, "PCA requires consensus BED")
        ct = table(ctx.path(cfg["counts"]), ["region_id"], "region_id").set_index("region_id")
        require(set(ct.index) == set(ids), "Counts IDs differ from consensus")
        m = ct.loc[ids].apply(pd.to_numeric).to_numpy()
        require(np.isfinite(m).all() and (m >= 0).all() and np.equal(m, np.floor(m)).all(), "Counts must be nonnegative integers")
        rpk = m / (regions.end-regions.start).to_numpy()[:, None] * 1000
        require((rpk.sum(axis=0) > 0).all(), "Empty count library")
        tpm = rpk/rpk.sum(axis=0)*1e6
        z = tpm.T - tpm.T.mean(axis=0)
        u, s, _ = np.linalg.svd(z, full_matrices=False)
        pca = pd.DataFrame(u[:, :2]*s[:2], columns=["PC1", "PC2"])
        pca.insert(0, "sample", ct.columns)
        ctx.save(pca, "cuttag_unlogged_TPM_PCA")
        ctx.save(pd.DataFrame({"PC": np.arange(1, len(s)+1), "variance_fraction": s*s/(s*s).sum()}), "cuttag_PCA_variance")
    return dict(results=results, loss=loss, gain=gain, burden=burden, jac=jac,
                intersections=exact, shared=shared, regions=regions, thresholds=pd.DataFrame(threshold))


def enhancer(ctx, cfg, ct):
    require(ct is not None and ct["regions"] is not None, "Enhancer module requires CUT&Tag + regions BED")
    universe = ct["regions"]
    if cfg.get("wt_libraries"):
        require(len(cfg["wt_libraries"]) == 2, "Expected two WT peak libraries")
        flags = [overlaps(universe, bed(ctx.path(p))).overlap_bp.to_numpy() > 0 for p in cfg["wt_libraries"]]
        wt = universe.loc[flags[0] & flags[1]].copy()
    else:
        supplied = bed(ctx.path(cfg["wt_supported"]), ids=True)
        require(set(supplied.region_id) <= set(universe.region_id), "WT IDs not in consensus")
        wt = universe.set_index("region_id", drop=False).loc[supplied.region_id].reset_index(drop=True)
        require(np.array_equal(wt[["chrom", "start", "end"]].to_numpy(), supplied[["chrom", "start", "end"]].to_numpy()), "WT coordinates differ from consensus IDs")
    require(cfg["assembly"] == "GRCh38", "Map public and WT peaks to GRCh38 before intersection")
    public = bed(ctx.path(cfg["h3k27ac"]))
    active = wt.loc[overlaps(wt, public).overlap_bp.to_numpy() > 0].copy()
    refname = cfg.get("loss_reference", "Y4800A")
    require(refname in ct["loss"], "Unknown enhancer loss reference")
    ref_ids = active.region_id[ct["loss"].loc[active.region_id, refname].to_numpy()]
    ctx.save(active, "operational_active_regions")
    ctx.save(pd.DataFrame({"region_id": ref_ids}), "reference_region_ids")
    counts = dict(universe=len(universe), wt_supported=len(wt), public_peaks=len(public), active=len(active),
                  reference=len(ref_ids), wt_supported_reference_loss=int(ct["loss"].loc[wt.region_id, refname].sum()))
    ctx.save(pd.DataFrame([counts]), "enhancer_definition_counts")
    d = ct["burden"].copy()
    d["reference_loss"] = [int(ct["loss"].loc[ref_ids, v].sum()) for v in d.variant]
    d["active_differential"] = [int((ct["loss"] | ct["gain"]).loc[active.region_id, v].sum()) for v in d.variant]
    d["active_percent"] = 100*d.active_differential/(d.Loss+d.Gain).replace(0, np.nan)
    d["reference_percent"] = 100*d.reference_loss/len(ref_ids) if len(ref_ids) else np.nan
    ctx.save(d, "enhancer_burdens")
    for k, value in cfg.get("expected", {}).items():
        require(counts[k] == value, f"Enhancer definition mismatch {k}: {counts[k]} != {value}")
    return dict(burden=d, active=active, reference_ids=list(ref_ids))


def rna(ctx, cfg, label):
    require(cfg.get("model_id"), f"{label}: model_id required; do not mix 26-/28-library results")
    results = {v: differential(ctx.path(p), cfg.get("id_column", "gene_id")) for v, p in cfg["contrasts"].items()}
    if cfg.get('gene_symbols'):
        symbols=table(ctx.path(cfg['gene_symbols']),['gene_id','symbol'],'gene_id').set_index('gene_id').symbol
        for d in results.values():
            d[cfg.get('symbol_column','SYMBOL')]=d.id.map(symbols)
    ids = next(iter(results.values())).index
    for v, d in results.items():
        require(set(d.index) == set(ids), f"{label}/{v}: expected same fitted gene universe")
    counts, significant, labels = [], [], []
    all_status = {}
    for v, d in results.items():
        lo, up = calls(d, cfg.get("lfc_cutoff", 1), cfg.get("alpha", .05))
        counts.append(dict(variant=v, down=int(lo.sum()), up=int(up.sum()), total=int((lo|up).sum()), model_id=cfg["model_id"]))
        s = d.loc[lo|up].copy()
        s["variant"] = v
        s["direction"] = np.where(s.log2FoldChange < 0, "Downregulated", "Upregulated")
        s["symbol"] = s.get(cfg.get("symbol_column", "SYMBOL"), pd.Series(index=s.index, dtype=str)).fillna(s.id)
        s["significance"] = -np.log10(s.padj.clip(lower=np.finfo(float).tiny))
        significant.append(s)
        eligible = s[~s.symbol.str.match(r"^ENS", case=False)]
        for metric in ["padj", "lfc"]:
            sorted_s = eligible.assign(abs_lfc=eligible.log2FoldChange.abs()).sort_values(
                ["padj", "abs_lfc", "id"] if metric == "padj" else ["abs_lfc", "padj", "id"],
                ascending=[True, False, True] if metric == "padj" else [False, True, True])
            t = sorted_s.groupby("direction", sort=False).head(5).copy()
            t["ranking"] = metric
            labels.append(t)
        all_status[v] = pd.Series(np.where(lo, -1, np.where(up, 1, 0)), index=d.index).reindex(ids)
    counts, sig = pd.DataFrame(counts), pd.concat(significant, ignore_index=True)
    labs = pd.concat(labels, ignore_index=True)
    ctx.save(counts, label+"_DEG_counts")
    ctx.save(sig, label+"_significant_genes")
    ctx.save(labs, label+"_labels")
    matrix = pd.DataFrame(all_status)
    memberships = pd.DataFrame({"gene_id": matrix.index, "up_any": (matrix==1).any(axis=1), "down_any": (matrix==-1).any(axis=1),
                                 "up_all": (matrix==1).all(axis=1), "down_all": (matrix==-1).all(axis=1)})
    memberships["direction"] = np.where(memberships.up_any & ~memberships.down_any, "up",
                              np.where(memberships.down_any & ~memberships.up_any, "down",
                              np.where(memberships.up_any & memberships.down_any, "discordant", "not_significant")))
    ctx.save(memberships, label+"_direction_consistent_unions")
    return dict(results=results, counts=counts, sig=sig, labels=labs, memberships=memberships)


def compare_burdens(ctx, enhancer_result, rna_result, label, seed=20261021, permutations=99999):
    b = enhancer_result["burden"][["variant", "reference_loss"]].merge(rna_result["counts"], on="variant", validate="one_to_one")
    require(len(b) >= 3, "Need >=3 variant-level pairs")
    x, y = b.reference_loss.to_numpy(), b.total.to_numpy()
    if np.std(x) == 0 or np.std(y) == 0:
        pearson_r = pearson_p = rho = p = np.nan
    else:
        pearson_r, pearson_p = stats.pearsonr(x, y)
        rx, ry = stats.rankdata(x), stats.rankdata(y)
        rx, ry = rx-rx.mean(), ry-ry.mean()
        denom = np.linalg.norm(rx)*np.linalg.norm(ry)
        rho = np.dot(rx, ry)/denom
        rng = np.random.default_rng(seed)
        extreme = sum(abs(np.dot(rx, rng.permutation(ry))/denom) >= abs(rho)-1e-12 for _ in range(permutations))
        p = (extreme+1)/(permutations+1)
    ctx.save(b, label+"_chromatin_RNA_burdens")
    ctx.save(pd.DataFrame([dict(n=len(b), pearson_r=pearson_r, pearson_p=pearson_p, spearman_rho=rho,
                               permutation_p=p, seed=seed, permutations=permutations)]), label+"_correlation")


def developmental(ctx, cfg, ct):
    require(ct is not None, "Developmental comparisons require CUT&Tag Shared Loss")
    names=[r['name'] for r in cfg['references']]
    require(len(names)==len(set(names)), "Duplicate developmental reference names")
    cov = table(ctx.path(cfg["covariates"]), ["region_id", "chrom", "length_hg38", "wt_signal", "tss_distance"], "region_id").set_index("region_id")
    require(set(cov.index) == set(ct["shared"].index), "Covariate universe mismatch")
    summaries, backgrounds = [], []
    for ref in cfg["references"]:
        require(ref.get("assembly") in ["GRCh38", "hg19"], "Reference assembly must be explicit")
        require(ref.get("sample_label"), "Developmental stage/tissue label required")
        if ref.get("per_region"):
            # Historical replay mode; no claim that liftOver or reference construction was rerun.
            d = table(ctx.path(ref["per_region"]), ["region_id", "overlap_bp", "overlap_fraction", "midpoint_overlap"], "region_id")
        else:
            query = bed(ctx.path(ref["query_bed"]), ids=True)
            public = [bed(ctx.path(p)) for p in ref["beds"]]
            reference = public[0]
            for b in public[1:]:
                reference = intersection_intervals(reference, b) if ref.get("combine", "intersection") == "intersection" else merged_intervals(pd.concat([reference, b]))
            d = overlaps(query, reference)
        require(set(d.region_id) <= set(cov.index), "Unknown mapped query ID")
        require(((d.overlap_bp >= 0) & d.overlap_fraction.between(0, 1)).all(), "Invalid overlap coverage")
        mid = d.midpoint_overlap.astype(str).str.lower()
        require(mid.isin(["true", "false", "0", "1"]).all(), "Invalid midpoint boolean")
        shared = ct["shared"].loc[d.region_id].to_numpy()
        cv = cov.loc[d.region_id].reset_index()
        flags = {"any_overlap": d.overlap_bp.to_numpy() > 0, "midpoint": mid.isin(["true", "1"]).to_numpy(),
                 "half_region": d.overlap_fraction.to_numpy() >= .5}
        ctx.save(d, "developmental_"+ref["name"]+"_per_region")
        for rule, hit in flags.items():
            for group, take in {"Shared_Loss": shared, "All_consensus": np.ones(len(d), bool), "Not_shared": ~shared}.items():
                n = int(take.sum())
                summaries.append(dict(reference=ref["name"], sample_label=ref["sample_label"], definition=rule, set=group,
                                      n=n, hits=int((hit&take).sum()), percent=100*(hit&take).sum()/n if n else np.nan))
            result = conditional_background(cv, shared, hit, ref.get("seed", 20261016), cfg.get("iterations", 10000))
            backgrounds.append(dict(reference=ref["name"], sample_label=ref["sample_label"], definition=rule, **result))
    summary, background = pd.DataFrame(summaries), pd.DataFrame(backgrounds)
    ctx.save(summary, "developmental_overlap")
    ctx.save(background, "developmental_matched_background")
    return dict(summary=summary, background=background)


def epimap(ctx, cfg, ct, en, rn):
    require(ct is not None and en is not None, "EpiMap requires CUT&Tag and enhancer modules")
    require(cfg.get("biosample") == "BSS01562", "This study's EpiMap profile is SK-N-SH BSS01562")
    require(cfg.get("assembly") == "GRCh38", "EpiMap links/states must be mapped to GRCh38")
    mode = cfg.get("aggregation")
    require(mode in ["minimum_lfc", "highest_link_score"], "Choose minimum_lfc (historical) or highest_link_score explicitly")
    q = ct["regions"].copy()
    states = table(ctx.path(cfg["state_table"]), ["region_id", "state"], "region_id").set_index("region_id")
    require(set(q.region_id) <= set(states.index), "Missing midpoint ChromHMM annotations")
    q = q.loc[states.loc[q.region_id, "state"].isin(["EnhG1", "EnhG2", "EnhA1", "EnhA2", "EnhWk"]).to_numpy()]
    links = table(ctx.path(cfg["links"]), ["region_id", "gene_id", "score"])
    require(set(links.region_id) <= set(ct["loss"].index), "Unknown EpiMap peak ID")
    links = links[links.region_id.isin(q.region_id)].copy()
    links.gene_id = links.gene_id.str.replace(r"\.\d+$", "", regex=True)
    require(links.gene_id.str.match(r"^ENSG\d+$", na=False).all(), "EpiMap targets require Ensembl gene IDs")
    links.score = pd.to_numeric(links.score, errors="raise")
    require(np.isfinite(links.score).all(), "Missing EpiMap scores")
    links = links.sort_values("score", ascending=False).drop_duplicates(["region_id", "gene_id"])
    scopes = {"active_reference": set(en["reference_ids"]),
              "all_reference_loss": set(ct["loss"].index[ct["loss"][cfg.get("loss_reference", "Y4800A")]])}
    summary = []
    scope_results = {}
    for name, ids in scopes.items():
        l = links[links.region_id.isin(ids)].copy()
        ctx.save(l, "epimap_"+name+"_links")
        summary.append(dict(scope=name, input_regions=len(ids), linked_regions=l.region_id.nunique(), target_genes=l.gene_id.nunique(), aggregation=mode))
        rows = []
        for gene, group in l.groupby("gene_id", sort=True):
            best = group.sort_values(["score", "region_id"], ascending=[False, True]).iloc[0].region_id
            for v, d in ct["results"].items():
                z = d.loc[group.region_id].dropna(subset=["log2FoldChange"])
                selected = best if mode == "highest_link_score" else (z.sort_values(["log2FoldChange", "id"]).iloc[0].id if len(z) else None)
                rows.append(dict(gene_id=gene, variant=v, selected_peak=selected,
                                 cuttag_log2FC=d.loc[selected, "log2FoldChange"] if selected is not None else np.nan,
                                 RNA_log2FC=rn["results"][v].loc[gene, "log2FoldChange"] if rn and v in rn["results"] and gene in rn["results"][v].index else np.nan,
                                 n_linked_peaks=len(group), max_link_score=group.score.max()))
        values = pd.DataFrame(rows)
        ctx.save(values, "epimap_"+name+"_paired_effects")
        if cfg.get("neuro_gene_ids") and len(values):
            genes = table(ctx.path(cfg["neuro_gene_ids"]), ["gene_id", "symbol"], "gene_id")
            selected = values.merge(genes, on="gene_id").dropna(subset=["RNA_log2FC"])
            ctx.save(selected, "epimap_"+name+"_neuro_effects")
            reference = cfg.get('loss_reference','Y4800A')
            ranking = selected[selected.variant==reference].copy()
            if rn and reference in rn['results']:
                rr = rn['results'][reference]
                lo,up=calls(rr)
                status=pd.Series(np.where(lo,0,np.where(up,1,2)),index=rr.index)
                ranking['status_rank']=ranking.gene_id.map(status).fillna(3)
            else:
                ranking['status_rank']=3
            ranking=ranking.sort_values(['status_rank','n_linked_peaks','max_link_score','cuttag_log2FC','gene_id'],ascending=[True,False,False,True,True])
            ranking=ranking.head(cfg.get('display_genes',40))
            ctx.save(ranking,'epimap_'+name+'_display_gene_ranking')
            scope_results[name]=selected[selected.gene_id.isin(ranking.gene_id)]
    ctx.save(pd.DataFrame(summary), "epimap_summary")
    return scope_results


def ora(ctx, cfg, rna_result, label):
    require(rna_result is not None, "ORA requires RNA differential tables")
    # Universe must come from fitted, expressed genes and the same identifier space as GMT.
    universe = set(table(ctx.path(cfg["universe"]), ["gene_id"], "gene_id").gene_id)
    fitted = set(next(iter(rna_result["results"].values())).index)
    require(universe <= fitted, "ORA universe must be a subset of fitted expressed genes")
    require(len(universe) > 0, "Empty ORA universe")
    mapping=None
    if cfg.get('id_mapping'):
        mapping=table(ctx.path(cfg['id_mapping']),['gene_id','analysis_id']).dropna().drop_duplicates()
        mapping.analysis_id=mapping.analysis_id.astype(str)
        mapping=mapping[mapping.gene_id.isin(universe)]
        ctx.save(mapping,label+'_ORA_identifier_mapping')
        universe=set(mapping.analysis_id)
        require(len(universe)>0,'No expressed genes mapped into ORA identifier space')
    rows = []
    for database, path in cfg["gmt"].items():
        terms = []
        with open(ctx.path(path), encoding="utf-8") as f:
            for line in f:
                parts = line.rstrip("\n").split("\t")
                require(len(parts) >= 3, "Malformed GMT")
                genes = set(parts[2:]) & universe
                if cfg.get("min_size", 10) <= len(genes) <= cfg.get("max_size", 500):
                    terms.append((parts[0], parts[1], genes))
        require(len({t[0] for t in terms}) == len(terms), "Duplicate GMT term IDs")
        for direction in ["up", "down"]:
            query = set(rna_result["memberships"].query("direction == @direction").gene_id) & universe
            if mapping is not None:
                selected=set(rna_result['memberships'].query('direction == @direction').gene_id)
                query=set(mapping[mapping.gene_id.isin(selected)].analysis_id)
            tmp = []
            for term, description, genes in terms:
                overlap = query & genes
                p = stats.hypergeom.sf(len(overlap)-1, len(universe), len(genes), len(query)) if query else 1.
                tmp.append(dict(database=database, direction=direction, term=term, description=description,
                                N=len(universe), K=len(genes), n=len(query), hits=len(overlap), pvalue=p, genes=";".join(sorted(overlap))))
            if tmp:
                p = np.array([r["pvalue"] for r in tmp])
                order = np.argsort(p, kind="stable")
                adjusted = np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1)
                for i, value in zip(order, adjusted):
                    tmp[i]["padj"] = value
                rows.extend(tmp)
    ctx.save(pd.DataFrame(rows), label+"_ORA")


def variant_selection(ctx, cfg):
    d = table(ctx.path(cfg["table"]), ["variant", "clinvar", "REVEL", "ConSurf", "AF", "manual_include", "manual_reason"], "variant")
    require(cfg.get("clinvar_snapshot") and cfg.get("gnomad_version"), "Frozen database versions required")
    for c in ["REVEL", "ConSurf", "AF"]:
        d[c] = pd.to_numeric(d[c], errors="raise")
    require(d.REVEL.dropna().between(0,1).all() and d.AF.dropna().between(0,1).all(), "Invalid score/frequency")
    eligible = d.clinvar.isin(["VUS", "LP", "P", "P/LP"])
    revel = d.REVEL >= cfg.get("revel_cutoff", .5)
    d["numeric_pass"] = eligible & revel & d.AF.notna() & (d.AF < cfg.get("af_cutoff", .001))
    manual = d.manual_include.astype(str).str.lower()
    require(manual.isin(["true", "false", "0", "1"]).all(), "Invalid manual_include boolean")
    include = manual.isin(["true", "1"])
    require((d.loc[include, "manual_reason"].notna() & d.loc[include, "manual_reason"].str.strip().ne("")).all(), "Manual inclusion requires evidence/reason")
    d["selected"] = d.numeric_pass | include
    d["selection_route"] = np.where(d.numeric_pass, "numeric_criteria", np.where(include, "documented_manual_inclusion", "not_selected"))
    ctx.save(d, "variant_selection")
    return d
