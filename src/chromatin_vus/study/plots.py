"""Vector PDF/SVG panels in the manuscript's muted blue/red palette."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import TwoSlopeNorm

BLUE, RED = "#7699B1", "#C8786C"
plt.rcParams.update({"font.family": "sans-serif", "font.size": 7, "pdf.fonttype": 42,
                     "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": False})


def save(ctx, fig, name):
    out = ctx.out/"figures"
    out.mkdir(exist_ok=True)
    for ext in ["pdf", "svg"]:
        fig.savefig(out/(name+"."+ext))
    plt.close(fig)


def cuttag_plots(ctx, ct):
    d = ct["burden"]
    order = list(d.variant)
    fig, ax = plt.subplots(figsize=(100/25.4, 75/25.4), layout="constrained")
    y = np.arange(len(d))
    ax.hlines(y, d.Gain, d.Loss, color=".85", lw=.8)
    ax.scatter(d.Gain, y, color=RED, label="Gain", s=24)
    ax.scatter(d.Loss, y, color=BLUE, label="Loss", s=24)
    for i, n in enumerate(d.Loss):
        ax.annotate(str(n), (n, i), xytext=(4, 0), textcoords="offset points", va="center", fontsize=6)
    ax.set(yticks=y, yticklabels=order, xlabel="Differential H3K4me1 regions")
    ax.invert_yaxis(); ax.margins(x=.18); ax.legend(frameon=False)
    save(ctx, fig, "cuttag_burden")
    fig, ax = plt.subplots(figsize=(180/25.4, 65/25.4), layout="constrained")
    values = [ct["results"][v].log2FoldChange.dropna().to_numpy() for v in order]
    for i, value in enumerate(values):
        if len(value) > 1 and np.std(value) > 0:
            parts = ax.violinplot([value], positions=[i], showmedians=True, showextrema=False)
            for b in parts["bodies"]:
                b.set_facecolor(RED if i == 0 else BLUE); b.set_alpha(.75)
        else:
            ax.scatter([i], [np.median(value)] if len(value) else [np.nan], color=BLUE)
    ax.axhline(0, color=".3", lw=.7); ax.axhline(-1, color=".6", ls="--", lw=.7)
    ax.set(xticks=np.arange(len(order)), xticklabels=order, ylabel="H3K4me1 log2 fold change")
    ax.tick_params(axis="x", rotation=45)
    save(ctx, fig, "cuttag_continuous_effects")
    fig, ax = plt.subplots(figsize=(80/25.4, 60/25.4), layout="constrained")
    colors = plt.get_cmap("tab20")(np.linspace(0, 1, len(order)))
    for i, v in enumerate(order):
        z = ct["thresholds"].query("variant == @v")
        ax.plot(z.cutoff, z.Loss, "o-", ms=2, lw=.8, color=colors[i], label=v)
        for j, row in enumerate(z.itertuples()):
            if i < 4 or j == 0:
                ax.annotate(f"{row.Loss:,}", (row.cutoff, row.Loss), xytext=(2, 3), textcoords="offset points", color=colors[i], fontsize=4)
    ax.set(xlabel="Absolute log2 fold-change cutoff", ylabel="Loss regions")
    ax.legend(frameon=False, fontsize=4, ncol=2)
    save(ctx, fig, "cuttag_threshold_sensitivity")
    jac = ct["jac"].to_numpy().copy()
    jac[np.triu_indices(len(jac), 1)] = np.nan
    fig, ax = plt.subplots(figsize=(80/25.4, 75/25.4), layout="constrained")
    im = ax.imshow(np.ma.masked_invalid(jac), cmap="Blues", vmin=0, vmax=1)
    for i, j in zip(*np.where(jac >= .05)):
        ax.text(j, i, f"{jac[i,j]:.2f}", ha="center", va="center", fontsize=4, color="white" if jac[i,j]>.5 else "black")
    ax.set(xticks=np.arange(len(order)), yticks=np.arange(len(order)), xticklabels=order, yticklabels=order)
    ax.tick_params(axis="x", rotation=60); fig.colorbar(im, ax=ax, shrink=.6, label="Jaccard")
    save(ctx, fig, "cuttag_jaccard_lower_triangle")
    ex = ct["intersections"].query("count > 100").head(14)
    if ex.empty:
        ex = ct["intersections"].head(14)
    if not ex.empty:
        fig, (top, bottom) = plt.subplots(2, 1, figsize=(100/25.4, 75/25.4), gridspec_kw={"height_ratios":[1,2]}, sharex=True, layout="constrained")
        top.bar(range(len(ex)), ex["count"], color=BLUE)
        top.set(ylabel="Exact intersection"); top.tick_params(axis="x", labelbottom=False)
        for x, members in enumerate(ex.members):
            yy = [order.index(v) for v in members.split("|")]
            bottom.scatter([x]*len(order), range(len(order)), s=6, color=".9")
            bottom.plot([x]*len(yy), yy, "o-", ms=3, color=BLUE)
        bottom.set(yticks=range(len(order)), yticklabels=order, xticks=[]); bottom.invert_yaxis()
        save(ctx, fig, "cuttag_exact_intersections")


def enhancer_plots(ctx, en):
    d = en["burden"]
    fig, axes = plt.subplots(1, 2, figsize=(160/25.4, 65/25.4), layout="constrained")
    axes[0].barh(d.variant, d.reference_percent, color=[RED]+[BLUE]*(len(d)-1))
    axes[0].set(xlabel="Coverage of reference Loss regions (%)", xlim=(0,105))
    axes[0].invert_yaxis()
    axes[1].barh(d.variant, d.active_percent, color=BLUE); axes[1].invert_yaxis()
    axes[1].set(xlabel="Differential regions in WT annotation (%)")
    save(ctx, fig, "enhancer_coverage")


def rna_plots(ctx, result, label):
    order = list(result["counts"].variant)
    rng = np.random.default_rng(42)
    for metric in ["padj", "lfc"]:
        fig, ax = plt.subplots(figsize=(180/25.4, 75/25.4))
        fig.subplots_adjust(left=.08, right=.995, bottom=.13, top=.90)
        s = result["sig"].copy()
        raw = s.significance.clip(upper=30) if metric == "padj" else s.log2FoldChange.abs()
        limit = 30 if metric == "padj" else max(1., raw.max() if len(raw) else 1.)
        gap = max(1.6, limit*.07)
        cap = limit+gap/2
        s["plot_y"] = (raw+gap/2)*np.where(s.direction=="Downregulated", 1, -1)
        s["plot_x"] = s.variant.map({v:i for i,v in enumerate(order)}).astype(float)+rng.uniform(-.29,.29,len(s))
        for i, v in enumerate(order):
            for low, high in [(gap/2, cap),(-cap,-gap/2)]:
                ax.add_patch(Rectangle((i-.44, low), .88, high-low, facecolor="#F1F3F5", edgecolor="none", zorder=0))
            ax.add_patch(Rectangle((i-.44, -gap/2), .88, gap, facecolor="#D3DFE7", edgecolor="none"))
            ax.text(i, 0, v, ha="center", va="center", fontsize=5.5, weight="bold")
            counts=result['counts'].set_index('variant').loc[v]
            ax.text(i,cap*1.045,f"n={counts['down']}",ha='center',va='center',color=BLUE,fontsize=4.7)
            ax.text(i,-cap*1.045,f"n={counts['up']}",ha='center',va='center',color=RED,fontsize=4.7)
        for direction, color in [("Downregulated", BLUE),("Upregulated",RED)]:
            z = s[s.direction==direction]
            clipped = (z.significance>30) if metric=="padj" else np.zeros(len(z), bool)
            for mark, flag in [("o", ~clipped),("^", clipped)]:
                zz = z.loc[flag]
                ax.scatter(zz.plot_x, zz.plot_y, s=3 if mark=="o" else 7, marker=mark, c=color, alpha=.8, linewidths=0, zorder=2)
        # Label leaders end at true point coordinates. Labels occupy separate strips
        # within each group, with deterministic vertical separation; points stay centered.
        labs = result["labels"].query("ranking == @metric")
        for (v, direction), group in labs.groupby(["variant", "direction"], sort=False):
            z = s[s.variant==v].set_index("id").loc[group.id]
            if not len(z):
                continue
            sign = 1 if direction=="Downregulated" else -1
            target = np.linspace(.45*limit, .94*limit, len(z)) if len(z)>1 else [.8*limit]
            z = z.iloc[np.argsort(np.abs(z.plot_y))]
            color = BLUE if sign==1 else RED
            for k, (_, row) in enumerate(z.iterrows()):
                x = order.index(v) + (-.32 if k%2==0 else .32)
                ax.annotate(row.symbol, (row.plot_x,row.plot_y), xytext=(x,sign*(target[k]+gap/2)),
                            ha="left" if k%2==0 else "right", va="center", fontsize=4.7, color=color,
                            bbox=dict(facecolor="#F1F3F5", edgecolor="none", pad=.15),
                            arrowprops=dict(arrowstyle="-", color=color, lw=.35), zorder=3)
        ax.set(xlim=(-.55,len(order)-.45), ylim=(-cap*1.08, cap*1.08), xticks=[],
               ylabel="Significance (-log10 adjusted P)" if metric=="padj" else "Effect size (|log2 fold change|)")
        ticks = np.linspace(0,limit,7 if metric=="padj" else 5)
        ax.set_yticks(np.r_[-ticks[::-1]-gap/2,ticks+gap/2], [f"{v:g}" for v in np.r_[ticks[::-1],ticks]])
        ax.set_title("Downregulated above; upregulated below | significant genes only", fontsize=7)
        save(ctx, fig, label+"_multigroup_"+metric)


def developmental_plots(ctx, result):
    d, b = result["summary"], result["background"]
    labels = d[["reference", "sample_label"]].drop_duplicates()
    fig, axes = plt.subplots(1, 3, figsize=(180/25.4, 65/25.4), gridspec_kw={"width_ratios":[1,1,1.25]},layout='constrained')
    refgroups = [labels.reference[labels.reference.str.startswith("E0") | labels.reference.str.startswith("GSE63634")].tolist(),
                 labels.reference[labels.reference.str.startswith("GSE63648")].tolist()]
    if not any(refgroups):
        refgroups = [labels.reference.tolist(), []]
    colors = ["#B5837F", "#8795A6", "#C8CFD7"]
    import textwrap
    def wrap_label(value):
        return '\n'.join(textwrap.fill(part.strip(),width=28) for part in value.split(';'))
    labelmap = dict(zip(labels.reference, labels.sample_label.map(wrap_label)))
    for ax, refs in zip(axes[:2], refgroups):
        for j,(group,col) in enumerate(zip(["Shared_Loss","All_consensus","Not_shared"], colors)):
            z = d[(d.definition=="any_overlap") & (d.set==group)].set_index("reference").reindex(refs)
            ax.barh(np.arange(len(refs))+(j-1)*.24,z.percent,height=.23,color=col,label=group.replace("_"," "))
        ax.set(yticks=np.arange(len(refs)), yticklabels=[labelmap[r] for r in refs], xlim=(0,100),xlabel="Regions overlapping (%)")
        ax.tick_params(labelsize=5); ax.invert_yaxis()
    axes[0].legend(fontsize=4,loc="lower center",bbox_to_anchor=(.2,-.27),frameon=False,ncol=3)
    refs = list(labels.reference)
    for j,(rule,col,mark) in enumerate(zip(["any_overlap","midpoint","half_region"],["#2B7AB4","#EE8A37","#439D45"],["o","s","^"])):
        z = b[b.definition==rule].set_index("reference").reindex(refs)
        axes[2].scatter(z.observed_over_expected, np.arange(len(refs))+(j-1)*.2,c=col,marker=mark,s=12,label=['≥1 bp','Midpoint','≥50%'][j])
    axes[2].axvline(1,ls="--",color=".6",lw=.6)
    axes[2].set(yticks=np.arange(len(refs)),yticklabels=[labelmap[r] for r in refs],xlabel="Observed / expected overlap")
    axes[2].tick_params(labelsize=4.7); axes[2].invert_yaxis()
    axes[2].legend(frameon=False,fontsize=4,loc="lower center",bbox_to_anchor=(.3,-.27),ncol=3)
    save(ctx, fig, "developmental_comparison")


def annotation_plot(ctx, d):
    columns = [c for c in ["REVEL", "ConSurf", "AF", "AlphaMissense_score", "DynaMut2_DDG", "local_RMSD"] if c in d]
    fig, axes = plt.subplots(1,len(columns),figsize=(110/25.4,max(50,len(d)*3.6)/25.4),layout="constrained",squeeze=False)
    for j,c in enumerate(columns):
        ax = axes[0,j]
        x = d[c].astype(float).to_numpy()
        ax.imshow(x[:,None],cmap="Blues",aspect="auto")
        for i,val in enumerate(x):
            ax.text(0,i,"NA" if not np.isfinite(val) else f"{val:.3g}",ha="center",va="center",fontsize=5)
        ax.set(xticks=[0],xticklabels=[c],yticks=range(len(d)),yticklabels=d.variant if j==0 else [])
        ax.tick_params(axis="x",rotation=65)
    save(ctx,fig,"variant_annotation_scores")


def burden_comparison_plots(ctx,en,rn,label):
    d=en['burden'][['variant','reference_loss']].merge(rn['counts'],on='variant')
    fig,(a,b)=plt.subplots(1,2,figsize=(180/25.4,50/25.4),gridspec_kw={'width_ratios':[2,1]},layout='constrained')
    twin=a.twinx(); x=np.arange(len(d))
    a.bar(x-.2,d.reference_loss,width=.38,color=BLUE,label='H3K4me1 loss')
    twin.bar(x+.2,d.total,width=.38,color=RED,label='RNA-seq DEGs')
    a.set(xticks=x,xticklabels=d.variant,ylabel='Reference regions with H3K4me1 loss')
    a.tick_params(axis='x',rotation=60); a.tick_params(axis='y',colors=BLUE)
    twin.set_ylabel('DEGs (independent scale)',color=RED); twin.tick_params(axis='y',colors=RED)
    b.scatter(d.reference_loss,d.total,s=14,c=BLUE)
    for r in d.itertuples():
        b.annotate(r.variant,(r.reference_loss,r.total),xytext=(3,3),textcoords='offset points',fontsize=5)
    b.set(xlabel='Reference-region Loss count',ylabel='DEG count')
    save(ctx,fig,label+'_chromatin_RNA_comparison')


def ora_plot(ctx,label):
    import pandas as pd
    path=ctx.out/'tables'/(label+'_ORA.tsv')
    try: d=pd.read_csv(path,sep='\t')
    except pd.errors.EmptyDataError: return
    if d.empty:return
    for (database,direction),z in d.groupby(['database','direction'],sort=False):
        z=z[(z.padj<.05)&(z.hits>0)].sort_values(['padj','hits'],ascending=[True,False]).head(15)
        if z.empty:continue
        fig,ax=plt.subplots(figsize=(120/25.4,75/25.4),layout='constrained')
        sc=ax.scatter(-np.log10(z.padj.clip(lower=np.finfo(float).tiny)),np.arange(len(z)),s=10+3*z.hits,c=z.padj,cmap='Blues_r')
        ax.set(yticks=np.arange(len(z)),yticklabels=z.term,xlabel='-log10 adjusted P',title=database+' | '+direction)
        ax.invert_yaxis(); fig.colorbar(sc,ax=ax,label='Adjusted P',shrink=.5)
        save(ctx,fig,label+'_ORA_'+database+'_'+direction)


def epimap_plots(ctx,scopes):
    from scipy.cluster.hierarchy import linkage,leaves_list
    for scope,d in scopes.items():
        if d.empty:continue
        mats=[d.pivot(index='gene_id',columns='variant',values=c) for c in ['cuttag_log2FC','RNA_log2FC']]
        # Missing observations remain gray; do not turn them into no change.
        common=mats[0].index
        z=mats[0].to_numpy()
        row_order=np.arange(len(z))
        if len(z)>1 and np.isfinite(z).all(): row_order=leaves_list(linkage(z,method='complete',metric='euclidean'))
        fig,axes=plt.subplots(1,2,figsize=(180/25.4,max(70,len(z)*2.7)/25.4),layout='constrained')
        for ax,m,title in zip(axes,mats,['Linked enhancer H3K4me1','D0 RNA-seq']):
            m=m.reindex(common).iloc[row_order]
            im=ax.imshow(np.ma.masked_invalid(m.to_numpy()),aspect='auto',cmap='RdBu_r',vmin=-2.5,vmax=2.5)
            symbols=d[['gene_id','symbol']].drop_duplicates().set_index('gene_id').symbol
            ax.set(xticks=range(len(m.columns)),xticklabels=m.columns,yticks=range(len(m)),yticklabels=symbols.reindex(m.index),title=title)
            ax.tick_params(axis='x',rotation=60); ax.tick_params(labelsize=5)
        fig.colorbar(im,ax=axes,shrink=.5,label='log2 fold change (display capped at ±2.5)')
        save(ctx,fig,'epimap_'+scope+'_paired_heatmap')
