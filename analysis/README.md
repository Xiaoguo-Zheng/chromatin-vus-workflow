# KMT2C manuscript analyses (v0.2)

This is the **count/processed-data analysis layer**, alongside the original
variant-annotation tool. It performs calculations and exports source tables plus
editable PDF/SVG plots. It does not claim that missing experiments, new RNA-seq
cohorts, genotypes or hand-built illustration panels have been reproduced.

## Run an offline example

```sh
python -m pip install -e ".[analysis,test]"
python analysis/scripts/make_demo.py outputs/synthetic_inputs
chromatin-vus study outputs/synthetic_inputs/study.json --out outputs/synthetic_results
python -m pytest -q
```

The example is deliberately **synthetic, not manuscript data**. Output directories
must be empty. Every run writes `config_snapshot.json`, `provenance.json`, input and
output SHA-256 hashes, tables and vector figures. A failed run is recorded as failed.
The configured assembly, source versions and analysis identifier are retained.

For DESeq2 fitting or experiment-level immunofluorescence statistics:

```sh
Rscript --vanilla analysis/install_R_dependencies.R
python analysis/scripts/check_r_models.py --rscript Rscript --out outputs/R_checks
python analysis/scripts/make_demo.py outputs/synthetic_R_inputs --rscript Rscript
chromatin-vus study outputs/synthetic_R_inputs/study.json --out outputs/synthetic_R_results
```

Use `rscript` in the JSON configuration for a full executable path if R is not on
PATH. The Windows subprocess locale is set locally to UTF-8; system settings are
not changed. R package versions and session details accompany each fitted model.

## Start the current manuscript project

```sh
python analysis/scripts/init_project.py private/current_manuscript
```

Fill `study.json`, `samples_D0.tsv`, `samples_D7.tsv` and the input files. The sample
identities in these templates are **examples**. `replicate_kind=CONFIRM` intentionally
fails validation until the experimental records are checked. Required metadata:

| File | Required information |
|---|---|
| samples TSV | `sample`, `condition`, `replicate_kind` (`biological`/`technical`), `biological_unit`; optional explicitly modeled batch |
| Raw counts TSV | first column `id`, then exactly the sample columns; nonnegative integers |
| RSEM files | one `genes.results` per library; tximport preserves effective-length offsets |
| Differential TSV | `PeakID` for CUT&Tag or `gene_id` for RNA, `log2FoldChange`, `padj`; RNA `SYMBOL` optional |
| Consensus BED4 | `chrom`, start, end, stable region ID; no header; canonical `chr` names; GRCh38, 0-based half-open |
| Spike-in TSV | `sample`, `aligned_pairs`, `input_pg`; configuration records actual reference identity and SHA-256 |
| Covariates TSV | `region_id`, original hg38 `chrom`, `length_hg38`, `wt_signal`, `tss_distance` |
| IF field counts | `genotype`, `experiment`, `field`, `marker`, `day`, `positive`, `total` |
| EpiMap state/link tables | `region_id,state`; `region_id,gene_id,score`, respectively |
| Structure manifest | `variant,seed,wt_file,mutant_file,chain,model_residue` (tab separated) |
| Frozen variant table | `variant,clinvar,REVEL,ConSurf,AF,manual_include,manual_reason`; optional numeric AlphaMissense/DynaMut2/local RMSD |

The generated current profile expects **D0: 26 libraries, WT + 12 variants** and
**D7: 10 libraries, WT + four variants**, fitted separately with `~ condition`.
Sample counts, condition identities and replication are checked. This is not a
D0×D7 interaction model. Do not relabel the older 28-library WT/WT2 fit as this model.
The current RSEM inputs were unavailable during repository validation; no new D0/D7
results are bundled or asserted to match the manuscript.

## Modules

1. **Frozen variant selection:** retain source dates/versions, distinguish missing
   AF from zero, compute numeric criteria, and separately record clinically motivated
   inclusions. Live online annotation does not recreate the January 2025 ClinVar snapshot.
2. **Structure:** compute global and ±5-residue C-alpha RMSD after global alignment
   from seed-matched PDB/mmCIF inputs. Model residue numbering must be explicit.
   This does not run AlphaFold3/DynaMut2 or measure ligand affinity/catalytic activity.
   Apo-model cofactor projections and physicochemical descriptors still require
   their original scripts and models; they are not silently approximated.
3. **CUT&Tag:** fit DESeq2 from counts with externally supplied spike-in factors,
   or replay archived differential tables. Compute continuous medians, Loss/Gain,
   cutoff sensitivity, exact intersections, Jaccard, Shared Loss, and compositional
   unlogged length-normalized PCA. Empty/empty Jaccard is NA, not 1.
4. **Enhancer annotations:** require both WT libraries (or an audited WT-supported
   ID set), intersect with H3K27ac using ≥1-bp overlap, retain consensus IDs, then
   intersect with reference Loss. The 27,373, 15,262, 8,568 and 7,426 sets have distinct
   meanings. No promoter filter is imposed in the current profile.
5. **RNA:** model-specific contrasts, significant-only mirrored plots, independent
   up/down top-five labels excluding ENS-prefixed labels, display-only clipping at
   30, count correlations and direction-consistent DEG unions. Gray group blocks
   are retained without grid lines. No statement of biological independence follows
   from a successful fit or a nonsignificant burden correlation.
6. **EpiMap:** BSS01562 is **SK-N-SH**, not SH-SY5Y/fetal brain. Retain midpoint
   ChromHMM states EnhG1, EnhG2, EnhA1, EnhA2 and EnhWk before linkage; exclude EnhBiv.
   No nearest-gene fallback. Choose `minimum_lfc` (audited historical script) or
   `highest_link_score` (a different analysis written in the newer Methods).
   Mode is mandatory. For neurodevelopmental displays supply frozen GOALL gene
   mappings; candidate selection and selected peak IDs are exported.
7. **D7 enrichment:** union of significant genes in each direction, excluding genes
   significant in opposite directions in any contrast. ORA uses the fitted expressed
   universe, optional Ensembl→Entrez mapping, local versioned GMT sets, and BH within
   each database/direction across **all tested terms**, including zero-hit terms.
   `export_gene_sets.R` freezes GOALL and GO/Entrez annotations; supply separately
   frozen Reactome/KEGG Legacy/WikiPathways GMTs. No live database substitution occurs.
8. **Developmental context:** merged reference union coverage, replicate base-pair
   intersection, three overlap definitions (≥1 bp, midpoint, ≥50%), assembly-specific
   denominators and chromosome×length-tertile×WT-signal-tertile×TSS-bin conditional
   expectations. O/E and hypergeometric background draws are descriptive. No
   promoter-excluded 19,361-region results are mixed into the 19,383-region profile.
9. **Immunofluorescence:** mean of field percentages within each independent experiment,
   randomized-block linear model `percent ~ experiment + genotype`, two-sided Dunnett
   contrasts. No field-level pseudoreplication. The code uses actual experiments in
   the input; it does not assume that a third experiment exists.

Modules are optional, but skipped modules are **not reproduced**. `provenance.json`
lists completed modules and input level. A configuration containing only differential
tables cannot claim that sequencing alignment or DESeq2 fitting was repeated.

## Coordinate preparation and references

```sh
python -m chromatin_vus.study.prepare liftover consensus_hg38.bed hg38ToHg19.over.chain.gz consensus_hg19.bed
python -m chromatin_vus.study.prepare epimap consensus_hg38.bed BSS01562_states_hg38.bed links_hg38.tsv epimap_prepared
```

`liftOver` must be installed separately; the wrapper uses minMatch 0.95 and excludes
ambiguous/noncanonical mappings, recording exclusions and the chain hash. Supply
BED4 queries and explicit chain direction. This wrapper is new and is not claimed
to have regenerated the archived mappings. EpiMap `links_hg38.tsv` must retain
`chrom,start,end,gene_id,score` after source-link conversion. Record the original
download URL, link version and chain; use the [official EpiMap site](https://personal.broadinstitute.org/cboix/epimap/).

The reference profile retains sample-stage labels: Roadmap E081/E082 (17 GW),
GSE63634 (12-week fetal brain), GSE63648 (7/8.5 pcw cortex and 12 pcw frontal/occipital
cortex). WT enhancer annotations use GSE165749. A matching GEO accession alone is
insufficient: retain exact GSMs, replicate construction, assembly, files and hashes.

## Historical regression, not current RNA replacement

If you have the October 27 `KMT2C_figure_code/data` archive:

```sh
python analysis/scripts/import_legacy_20261027.py PATH/TO/data private/legacy
chromatin-vus study private/legacy/study.json --out outputs/legacy_replay
```

The adapter explicitly preserves the **historical 28-library RNA** contrasts.
It independently recomputes CUT&Tag and WT/public-H3K27ac overlaps. Developmental
replay starts from archived per-region flags and matching covariates; raw reference
peak construction and liftOver are not repeated in that mode. It compares all
overlap counts and conditional expectations against archived source tables and
stops on a mismatch. Local unpublished inputs are not uploaded automatically.

See [validation and outstanding evidence](../docs/STUDY_AUDIT.md),
[analysis methods](../docs/STUDY_METHODS.md) and the original
[annotation methods](../docs/METHODS.md).
