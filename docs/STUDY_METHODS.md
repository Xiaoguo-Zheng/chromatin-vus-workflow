# Analysis methods and execution record

Updated 2026-12-03. This document describes v0.2 code. It does not certify all claims
in a manuscript or replace primary sample sheets. The public code contains no
server credentials, patient identifiers or private reviewer access tokens.

## Inputs and reproducibility

`chromatin-vus study CONFIG --out EMPTY_DIRECTORY` runs explicitly configured
modules. Input paths are relative to the configuration file. Mandatory assembly is
GRCh38 for the assay; developmental references may use hg19 with separately mapped
query IDs. Input SHA-256, output SHA-256, exact configuration, software versions,
module coverage and success/failure are recorded. R models export sessionInfo and
the fitted object. Online variant annotations and frozen historical variant
selection remain separate modes.

## Counts and differential analysis

RNA expected counts are imported through tximport from RSEM gene files with
`countsFromAbundance="no"`; nonpositive effective lengths are set to one, and
Ensembl version suffixes are removed only if this creates no ID collision. Integer
count inputs are accepted separately, with exact sample alignment. TPM is never
accepted as a substitute for counts. The generated D0/D7 templates filter features
with summed counts ≥10 and fit separate joint `~ condition` models. Contrasts
against WT use unshrunk estimates from DESeq2 `results(..., alpha=0.05)`.

CUT&Tag external size factors are `(aligned_pairs / input_pg) / mean(aligned_pairs /
input_pg)` across the declared cohort. Equal 5-pg inputs reduce this to relative
spike-in depths. Reference sequence identity and checksum must be documented;
an inherited column called `ecoli_depth` does not establish the spike-in species.
The model retains fixed external factors. Parallel technical preparations may be
used only with an explicit `allow_technical_operational` flag and are labeled as
operational replay, not estimates of independent culture/clone variability.

Loss requires finite log2FC ≤−1 and nonmissing BH adjusted P<0.05; Gain uses ≥1.
Sensitivity uses cutoffs 0.5, 1, 1.5 and 2 with the same adjusted P values. Continuous
distributions retain finite effect estimates irrespective of adjusted-P missingness.
Exact intersections are exclusive bit-vector memberships. Jaccard uses
intersection/union and returns NA for two empty sets. PCA uses region-length and
library-total normalized counts, mean-centering without log transform or feature
scaling, as in the historical CUT&Tag PCA. PC sign is arbitrary.

## Intervals and matching

All interval operations use 0-based half-open coordinates and stable query IDs.
Reference intervals are merged before coverage calculations, preventing repeated
coverage from inflating ≥50% overlap. WT support requires overlap in both libraries.
Operational active annotations retain WT-supported consensus coordinates after
≥1-bp overlap with public H3K27ac. The Y4800A reference is an intersection of IDs,
not a count of overlap pairs. Differential-annotation coverage divides by Loss+Gain;
reference-defect coverage divides by the fixed reference-set size. Zero denominator
is NA. No automatic promoter exclusion or enhancer activity inference is made.

Developmental comparisons count each mapped query once under each rule. The
conditional expectation is sum over strata of `n_shared * n_overlapping / n_total`.
Strata use original hg38 chromosome, type-7 quantile tertiles of original hg38
length and mean normalized WT signal within the eligible assembly-specific set,
and |distance to TSS| ≤3 kb, >3–50 kb, or >50 kb. Ties can reduce the number of bins;
constant covariates form one bin. Simulation uses NumPy PCG64 with explicit seeds;
its quantiles need not be bit-identical to an R RNG. Expectations are deterministic.
No inferential P values are assigned to these O/E summaries because neighboring
regions are not spatially independent.

## RNA figures, EpiMap and enrichment

Only significant genes are plotted. ENS-prefixed names are excluded from the
label-selection pool, not from points, DEG counts or gene sets. Significance labels
use original adjusted P values; a cap of 30 is display-only. LFC labels rank absolute
effect. Counts are line-level summaries; correlations use matched variant IDs,
two-sided Pearson tests and two-sided Spearman label permutations with +1 correction.
No causal enhancer-to-gene conclusion follows from these global counts.

BSS01562 EpiMap integration preserves the original midpoint ChromHMM enhancer-state
filter. Stable region-to-gene IDs and link scores are retained. `minimum_lfc` selects
the most negative linked region separately in each variant. `highest_link_score`
selects one peak by link score with a stable ID tie-break and follows that peak
across variants. These are different estimands. A user must select the intended
mode; figure labels and Methods must use the same mode. GOALL-based candidate lists
are frozen separately. Heatmap clipping does not change exported numeric effects.

D7 direction-consistent unions include genes significant in ≥1 contrast and exclude
those significant in the opposite direction elsewhere. ORA restricts terms and
queries to the expressed, mapped background. One-to-many ID mappings are preserved
explicitly and analysis IDs are deduplicated. Hypergeometric upper-tail probabilities
are BH corrected within database and direction across all tested terms, including
zero-hit terms. Frozen GMT versions are necessary to reproduce historical pathways.

## Phenotypes and structure

Field counts remain nested within experiments. The IF outcome is the unweighted
mean of field percentages per genotype/experiment/marker/day, matching the stated
summary rule. Complete experimental blocks are required for the default blocked
ANOVA and Dunnett contrasts. The code never converts technical fields to biological
replication. The number of independent experiments is read from the source data.

Structure RMSD uses explicit matched residue numbering and C-alpha alignment.
The ±5-residue local value is measured after global alignment, with the number of
available local atoms exported. Geometry is not a binding-energy or catalysis assay.
Sanger traces, donor-arm-spanning validation and clone allele composition remain
experimental evidence. This workflow cannot resolve donor-template contamination.

## Upstream reads and omitted panels

Raw FASTQ alignment/peak calling is not executed by v0.2. Use the study's archived
fastp, Bowtie2/STAR/RSEM, SEACR and featureCounts job scripts and exact reference
indexes to generate inputs; changing those upstream steps is a new analysis.
The source manuscript lists fastp/STAR/RSEM, SEACR stringent calling and external
spike-in normalization, but listing parameters is not evidence of a validated
FASTQ-to-figure workflow. Gene-body deepTools tracks, browser screenshots,
microscopy, AlphaFold3 renderings and Sanger panels require their original assets.

## Authoritative method references

- [DESeq2 vignette](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)
- [tximport vignette](https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html)
- [EpiMap metadata](https://personal.broadinstitute.org/cboix/epimap/metadata/Short_Metadata.html)

Validated execution and missing-input boundaries are maintained in
[STUDY_AUDIT.md](STUDY_AUDIT.md). Installing dependencies is not an analysis result.

Executable sources: [entry point](../src/chromatin_vus/study/runner.py),
[numerical analyses](../src/chromatin_vus/study/analysis.py),
[interval and validation functions](../src/chromatin_vus/study/core.py),
[R models](../src/chromatin_vus/study/models.R),
[vector plots](../src/chromatin_vus/study/plots.py),
[coordinate preparation](../src/chromatin_vus/study/prepare.py),
[structural geometry](../src/chromatin_vus/study/structure.py).
