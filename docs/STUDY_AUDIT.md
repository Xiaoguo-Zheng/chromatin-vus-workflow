# Manuscript reproducibility audit — 2026-12-03

## Verdict

At commit `7e3b1bb9e1e6086a33ffadab302cd7b691a9d076`, the repository implemented
variant annotation and experiment suggestions, **not the manuscript's analyses**.
It could not reproduce CUT&Tag, RNA-seq, EpiMap, developmental overlaps or phenotype
statistics. Its synthetic demo was never experimental validation.

Version 0.2 adds independently runnable count/processed-data analyses and tests.
**It is still not a claim of complete FASTQ-to-final-manuscript reproducibility.**
Missing/current source data and experimental validation cannot be supplied by code.

## Coverage

| Analysis | Implementation and verification | Remaining input/evidence |
|---|---|---|
| Variant annotation | Existing online/cache workflow; 33 original tests preserved | Frozen January 2025 ClinVar/ConSurf and exact predictor exports required for historical screening |
| Variant selection | Numeric AF filters and separately documented clinical inclusions; synthetic boundary tests | Missing AF is not absence; two manual inclusions need source evidence |
| Structure | Seed-matched global/local C-alpha RMSD, rotation/translation test | Original AlphaFold3 models/seeds, DynaMut2 results and projected-cofactor algorithm not available; cannot reproduce all structural panels |
| CUT&Tag result summaries | Real 27,373-region tables; all 12 Loss/Gain, four thresholds, exact intersections, Jaccard and PCA recomputed | Does not repeat read alignment or SEACR from FASTQ |
| CUT&Tag count model | External spike-in DESeq2 implementation tested on synthetic counts | Exact spike-in reference provenance required; technical repeats remain operational |
| WT/public enhancer intersections | Real WT and 105,436 H3K27ac intervals; counts and membership checks | Upstream public-peak liftOver not rerun in archived replay |
| Historical RNA | Real archived 28-library-model contrasts replayed, labeled historical | Cannot stand in for the current single-WT 26-library D0 model |
| Current D0/D7 RNA | Separate 26/10-library templates, cohort validation, RSEM→tximport and integer-count model tests | Verified current sample sheets and RSEM/raw-count files required; new reported DEG counts not certified |
| EpiMap | Midpoint state preparation, enhancer-state filtering, links, two explicit aggregation modes, paired effects/heatmap; synthetic tests | Reconcile historical minimum-LFC vs newer highest-score Methods; actual latest gene/score tables required |
| D7 ORA | Direction-consistent unions, frozen GMT, expressed universe, Entrez mapping and BH; hand-calculated tests | Current D7 DE results and versioned pathway sets required for the reported 168/206 unions |
| Developing brain | 10 real archived reference sets, all three overlap rules, exact conditional expectations verified | Archived replay begins at per-region overlaps; BED recomputation is available with raw/mapped references |
| Immunofluorescence | Actual experiment means, blocked model, Dunnett contrasts; synthetic end-to-end execution | Field counts and independent experiment identities absent; third batch not assumed |
| Genotyping/Sanger/microscopy artwork | No fabricated data or reconstructed experimental claims | Original AB1/images and donor-excluding genomic validation required |

## Real-data regression results

Local checks: **45 Python tests passed** (33 original annotation tests and 12 added
analysis tests); R raw-count, external-spike-in and RSEM/tximport fits passed;
wrong-cohort and unacknowledged technical-replication tests correctly failed.
The synthetic integrated workflow, including experiment-level IF statistics,
completed. A wheel build was checked to include the R model script. Local validation
used Python 3.12.2, NumPy 2.2.6, pandas 3.0.3, SciPy 1.18.0, matplotlib 3.10.1,
R 4.5.3, DESeq2 1.50.2 and tximport 1.34.0. These model smoke tests are **not** an
exact-version refit of the manuscript's DESeq2 1.46.0 analysis.

Input archive: the author's `KMT2C_figure_code/data` package dated 2026-10-27.
Inputs remain local, with SHA-256 recorded in each completed run.

- 27,373 consensus regions; Y4800A Loss 23,209; V4834A Loss 21,773;
  D4832N 9,781; R4828H 6,954; N4848S 21.
- WT-supported 15,262; operational active annotations 8,568;
  WT-supported Y4800A Loss 13,148; reference set 7,426; V4834A reference Loss 6,359.
- Shared Loss 19,455; union 25,527; Jaccard approximately 0.762134;
  all 158 nonempty exact intersections recovered, including exclusive two-way 8,872.
- Compositional PCA variance fractions PC1 0.32206510 and PC2 0.15576138
  (coordinate signs are arbitrary).
- All 90 developmental overlap summaries (10 references × 3 rules × 3 sets)
  and 30 observed/expected comparisons match archived values; deterministic
  expectations checked to absolute tolerance 1e-8.
- Historical RNA burden correlation: Pearson −0.13624025, P=0.67288152;
  Spearman −0.52189222. A new 99,999-permutation NumPy run gives P=0.08357 with
  seed 20261021. It is not forced to equal the previously reported simulation
  P≈0.085; RNG implementation changes can alter Monte Carlo estimates.

## Corrections that matter for the paper

1. The repository previously organized annotation evidence only. Describe the new
   modules by their demonstrated starting inputs rather than claiming all experiments
   are reproduced from a variant list.
2. The old 28-library RNA model and current D0 26/D7 10 cohorts are different analyses.
   Scripts do not silently remove WT2 after fitting or reuse old contrasts under new labels.
3. Historical EpiMap gene-link counts were computed **after** a ChromHMM enhancer-state
   filter. Omitting that filter changes the question and may change the counts.
4. Minimum linked-peak LFC is not the same estimator as the effect at the highest-scoring
   linked peak. Both are supported, but a final manuscript must name the one actually used.
5. Developing-brain overlap has assembly-specific denominators. The current no-promoter-
   exclusion profile uses 19,455 shared regions in hg38 and 19,383 after hg19 mapping;
   it must not borrow values from the older promoter-excluded 19,361-region analysis.
6. A single mutant clone with technical libraries does not establish between-clone
   biological variance. Nested microscopy fields do not increase independent n.
7. Successful code execution cannot resolve suspected donor-plasmid PCR contamination,
   prove homozygosity or automatically assign ClinGen PS3/likely pathogenic status.

## Submission-ready versus pending

The code can be reviewed and executed on supplied inputs now. The historical
quantitative replay has been validated. Before describing **the current manuscript**
as fully reproduced, provide the latest D0/D7 input files, reference/model manifests,
structure assets and per-experiment phenotype counts, then run the current profile
and reconcile its exported tables with the final figures. Missing inputs cause
explicit errors rather than invented or substituted results.

中文结论：原仓库不能满足整篇论文分析；v0.2 已补入主要计算模块，并用真实历史
CUT&Tag／胎脑资料验证。新版转录组、结构模型及显微计数仍需原始输入。不能把
“代码可运行、历史结果已复算”写成“最新论文所有结果均已复现”。
