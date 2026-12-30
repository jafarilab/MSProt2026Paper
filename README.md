# Beyond Identification Counts In DIA Proteomics Pipelines

A comparative benchmark of **AlphaDIA, DIA-NN, MaxDIA, OpenDIA and Spectronaut** using a common data-independent acquisition (DIA) proteomics dataset. This repository accompanies the MSProt 2026 capstone research project and provides the downstream statistical analysis, harmonized analysis guidelines, quality-control results, sensitivity analyses and publication-ready figures.

The central objective is to evaluate DIA pipelines not only by the number of identified precursors and proteins, but also by the completeness, reproducibility, precision and biological interpretability of their quantitative measurements. The benchmarks describe what a user of each pipeline sees with the filters applied here; they are **not a ranking of the software** (see [Interpreting the comparison](#interpreting-the-comparison)).

**Start here:** [Five-pipeline analysis (R Markdown)](DIA_CapstoneProject2026_OpenDIA.Rmd) · [FDR and protein-inference sensitivity analysis](DIA_CapstoneProject2026_OpenDIA_VadimFeedback.Rmd) · [Final figures](Manuscript_5software/) · [R session information](R_session_info.txt)

The original four-pipeline analysis ([R Markdown](DIA_CapstoneProject2026.Rmd), [PDF report](DIA_CapstoneProject2026.pdf), [figures](Manuscript/)) is kept for reference.

## Contents

- [Experimental and computational workflow](#experimental-and-computational-workflow)
- [Experimental design](#experimental-design)
- [Benchmarking methodology](#benchmarking-methodology)
- [Interpreting the comparison](#interpreting-the-comparison)
- [Results and figures](#results-and-figures)
- [Repository structure](#repository-structure)
- [Reproducing the analysis](#reproducing-the-analysis)
- [Data availability](#data-availability)
- [Citation](#citation)
- [License](#license)

## Experimental and computational workflow

![Overview of the experimental and computational workflow for benchmarking five DIA proteomics pipelines](Fig1.png)

**Figure 1.** Overview of the experimental and computational workflow for benchmarking five DIA proteomics pipelines ([PDF version](Manuscript_5software/Figure_1_Workflow.pdf)).

The five pipelines process a common dataset, followed by harmonization of software-specific precursor outputs and a shared downstream analysis in R:

1. Experimental design and DIA-MS acquisition (84 runs, five acquisition batches).
2. Independent processing with AlphaDIA, DIA-NN, MaxDIA (MaxQuant), OpenDIA (OpenMS) and Spectronaut.
3. R workflow: precursor filtering, normalization and MaxLFQ protein-group aggregation.
4. Technical QC (84 to 83 runs) and biological batch-consistency QC (83 to 68 runs).
5. Quantitative and biological analyses (68 runs) and the targeted JUN analysis (56 runs).

The [harmonized proteomics protocol](Guideline/Harmonized_Proteomics_Protocol.Rmd) describes the intended common search settings, including an Orbitrap Astral acquisition context, shared sequence database and contaminant set, tryptic digestion, modifications and false discovery rate control. Search inputs were aligned where possible, but exact equivalence of search algorithms, spectral-library strategies, protein inference and false discovery rate (FDR) filtering across the pipelines is **not** assumed. OpenDIA (OpenMS 3.7.0-pre) was run library-free with a library predicted from the FASTA file; its settings are described in the README of the OpenDIA output.

## Experimental design

The analysis investigates c-Jun-dependent proteomic responses to cisplatin (cDDP) in high-grade serous ovarian carcinoma cells, including control (CTRL) and c-Jun knockout (KO) samples, baseline and 6-hour/24-hour conditions, and JNK-IN-8 inhibitor conditions (CTRL cells only). Sample metadata encode genotype, treatment, time, replicate and acquisition batch (Groups 1-4 and batch `20260331`).

| Analysis stage | LC-MS runs | Description |
| --- | ---: | --- |
| Initial dataset | 84 | Software-specific precursor import and initial QC |
| QC-filtered dataset | 83 | Exclusion of shared outlier `Group1_c-jun_KO_1`; identification, mapping and missingness analyses |
| Primary dataset | 68 | Additional exclusion of the 15 Group 4 runs; eight experimental conditions |
| Targeted JUN analysis | 56 | Primary dataset without the JNK-IN-8 conditions; abundance, clustering and ROC analyses |

Group 4 was excluded after biological QC revealed absent or reversed expected JUN depletion in KO samples across the pipelines. Precursor-level inspection and leave-one-batch-out validation supported concerns about this batch. These observations do **not** establish the cause or confirm sample mislabeling. The 83-run analysis is retained for sensitivity comparisons.

## Benchmarking methodology

| Stage | Approach |
| --- | --- |
| Harmonization | Standardize precursor identifiers, run names, intensities and annotations; resolve duplicates and represent zero intensities as missing values |
| Data representation | Construct linked precursor and protein assays using `QFeatures` and `SummarizedExperiment` |
| Preprocessing | Log2 transformation, inspection of intensity distributions, treatment of suspected Spectronaut floor values, shared outlier removal |
| Filtering | Detection in at least two-thirds of the samples of at least one condition; remove decoys, reverse hits and contaminants; retain proteotypic peptides where annotations permit |
| Normalization | Pipeline-specific median-of-ratios normalization of log2 precursor intensities |
| Protein quantification | MaxLFQ aggregation of the normalized precursor measurements to protein groups, without imputation |
| Missingness | Incidence matrices, maximal complete rectangles, lollipop summaries and nestedness (NIMAA) at precursor and protein levels |
| Quality control | Identification overlap, completeness, detection frequency, MDS, correlations and condition-batch balance |
| Statistical inference | Robust batch-adjusted protein-level modeling with `msqrob2` (11 planned contrasts, BH FDR < 0.05) and contrast estimability checks |
| Cross-pipeline agreement | Differential abundance overlap, log2 fold-change agreement (concordance correlation), temporal genotype interactions, within-condition reproducibility and abundance-dependent precision |
| Biological validation | JUN abundance at precursor and protein levels, clustering, ROC analysis and leave-one-batch-out genotype discrimination |
| Sensitivity analyses | Dependence of the benchmarks on the software FDR filter and on the protein-inference mode (see below) |

Proteotypic status could not be verified for AlphaDIA and Spectronaut using the available annotations (DIA-NN uses its own annotation, MaxDIA and OpenDIA a single-protein-identifier criterion). Proteins supported by a single peptide are not automatically excluded. Temporal contrasts without overlapping acquisition batches require cautious interpretation and should not be treated as longitudinal measurements.

## Interpreting the comparison

The pipelines almost certainly differ in their effective FDR and false-transfer rate, which cannot be measured with this design (two-species entrapment designs are required). Two sensitivity analyses, contained in the [stand-alone sensitivity report](DIA_CapstoneProject2026_OpenDIA_VadimFeedback.Rmd), show how much the benchmarks depend on these differences:

- **FDR-filter sweep** (Supplementary Figure S6): the q-value or score filters of the exported reports are varied (DIA-NN `Q.Value`/`PG.Q.Value` and `Lib.Q.Value`/`Lib.PG.Q.Value`; MaxDIA `Q-value`; Spectronaut `EG.Cscore` with a decoy-estimated FDR; OpenDIA protein-group q-values) and the full downstream workflow and benchmarks are recomputed. AlphaDIA exports no identification scores and is not included. Thresholds can only be tightened relative to the exported reports; extending the DIA-NN curve above 1% requires a DIA-NN run with a 50% precursor FDR filter (the expected path is set in the report).
- **Protein inference** (Supplementary Figures S7 and S8): the AlphaDIA export contains many overlapping protein groups (for example `A;B`, `A`, `A;C`), whereas the groups of DIA-NN, MaxDIA and OpenDIA do not overlap. AlphaDIA is re-aggregated under alternative protein definitions, and protein counts and overlaps are compared after harmonizing the protein inference. AlphaDIA's own inference cannot be recomputed from its precursor export.

Benchmark values that change with the filter or the protein definition (for example protein counts, completeness or numbers of significant proteins) should therefore not be read as differences in software performance. In the JUN ROC analysis, runs without a JUN value (mostly KO runs, most frequently in OpenDIA) are scored as non-detected (lowest); Supplementary Figure S5 shows detection rates and the sensitivity of the AUC to this choice.

## Results and figures

### Coverage after filtering (83 runs)

| Pipeline | Precursors | Protein groups | Median quantified precursors per run | Missing precursor values (%) |
| --- | ---: | ---: | ---: | ---: |
| AlphaDIA | 203,001 | 11,331 | 147,258 | 26.5 |
| DIA-NN | 206,949 | 9,832 | 156,677 | 24.0 |
| MaxDIA | 230,163 | 8,482 | 174,831 | 31.2 |
| OpenDIA | 177,639 | 8,823 | 124,960 | 30.9 |
| Spectronaut | 182,078 | 7,970 | 171,601 | 6.3 |

These are reported coverage statistics after the condition-aware detection filter, not a ranking of analytical performance. AlphaDIA protein groups include overlapping groups, and the near-complete Spectronaut matrix reports values in almost all runs without flagged imputation. All pipelines share 7,431 protein groups and 104,946 precursors (sequence and charge).

### Figures

The final figures are provided in [Manuscript_5software/](Manuscript_5software/) and are produced by the export chunks of the five-pipeline analysis.

| Figure | Topic | File |
| --- | --- | --- |
| 1 | Experimental and computational workflow | [PDF](Manuscript_5software/Figure_1_Workflow.pdf) |
| 2 | Identification and coverage | [PDF](Manuscript_5software/Figure_2_Identification.pdf) |
| 3 | NIMAA completeness | [PDF](Manuscript_5software/Figure_3_NIMAA_8Panels.pdf) |
| 4 | Missingness summaries and nestedness | [PDF](Manuscript_5software/Figure_4_NIMAA_Lollipop_Nestedness.pdf) |
| 5 | Reproducibility and precision | [PDF](Manuscript_5software/Figure_5_Reproducibility_Precision.pdf) |
| 6 | Differential abundance | [PDF](Manuscript_5software/Figure_6_Differential_Abundance_68.pdf) |
| 7 | Fold-change agreement | [PDF](Manuscript_5software/Figure_7_FoldChange_Agreement_68.pdf) |
| 8 | Temporal interactions | [PDF](Manuscript_5software/Figure_8_Temporal_Interactions_68.pdf) |
| 9 | JUN abundance across pipelines | [PDF](Manuscript_5software/Figure_9_JUN_Six_Panels_68.pdf) |
| S1 | Study design and precursor filtering | [PDF](Manuscript_5software/Supp_Figure_S1_Study_design_and_filtering.pdf) |
| S2 | Normalization | [PDF](Manuscript_5software/Supp_Figure_S2_Normalization.pdf) |
| S3 | Group 4 biological QC | [PDF](Manuscript_5software/Supp_Figure_S3_Group4_biological_QC.pdf) |
| S4 | Pairwise fold-change scatter | [PDF](Manuscript_5software/Supp_Figure_S4_Pairwise_logFC_scatter.pdf) |
| S5 | JUN peptides, detection and ROC sensitivity | [PDF](Manuscript_5software/Supp_Figure_S5_JUN_proteotypicity.pdf) |
| S6 | Sensitivity to software FDR filtering | [PDF](Manuscript_5software/Supp_Figure_S6_FDR_sensitivity.pdf) |
| S7 | Protein-group structure and AlphaDIA protein inference | [PDF](Manuscript_5software/Supp_Figure_S7_Protein_inference.pdf) |
| S8 | Harmonized protein inference | [PDF](Manuscript_5software/Supp_Figure_S8_Harmonised_protein_inference.pdf) |

A [manifest](Manuscript_5software/supplementary_figure_manifest.csv) lists the exported supplementary figures. Additional outputs of the five-pipeline analysis (tables and serialized plot objects) are written to `Outputs_5software/`, including `Outputs_5software/fdr_sensitivity/`. The earlier four-pipeline outputs remain in [Outputs/](Outputs/).

## Repository structure

```text
MSProt2026Paper/
├── README.md
├── DIA_CapstoneProject2026_OpenDIA.Rmd                # Main analysis, five pipelines
├── DIA_CapstoneProject2026_OpenDIA_VadimFeedback.Rmd  # Stand-alone FDR / protein-inference sensitivity analysis
├── DIA_CapstoneProject2026.Rmd                        # Original four-pipeline analysis
├── DIA_CapstoneProject2026.pdf                        # Rendered four-pipeline report
├── DIA_CapstoneProject2026.tex                        # Generated LaTeX
├── DIA_CapstoneProject2026_files/                     # Report figure assets
├── MSProt2026Paper.Rproj                              # RStudio project
├── R_session_info.txt                                 # Recorded software environment
├── Fig1.png                                           # Workflow figure (PNG)
├── Archive.Rmd                                        # Archived analysis
├── Guideline/                                         # Protocols and FASTA resources
├── MSProt2026Paper_E/                                 # Separate NIMAA benchmark script
├── Manuscript_5software/                              # Final five-pipeline figures (main and supplementary)
├── Outputs_5software/                                 # Five-pipeline tables and plot objects
├── Manuscript/                                        # Earlier four-pipeline figures
└── Outputs/                                           # Earlier four-pipeline outputs
```

The tree omits backup files and system metadata. See also the [general guideline](Guideline/generalGuideline.Rmd) and [standalone NIMAA script](MSProt2026Paper_E/nimaa_missingness_benchmark.R).

## Reproducing the analysis

### 1. Obtain the repository

```bash
git clone https://github.com/jafarilab/MSProt2026Paper.git
cd MSProt2026Paper
```

The final figures can be inspected without running R.

### 2. Configure the R environment

Exact package versions of the earlier four-pipeline analysis are listed in [R_session_info.txt](R_session_info.txt); the five-pipeline analysis was run with R 4.6.0 and adds packages such as `arrow`, `iq`, `limma`, `ComplexUpset`, `pROC` and `patchwork`. The `packages` chunk of each R Markdown file lists the required packages (the sensitivity report checks them at the start). The following is a starting point, not a version-locked environment:

```r
install.packages(c(
  "BiocManager", "data.table", "scales", "tidyverse", "ggh4x",
  "matrixStats", "patchwork", "kableExtra", "arrow", "ggcorrplot",
  "knitr", "rmarkdown", "bipartite", "ggalluvial", "iq",
  "ComplexUpset", "pROC", "ggnewscale", "openxlsx"
))
BiocManager::install(c(
  "SummarizedExperiment", "QFeatures", "msqrob2", "limma",
  "ExploreModelMatrix", "MsCoreUtils", "ComplexHeatmap", "scater"
))
```

PDF rendering additionally requires Pandoc and a LaTeX installation with XeLaTeX.

### 3. Obtain the input files

The five-pipeline R Markdown expects the following software-specific search outputs under `<base_dir>/Search_outputs/`:

| Pipeline | Required input |
| --- | --- |
| AlphaDIA | `AlphaDIA/precursor.matrix.tsv` (and `pg.matrix.tsv` for the protein-group structure) |
| DIA-NN | `DIANN/Team2_DIA-NN_identification_results/Team2_DIA-NN_report.parquet` (and `..._report.pg_matrix.tsv`) |
| MaxDIA | `MaxQuant/Team4_MaxDIA_evidence.txt` (and `Team4_MaxDIA_proteinGroups.txt`) |
| OpenDIA | `OpenDIA/precursor_matrix.tsv`, `protein_groups.tsv` and `database.fasta` |
| Spectronaut | `Spectronaut/FilteredCleaned_Spectronaut_Report.RDS` |

These inputs are not included in the repository. The deposited analysis outputs and parameter files are described under [Data availability](#data-availability).

### 4. Configure paths and execution mode

Open the Rmd file and edit the `setup paths` chunk to point `base_dir` and `cache_dir` to your local files. The `localRepo` switch uses machine-specific paths.

The setup chunk of the main analysis defines `run_analysis <- TRUE` and `process_software <- c("DIANN", "OpenDIA")`. The two listed pipelines are processed from their raw search output (DIA-NN from the parquet report); AlphaDIA, MaxDIA and Spectronaut re-use cached QFeatures objects (`R_cache/qf_<software>_filtered_final.rds`) from the four-pipeline analysis. Heavy steps (model fits, hypothesis tests, joint tests) are incremental: results already present in the cache are not recomputed. The model objects of the five-pipeline analysis are stored as `qf_models_83runs_5sw.rds` and `qf_models_68runs_5sw.rds`, and the sensitivity results in `R_cache/fdr_sensitivity_5sw/`. The `Outputs*/` directories are not a substitute for `R_cache`.

Because a full knit is slow, the analysis is usually run chunk by chunk in this order: setup chunks, the model-object chunk (`exclude_group4_68runs`), model fitting and testing, the plot-producing chunks, and finally the export chunks (`manuscript_export_setup` and the figure export chunks). The sensitivity report has its own compute chunks and writes the plot objects used by Supplementary Figures S6-S8. After editing a plot chunk, re-run the chunk that saves its plot object before the export chunk.

```r
rmarkdown::render("DIA_CapstoneProject2026_OpenDIA.Rmd")
```

**Reproducibility status:** the repository supports inspection of the recorded analysis and results, but a fresh clone is not sufficient for a verified end-to-end rerun, and the render command above is not a guarantee of successful execution.

### 5. Standalone NIMAA benchmark

The [NIMAA missingness benchmark](MSProt2026Paper_E/nimaa_missingness_benchmark.R) records NIMAA version 0.2.2 and expects a separate input directory containing:

- `NIMAA_benchmark/matrices/primary_matrices.rds`
- `NIMAA_benchmark/results/harmonized_samples.csv`
- `NIMAA_peptide_benchmark/matrices/*_primary.rds`

These inputs are not present in the repository. Once they are available, the script accepts the input root and an optional output directory:

```bash
Rscript MSProt2026Paper_E/nimaa_missingness_benchmark.R /path/to/input-root /path/to/results
```

## Data availability

The proteomics data analysis outputs and associated software parameter files generated in this study have been deposited in the ProteomeXchange Consortium via the PRIDE repository under the dataset identifier [PXD087288](https://doi.org/10.6019/PXD087288).

This repository contains the search guidelines, FASTA resources, the analysis code, the final figures and the recorded R environment. Raw mass spectrometry files and the complete computational cache are not included here.

## Citation

An earlier version of this work, benchmarking four DIA pipelines (AlphaDIA, DIA-NN, MaxDIA and Spectronaut), is available on bioRxiv:

> Vadadokhau U, Choopanian P, Ramezani F, Shabanova A, Mago S, Cerullo A, Cheng G, Poluianova A, Hilska I, Wong HH, Koochakkhani S, Mikhailava N, Mansikkaviita J, Terävä I, Kumari M, Chen Y, Newman R, Aho N, Carpen O, Soliymani R, Tuomivaara ST, Müller TD, Wein S, Wilhelm M, Zubarev R, Varjosalo M, Jafari M. **[Beyond Identification Counts: Benchmarking Missingness, Quantitative Reliability, and Biological Inference Across Four DIA Proteomics Pipelines](https://doi.org/10.64898/2026.12.01.770178).** bioRxiv 2026.12.01.770178. doi: [10.64898/2026.12.01.770178](https://doi.org/10.64898/2026.12.01.770178)

A new version of the manuscript with five software (adding OpenDIA) is coming soon.

## License

Copyright (c) 2026 JafariLab ([jafarilab on GitHub](https://github.com/jafarilab)).

- **Code** (R Markdown files, R scripts and other source code) is licensed under the [GNU General Public License v3.0](LICENSE) (GPL-3.0).
- **Figures, text and results** (the contents of `Manuscript/`, `Manuscript_5software/`, `Outputs/`, `Outputs_5software/` and the documentation) are licensed under [Creative Commons Attribution 4.0 International](LICENSE-CC-BY-4.0.txt) (CC BY 4.0). Please credit the authors and cite the work as described under [Citation](#citation).

Third-party materials, such as the FASTA files in `Guideline/`, the raw data and the software outputs deposited in PRIDE, remain subject to their original terms.
