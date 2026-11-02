# Temporal multi-omic integration identifies adaptive and disease-opposing cardiac responses to endurance exercise

## Overview

This repository contains the analyses accompanying our study of cardiac adaptation
to endurance training using multi-omic data from the Molecular Transducers of
Physical Activity Consortium (MoTrPAC). We integrate eight cardiac molecular
layers from female and male rats to characterize temporal programs of adaptation
and their relationships with physiological responses. The analyses also examine
correspondence with human cardiac disease signatures, inherited cardiomyopathy
mechanisms, and molecular responses in gastrocnemius skeletal muscle and liver.

## Analysis pipelines

[main.qmd](main.qmd) is the entry point for four analysis pipelines:

| Pipeline | Scope |
| --- | --- |
| [01 · Single-omics](analysis/_01.Single_omics.qmd) | Molecular responses across training durations and sexes, physiological measurements, and pathway enrichment. |
| [02 · Multi-omics](analysis/_02.Multi_omics.qmd) | MOFA/MEFISTO integration, temporal factor trajectories, physiological associations, factor-associated features, and structural and metabolic pathways. |
| [03 · Cardiac comparisons](analysis/_03.Cardiac_comparisons.qmd) | Comparison with human CVD Atlas signatures and inherited cardiac disease evidence from Cardiac Gene2Phenotype and ClinGen. |
| [04 · Cross-tissue comparisons](analysis/_04.Cross_tissue_comparisons.qmd) | Comparison of cardiac responses with skeletal muscle and liver, including temporal alignment and pathway-specific responses. |

## Project organization

The default configuration uses the following directory layout:

```text
project/
├── 00.Data/                         # Molecular inputs and prepared data
├── 01.Scripts/                      # This analysis code directory
│   ├── main.qmd                    # Main analysis report
│   ├── analysis/                   # Four analysis pipelines
│   ├── R/                          # Analysis and plotting functions
│   ├── config/                     # Data paths and analysis settings
│   └── install_dependencies.R      # Initial R package installation helper
└── 02.Results/
    ├── 01.Single_omics_analysis/
    ├── 02.Multi_omics_analysis/
    ├── 03.Cardiac_comparisons/
    └── 04.Cross_tissue_comparisons/
```

Model files, analysis tables, and figure components are organized under the
corresponding results directories. Input and output locations are defined in
[config/paths.R](config/paths.R), including resources stored outside this layout.

## Data and reference resources

### MoTrPAC molecular inputs: Rn7 / c2.0

The normalized molecular matrices and differential-analysis tables used in this
study correspond to **rat-training-06, Analysis Results collection c2.0**, based on
the **Rn7 (mRatBN7.2)** reference assembly. Download these inputs from the
[MoTrPAC Data Hub](https://motrpac-data.org/), selecting this study, collection, and
release. The [official collection guide](https://motrpac-data.org/knowledge-center/dissemination/data-access/collection-comparison)
describes the available releases and data levels.

| Input | Data Hub category | Data level |
| --- | --- | --- |
| Quality-controlled, normalized molecular matrices | `qc-norm` | Level 2 |
| Differential-analysis results | `da` | Level 3 |

Download the required assays for heart (`HEART`, `t58-heart`), gastrocnemius skeletal
muscle (`SKMGN`, `t55-gastrocnemius`), and liver (`LIVER`, `t68-liver`). The exact
filenames, including the protein-corrected PTM inputs, are listed in
[config/paths.R](config/paths.R). Configure the local download directories there.

The report reads prepared normalized-data and differential-analysis objects in
QS (`.qs`) format. These are local derivatives of the downloaded inputs, separate
from the Data Hub exports.

Molecular inputs are read from the files above;
`MotrpacRatTraining6moData` supplies sample metadata (`PHENO`), and
`MotrpacRatTrainingPhysiologyData` supplies the physiological measurements.

### Additional reference resources

The analyses also require:

- Feature annotations linking rat molecular identifiers, genomic regions, and
  human orthologs.
- Pathway resources, including MitoCarta, and metabolite annotations.
- CVD Atlas disease signatures, Cardiac Gene2Phenotype reference tables, and ClinGen
  dosage-sensitivity annotations.

These data and saved analysis outputs are external to the code directory and must
be available at the configured locations. [config/paths.R](config/paths.R) specifies
the input filenames and directory roots used by the pipelines.

## Software requirements

- R and the packages listed in [R/setup.R](R/setup.R).
- Quarto, with the `knitr` and `rmarkdown` R packages for report rendering.
- A MOFA2-compatible Python environment when refitting MOFA/MEFISTO models.

The recorded software environment uses R 4.5.2. Package versions are provided below.

## Running the analysis

### 1. Install dependencies

An initial R package installation helper is provided:

```sh
Rscript install_dependencies.R
```

[R/setup.R](R/setup.R) checks the packages loaded by the analysis and reports
missing requirements. Install any additional packages it identifies before rendering.

### 2. Configure the data and results locations

Edit [config/paths.R](config/paths.R) to match the local input and output directories.
Relative paths resolve from `01.Scripts`, the directory containing `main.qmd`.
Ensure the prepared data objects, annotations, and saved analysis outputs are
available before running the report.

### 3. Render the report

From the directory containing `main.qmd`, run:

```sh
quarto render main.qmd
```

This executes the four analysis sections in order and produces `main.html`.
The analysis QMD files share data objects through the main document and are intended
to be run through this entry point. The report includes the R session information.

### Saved results and recomputation

The default configuration reuses prepared data, trained models, and statistical
tables, and displays existing figure files. Required saved analysis files must be
present for the corresponding stages to run.

Analysis settings and recomputation switches are defined in
[config/analysis.R](config/analysis.R). Setting `PARAM.REDRAW_PLOTS <- TRUE` redraws
figures; model fitting and statistical recomputation are controlled separately.
Shared figure labels and colors are defined in [config/display.R](config/display.R).

## Recorded software environment

<details>
<summary>R environment and package versions</summary>

Snapshot recorded on 2026-10-09 (UTC): R 4.5.2, platform
`aarch64-apple-darwin20`, macOS 27.0.1. The rendered report records the active
environment through `sessionInfo()`.

| Package | Version |
| --- | --- |
| `knitr` | 1.51 |
| `rmarkdown` | 2.30 |
| `dplyr` | 1.2.0 |
| `tidyr` | 1.3.2 |
| `tibble` | 3.3.1 |
| `purrr` | 1.2.1 |
| `stringr` | 1.6.0 |
| `data.table` | 1.18.2.1 |
| `qs` | 0.27.3 |
| `ggplot2` | 4.0.2 |
| `patchwork` | 1.3.2 |
| `ggrepel` | 0.9.7 |
| `ComplexHeatmap` | 2.26.1 |
| `circlize` | 0.4.17 |
| `MOFA2` | 1.20.2 |
| `reticulate` | 1.45.0 |
| `limma` | 3.66.0 |
| `msigdbr` | 25.1.1 |
| `fgsea` | 1.36.2 |
| `clusterProfiler` | 4.18.4 |
| `ReactomePA` | 1.54.0 |
| `FELLA` | 1.30.0 |
| `KEGGREST` | 1.50.0 |
| `RefMet` | 1.0.0 |
| `OmnipathR` | 3.18.3 |
| `biomaRt` | 2.66.1 |
| `AnnotationDbi` | 1.72.0 |
| `GO.db` | 3.22.0 |
| `GOSemSim` | 2.36.0 |
| `org.Rn.eg.db` | 3.22.0 |
| `GenomicRanges` | 1.62.1 |
| `BSgenome.Rnorvegicus.UCSC.rn7` | 1.4.3 |
| `DT` | 0.34.0 |
| `reactable` | 0.4.5 |
| `MotrpacRatTraining6moData` | 2.0.0 |
| `MotrpacRatTrainingPhysiologyData` | 2.0.0 |

</details>
