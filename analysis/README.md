# 📂 Analysis scripts

Each script is a Quarto document (`.qmd`) that runs one part of the analysis. Rendered, they produce the HTML reports in `docs/`, published at https://einlab-ryc.github.io/PRETTY/. That page also lists which report produces each figure and table of the paper.

## 🧰 Requirements

- R 4.6.0
- Bioconductor 3.23
- Quarto

The exact package versions used are listed in the "Session info" section at the end of each report.

## ▶️ How to run

Run the scripts from the `analysis/` folder, for example:

```bash
cd analysis
quarto render 05_RNAseq.qmd
mv 05_RNAseq.html ../docs/
```

The numbers give the running order. `04_prots_diffexp.qmd` and `05_RNAseq.qmd` must run before `08_mixomics.qmd` and `09_correlation_analysis.qmd`, which read files written by them.

## 📋 Scripts

| Script | What it does | Data |
|---|---|---|
| `01_matching.qmd` | Propensity-score matching of cases and controls (Stata) | Restricted |
| `02_1_preprocess_metadata.qmd` | Builds the pseudonymised `metadata.tsv` from the CoRIS database | Restricted |
| `02_2_preprocess_qc_olink.qmd` | Quality control of the Olink proteomics data | Public (raw NPX from PRIDE) |
| `03_table1.qmd` | Characteristics of the study population and of each analysis set | Public |
| `04_prots_diffexp.qmd` | Differential protein abundance for the composite endpoint and its components | Public |
| `05_RNAseq.qmd` | Differential gene expression, cell deconvolution and interferon-α gene set analyses | Public |
| `06_fig4_elisa_panels.qmd` | ELISA concentrations by outcome and correlation with Olink | Public (raw NPX from PRIDE) |
| `07_survival_analysis.qmd` | Cox models and Kaplan–Meier curves by biomarker quartile, with ELISA and Olink | Public |
| `08_mixomics.qmd` | Multi-omics integration of proteomics and transcriptomics with DIABLO | Public |
| `09_correlation_analysis.qmd` | Correlations between differentially expressed proteins and genes | Public |
| `10_validation_cnics.qmd` | External validation of Galectin-9 in the CNICS cohort | Public, partly restricted |
| `11_power_calculation.qmd` | Statistical power of the proteomic analyses | Public |

## 🔒 Restricted data

`01_matching.qmd` and `02_1_preprocess_metadata.qmd` need the CoRIS database. In `10_validation_cnics.qmd`, the models adjusted for sex (adjusted Table 3 and Table S17) need an extract from CNICS with the sex of each participant. These scripts read the data from a `restricted_data/` folder at the root of the repository, which is not distributed. Their reports are included so the analysis can be checked.

The CoRIS clinical data are available on request from the CoRIS Data Access Committee.

## 🌐 Files not stored in the repository

Some files are downloaded or created when the scripts run:

- `data/olink_proteomics_npx.csv`: raw Olink NPX values, needed by `02_2_preprocess_qc_olink.qmd` and `06_fig4_elisa_panels.qmd`. Download them from PRIDE (accession PAD000042) and save them with this name in `data/`.
- CNICS data: `10_validation_cnics.qmd` downloads them from BioStudies ([S-BSST2240](https://doi.org/10.6019/S-BSST2240)) when it runs, so it needs an internet connection. If the files are already in `data/`, it reads them from there.
- `data/rnaseq_transcriptomics_vst.tsv` and `data/ensembl112_gene_annotation.tsv`: created by `05_RNAseq.qmd`. The first time it runs, it downloads the Ensembl 112 annotation from Bioconductor's AnnotationHub, so it needs an internet connection and the `AnnotationHub`, `ensembldb` and `callr` packages.
- `results/`: the tables and figures of the paper. Most of the lines that save them are commented out in the scripts. Uncomment them to save the files in `results/`. The differential expression tables of `04_prots_diffexp.qmd` and `05_RNAseq.qmd` (Tables S2–S5 and S7–S10) must be saved there before running `08_mixomics.qmd` and `09_correlation_analysis.qmd`.

## 📝 Notes

- Random steps use a fixed seed (the gene set enrichment in `05_RNAseq.qmd` and the bootstrap in `10_validation_cnics.qmd`).
- `10_validation_cnics.qmd` takes about 3 minutes longer than the others because of the bootstrap.
- In `08_mixomics.qmd`, the DIABLO tuning steps are slow, so they are set to `eval: false` and the chosen values are written in the script.
