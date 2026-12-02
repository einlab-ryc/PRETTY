# 📂 Data

Input data for the analyses. All participant data are pseudonymised: each participant has an identifier `sid` (`PTY_001` to `PTY_187`), the same in every file. The link to the CoRIS identifiers is not distributed.

## 📋 Files

| File | Content | Size |
|---|---|---|
| `metadata.tsv` | Clinical and outcome variables, one row per participant | 187 participants |
| `olink_npx_qced_sid.tsv` | Olink NPX values after quality control (output of `02_2_preprocess_qc_olink.qmd`), one row per participant and protein, with the outcome columns | 138 participants × 326 proteins |
| `elisa_validation.tsv` | ELISA concentrations (mean of duplicates) of LGALS9, CCL13, DAPP1 and SKAP2 | 138 participants × 4 proteins |
| `rnaseq_transcriptomics_counts.tsv` | Gene-level RNA-seq counts from nf-core/rnaseq 3.17 (STAR/RSEM, Ensembl GRCh38 release 112), genes in rows and samples in columns | 63,140 genes × 155 samples |
| `cell_deconvolution_sid.csv` | Proportions of 22 immune cell types estimated with CIBERSORTx (LM22), with the fit statistics (P-value, Correlation, RMSE) | 155 samples |

## 📖 Variables in `metadata.tsv`

| Variable | Description |
|---|---|
| `sid` | Participant identifier |
| `group` | `Event` (case) or `Control` |
| `nadm` | Non-AIDS-defining malignancy (1 = yes, 0 = no) |
| `mace` | Major cardiovascular event (1 = yes, 0 = no) |
| `death_all` | Non-accidental death (1 = yes, 0 = no) |
| `sex` | Sex at birth (`Male`, `Female`) |
| `aids` | History of AIDS (1 = yes, 0 = no) |
| `edulvl` | Educational level |
| `smoke` | Current smoker (1 = yes, 0 = no) |
| `hta` | Hypertension (1 = yes, 0 = no) |
| `art_reg` | ART regimen at initiation |
| `cvmax` | Maximum HIV-1 RNA (copies/mL) |
| `nadircd4` | Nadir CD4 count (cells/µL) |
| `CD4_0`, `CD8_0`, `CD4CD8_0` | CD4 and CD8 counts (cells/µL) and CD4/CD8 ratio at ART initiation |
| `CD4_24m`, `CD8_24m`, `CD4CD8_24` | CD4 and CD8 counts (cells/µL) and CD4/CD8 ratio at year 2 of ART |
| `sid_pair` | `sid` of the matched participant (empty if unmatched) |
| `time` | Months from sampling to the first SNAE (cases) or to the end of follow-up (controls) |
| `age`, `mode`, `paisorigen`, `artini_period`, `months_art_sampling` | Age, HIV acquisition risk group, country of origin, year of ART initiation and months from ART initiation to sampling. Left empty because of the risk of re-identification. The scripts still run, and the values reported in the paper come from the restricted CoRIS data. |

## 🌐 Public repositories

- Raw Olink NPX values: PRIDE, [PAD000042](https://www.ebi.ac.uk/pride/archive/projects/PAD000042). Needed by `02_2_preprocess_qc_olink.qmd` and `06_fig4_elisa_panels.qmd` (see [`analysis/README.md`](../analysis/README.md)).
- RNA-seq reads: European Nucleotide Archive, [PRJEB111779](https://www.ebi.ac.uk/ena/browser/view/PRJEB111779).
- CNICS proteomics and clinical data: BioStudies, [S-BSST2240](https://doi.org/10.6019/S-BSST2240).
- CoRIS clinical data: available on request from the CoRIS Data Access Committee.
