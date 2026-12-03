[![DOI](https://zenodo.org/badge/github/1156052640.svg)](https://doi.org/10.5281/zenodo.24758451)

# PRETTY

Code and analysis reports for the paper *Interferon-Associated Inflammation and Galectin-9 Predict Risk of Non-AIDS Events and Mortality in Treated HIV* (under review).

Claudio Díaz-García\*, Laura Martín-Pedraza\*, Javier Martínez-Sanz, Rebecca A. Abelman, Samuel R. Schnittman, Peter W. Hunt, Ana del Amo-de Palacios, Mar Masiá, Marta Rava, Laura Luna, Lucio Jesús García Fraile, Sara Saiz-Baggetto, Eva Orviz García, Roser Navarro, Helena Albendin-Iglesias, Juan Tiraboschi, Santiago Moreno, Elena Moreno§, Sergio Serrano-Villar§, on behalf of the CoRIS cohort.

\*Co-first authors. §Co-senior authors.

## 📊 Analysis reports

The rendered reports, with the code and results for every figure and table in the paper, are at:

**https://einlab-ryc.github.io/PRETTY/**

The page also lists which report produces each figure and table.

## 📌 Abstract

People with HIV (PWH) receiving suppressive antiretroviral therapy (ART) remain at increased risk of severe non-AIDS events (SNAEs) and premature death, but the biological mechanisms that precede these outcomes remain poorly defined. We performed a nested case-control study within CoRIS, a nationwide prospective cohort of 17,671 ART-naive PWH, to identify inflammatory and transcriptional signatures associated with subsequent SNAEs, including their individual components, during suppressive ART. Plasma obtained two years after ART initiation from 187 participants (92 cases and 95 matched controls) underwent high-dimensional proteomic profiling of 326 inflammation-related proteins and RNA sequencing of paired peripheral blood mononuclear cells. Proteomic screening identified 33 differentially expressed proteins in participants who later developed SNAEs, with marked differences across clinical phenotypes. Transcriptomic analyses showed consistent enrichment of type I interferon-stimulated genes among individuals who subsequently developed SNAEs. Among circulating proteins, Galectin-9 (LGALS9) showed the most consistent association with adverse outcomes. We then sought external validation in CNICS using a case-cohort study of ART-suppressed PWH across eight US sites, in which 922 participants with available plasma were randomly sampled from 9,430 eligible individuals and followed longitudinally for non-accidental mortality; 93 deaths occurred over a median follow-up of 9 years. In this independent cohort, higher LGALS9 plasma levels showed a clear graded association with shorter time to death. These findings connect Galectin-9 and interferon-linked immune activation to the inflammatory milieu that precedes major non-AIDS outcomes in treated HIV, and support Galectin-9 as a candidate for outcome-guided validation.

## 📂 Repository structure

```
analysis/   Quarto scripts, numbered in the order they run
data/       Public input data (pseudonymised)
docs/       Rendered HTML reports, published with GitHub Pages
```

How to run the scripts, and which ones need restricted data, is explained in [`analysis/README.md`](analysis/README.md). The data files and their sources are described in [`data/README.md`](data/README.md).

## 📄 Citation

If you use this code, please cite the paper. The full reference will be added here after publication.

## 📜 License

The code is released under the MIT License. See [`LICENSE`](LICENSE).

## 📬 Contact

- Claudio Díaz García (claudio.digar@gmail.com / claudio.diaz@salud.madrid.org)
- Sergio Serrano Villar (serranovillar@gmail.com / sergio.serrano@salud.madrid.org)
- Elena Moreno del Olmo (elena.moreno86@gmail.com / emolmo@salud.madrid.org)
- Laura Martín Pedraza (lauramp627@gmail.com)
