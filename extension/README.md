# Extension: composition and activity programmes in the human MASLD liver

This folder holds the analyses added after v1.0.0 of the repository. It does not modify any file of the main pipeline
(`scripts/01`–`18`, `Makefile`, `results/`). Everything here uses public data only.

## What is in each folder

| Folder | Content |
|---|---|
| `scripts/` | Steps 19–40 and `ext_common.py` (loaders and the single implementation of the meta-analysis used by steps 21b, 31–35, 37 and 38) |
| `asrun/` | Exact code of the blocks that are not scripts yet, cut from the recorded session, and the full record (`session_record.ipynb`, 144 cells with outputs) |
| `metadata/` | Public sample annotation that the scripts need and that GEO does not ship as a table (series records, pairing of GSE175448 and GSE83452, probe map of GPL16686) |
| `intermediate/` | Per-cohort coefficients of step 21 (`two_axes_per_cohort.pkl`) and the gene sets and modules derived from them |
| `results/blockN/` | Tables and figures as produced during the analysis, by block |
| `results/rerun/` | Outputs of steps 21b and 31–40 re-run from the scripts in this folder on 2026-12-04 |

## How to run

```bash
conda env create -f extension/environment.yml && conda activate liver-spectra-ext
bash extension/fetch_inputs.sh /path/to/inputs            # GEO supplementary files, about 1.9 GB
bash extension/run_extension.sh /path/to/inputs /path/to/out
```

`run_extension.sh` starts from `intermediate/two_axes_per_cohort.pkl`. To rebuild that file run step 21 (pyDESeq2, slow on a laptop):
`python extension/scripts/21_fibrosis_vs_activity.py <repo_root> <inputs>/geo extension/metadata/geo_series.pkl <outdir>`.
Steps 19–30 take their arguments from the command line; each script states its usage in the first lines.

## Status of each block

| Block | Content | Code | Status |
|---|---|---|---|
| 1–4 | Robust meta-analysis, replication cohorts, two-axis models | 19, 20, 21, **21b** | scripted; 21b re-run |
| 5 | Target tiers and tractability | `asrun/block5_*` | as-run code only |
| 6 | Tesamorelin, longitudinal per gene, genetic direction, colocalisation | `asrun/block6_*` | as-run code only |
| 7 | Reference deconvolution, controls, serum proteomics | 22, 23, 24 | scripted |
| 8 | Sample type, sensitivity with pyDESeq2 | 25 | scripted |
| 9 | H3K27ac, regulons, ENCODE binding | 26, 27 | scripted |
| 10 | Cell type of peaks, motifs; first evolution model | 28, 29 | scripted; 29 is superseded by 34 |
| 11 | Diet and bariatric cohort GSE83452, per gene | `asrun/block11_*` | as-run code only; the paired score analysis is in 34 |
| 12 | Liver and plasma proteomes, CollecTRI; De Nardo 2025 | 30; `asrun/block12_*` | scripted except De Nardo |
| 13 | Dilution, NAS components, sex and age | **33**; male-like score in `asrun/block13_*` | scripted except the male-like score |
| 14–15 | Tests of the model, paired cohorts, measurement model | **34** | scripted, re-run |
| 16–17 | Activity modules, length-adjusted axis, scores | **31, 32, 33** | scripted, re-run |
| 18 | Audit | **35** | scripted, re-run |
| 19 | Sample size of a trial by fibrosis endpoint | **36** | scripted, re-run |
| 20 | Reduced gene panels (20 genes per score) | **37** | scripted, re-run |
| 21 | Positional spectra of the main pipeline against composition and activity programmes | **38** | scripted, re-run |
| 22 | Spectral results of the main pipeline with control for the long-gene axis and composition | **39** | scripted, re-run |
| 23 | Sensitivity of the robust label (leave-one-cohort-out, Hartung-Knapp) | **40** | scripted, re-run |

Re-run check: steps 31–35 reproduce the tables of the analysis (modules identical; `Table_Y1`, `Table_Y5` identical;
measurement model 0.96 [0.51, 1.34] against 0.96 [0.51, 1.37], the difference is the bootstrap seed).

## Numbers that changed with the single meta-analysis function

The meta-analysis was implemented three times with small differences. With `ext_common.dl_meta` the headline counts are:
unadjusted fibrosis 2,076 (table of block 4: 2,077), unadjusted NAS 460 (461), adjusted fibrosis 39 (40), adjusted NAS 399 (399).
Use `results/rerun/b21/Table_D2_two_axes_summary.csv` from now on.


## After external review (ext-v0.5.0)

- **The robust label depends on the estimator of uncertainty** (step 40). Of 399 activity genes and 39 adjusted fibrosis genes, 118 and 4
  keep the label in all eight leave-one-cohort-out rounds, and none passes FDR < 0.05 with the modified Hartung-Knapp test (with k = 8
  the smallest attainable FDR is 0.25). The sign is the same in all eight rounds for 386 and 38. Gene lists are therefore sets of
  consistent direction, not lists of individually significant genes; conclusions rest on set-level replication (held-out cohorts,
  external cohort, chromatin, protein, permutation null). Scores from the 118-gene core agree with the full set (rho 0.92 to 0.97).
- **Step 37** no longer lets the held-out cohort enter the expression filter or the module definition. The composition panel keeps
  rho 0.26 to 0.68 with stage in 8 of 8 held-out cohorts; only 7 of its 20 genes are in all eight fold panels, so the test validates the
  procedure. Activity panels are unstable across folds and the inflammatory-matrix panel has 3 to 20 genes whatever its nominal size.
  Scores need a fixed reference: `Table_P4` shows that half a cohort as reference reproduces the score (rho 0.998).
- **Step 36** now varies how much of the treatment effect the score registers and uses the reliability of the 20-gene panel:
  from 28 per arm (full score, full response) to 110 (half response) and 174 (panel, half response), against 63 for the binary endpoint.
- **Step 34**: undefined bootstrap resamples are excluded from the denominator and their share is reported (`Table_W4`).
- **Step 19**: the docstring lists the files the script writes (R0, R1).
- **Main pipeline, `scripts/05`**: neighbourhoods "within one TAD" counted the label -1 (outside every domain) as a domain. The
  function is fixed; step 05 has to be re-run and the audit value (now a placeholder, 0.34) set from the new table.

## Known limits (see also `results/rerun/b35`)

1. "Composition" means cell-type programmes: markers and deconvolution in bulk tissue cannot separate cell number from cell state.
2. Modules and the hepatocyte contrast H = M2 − M1 were defined after looking at the data; results that rest on them are exploratory.
   They hold when genes are selected in seven cohorts and tested in the eighth (`Table_Z2`).
3. The length-adjusted axis (step 32) and all scores use OLS on log2 expression. The primary pyDESeq2 model with the gene-length
   covariate, and without marker genes among the tested genes, has not been run.
4. Five cohorts enter the meta-analysis with pyDESeq2 and three with OLS (no raw counts).
5. The measurement model has one cohort of 58 untreated pairs; the activity side is not identified (intervals from −0.8 to 0.9,
   reliabilities above 1 in `Table_W4` are artefacts of that).
6. Patients shared between cohorts were not checked. The genetic-direction table of block 6 needs gene-by-gene review.
7. Step 36 assumes that a drug that lowers true fibrosis moves the composition score in proportion; no trial of an effective
   drug has tested this. The saving in sample size goes from none to about 20-fold depending on the error of staging and on the
   reliability of the composition score (`Table_T1`, `Table_T3`).
8. Step 37: the 20-gene composition panel holds in held-out cohorts and in FFPE pairs; the reduced inflammatory-matrix and
   hepatocyte panels lose performance in FFPE pairs and are not ready (`Table_P3`).
9. Step 38: the long-range positional structure of the composition-adjusted fibrosis effect disappears when the long-gene index
   is a covariate (band above 300 genes: z 3.9 to 1.1). Gene length is itself organised along the genome, so long-wavelength
   positional signals need this control. The scores come from the same expression as the spectra: association, not cause.
10. Step 39: the long-gene index is not associated with stage (rho -0.05), so it does not explain the stage effects of the main
    pipeline; it is the largest source of variation of the log spectra between samples. Composition explains the stage effect on
    the offset and on the exponent of most chromosomes (11 to 4); chromosome 5 keeps its effect under every model.
11. Blocks 5, 6, 11 and part of 12 and 13 are not scripts. Their code in `asrun/` uses scratch paths and service clients of the session.
