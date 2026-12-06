# Liver Spectra

### Tissue remodelling and metabolic activity across fibrosis stages in the human MASLD liver

[![Python](https://img.shields.io/badge/Python-3.12-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![tests](https://github.com/Danpc11/Liver_Spectra/actions/workflows/tests.yml/badge.svg)](https://github.com/Danpc11/Liver_Spectra/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24886357.svg)](https://doi.org/10.5281/zenodo.24886357)

[![Graphical abstract](extension/manuscript_figures/Graphical_Abstract_MASLD.png)](extension/manuscript_figures/Graphical_Abstract_MASLD.pdf)

---

## What this is

This repository reproduces the tables and figures of a study of how the human liver transcriptome changes with fibrosis
stage and with histological activity in metabolic dysfunction-associated steatotic liver disease (MASLD). It has two parts
that share code and data:

| Part | Data | Question | Where |
| --- | --- | --- | --- |
| **Main pipeline** (v1.0.0) | 437 biopsies of three cohorts; scRNA-seq, snRNA-seq, GTEx, eQTL, GWAS | positional spectra of the transcriptome, cell composition across stages, an F4 mechanotransduction signature | `scripts/`, `results/` |
| **Extension** (steps 19 to 67) | 812 biopsies of eight cohorts; liver and plasma proteomes, H3K27ac, DNA methylation, paired biopsies, single-nucleus atlas | a remodelling component that follows stage and an activity component that follows NAS; their two phases, reversal and drug targets | `extension/` |

The figures of the manuscript are drawn by the extension (step 58), from the primary model of step 44; the final
versions, with their schematics, are in `extension/manuscript_figures/`.
`extension/results/primary` holds the numbers to quote.

---

## Key findings

Primary model, eight cohorts, 812 biopsies, 13,213 genes.

1. **Two separable components.** 1,567 genes change robustly with fibrosis stage and 579 with NAS. Cell-type scores
   absorb most of the stage effect and little of the NAS effect: the effect left is 0.23 for stage and 0.81 for NAS,
   and 0.28 and 0.83 when composition is estimated from an independent single-nucleus atlas. At equal stage and
   cell-type scores, 440 genes follow NAS (the activity component); none of 300 permutations under three nulls reaches
   that count (maximum 131; empirical P 0.0099 for each null) (Fig. 1).
2. **Remodelling, not only proportions.** The stage genes that rise are genes of stellate, cholangiocyte and immune
   cells; those that fall are hepatocyte genes that also fall inside hepatocyte nuclei (rho 0.70 with stage) (Fig. 1).
3. **Two phases along stage.** The slope changes at F2 in 4 of 16 curated signatures (q < 0.05): sinusoidal endothelium
   falls faster, and capillarised endothelium, YAP/TEAD targets and MRTF/SRF targets rise faster after F2.
   Scar-associated macrophages rise mainly before F2 and follow NAS. The activity score falls after F2 (change of slope
   -0.72), also when its genes are selected without the cohort in which it is scored (-0.55; P = 0.0005) and without the
   two cohorts sampled around liver cancer (Figs. 2, 3).
4. **The same contrast in other layers.** Cell-type scores remove the stage association in promoter H3K27ac (17,894 peaks
   to 0) and in the liver proteome (87 proteins to 0), and leave most of the NAS association (2,944 to 2,434 peaks;
   132 to 102 proteins) (Fig. 4).
5. **What reverts.** After bariatric surgery with resolution of NASH the activity programme falls by 3.68 NAS points
   (2.91 to 4.73) and remodelling by 0.29 stages; after diet with resolution, by 0.64 NAS points (Fig. 5).
6. **Where the drugs act.** Receptors of the hepatocyte-directed metabolic drugs fall with stage (THRB -0.21 SD per stage
   before F2 and -0.34 after). The programmes that accelerate after F2 have no drug tested in MASH. 20 activity and 40
   remodelling genes are targets of approved drugs that act against their direction in disease (17 and 32 with a drug
   approved outside oncology): a list of hypotheses for repositioning (Fig. 6).

Results of the main pipeline (positional architecture, thresholds of composition, the F4 mechanotransduction
signature, neighbouring genes and shared eQTLs) are summarised under [Main pipeline](#main-pipeline-v100).

---

## Figures

| | | |
| --- | --- | --- |
| [![Fig. 1](extension/manuscript_figures/Fig1_two_components.png)](extension/manuscript_figures/Fig1_two_components.pdf) **Fig. 1** Two components | [![Fig. 2](extension/manuscript_figures/Fig2_two_phases.png)](extension/manuscript_figures/Fig2_two_phases.pdf) **Fig. 2** Two phases | [![Fig. 3](extension/manuscript_figures/Fig3_biology_of_the_two_phases.png)](extension/manuscript_figures/Fig3_biology_of_the_two_phases.pdf) **Fig. 3** Biology of the two phases |
| [![Fig. 4](extension/manuscript_figures/Fig4_other_layers.png)](extension/manuscript_figures/Fig4_other_layers.pdf) **Fig. 4** Other layers | [![Fig. 5](extension/manuscript_figures/Fig5_reversal.png)](extension/manuscript_figures/Fig5_reversal.pdf) **Fig. 5** What reverts | [![Fig. 6](extension/manuscript_figures/Fig6_where_the_drugs_act.png)](extension/manuscript_figures/Fig6_where_the_drugs_act.pdf) **Fig. 6** Where the drugs act |

Supplementary figures of the manuscript (all under `extension/results/rerun/`):

| | File | Content |
| --- | --- | --- |
| S1 | [`b61/SuppFig_quality`](extension/results/rerun/b61/SuppFig_quality.pdf) | meta-analysis P values, agreement between cohorts, leave one cohort out, heterogeneity, permutation nulls |
| S2 | [`b58/SuppFig_additional_panels`](extension/results/rerun/b58/SuppFig_additional_panels.pdf) | features by layer, effect left by range of stages, serum proteins with semaglutide, drug targets |
| S3 | [`b59/SuppFig_hinge_robustness`](extension/results/rerun/b59/SuppFig_hinge_robustness.pdf) | position of the breakpoint, leave one cohort out, age and sex, protein against RNA, NAS by component |
| S4 | [`b58/SuppFig_activity_programme`](extension/results/rerun/b58/SuppFig_activity_programme.pdf) | Hallmark sets and regulons across layers, co-expression modules |
| S5 | [`b55/Fig_methylome_composition`](extension/results/rerun/b55/Fig_methylome_composition.pdf) | DNA methylation with advanced fibrosis (GSE180474) |
| S6 | [`b63/SuppFig_single_nucleus`](extension/results/rerun/b63/SuppFig_single_nucleus.pdf) | composition measured with single-nucleus data |
| S7 | [`b58/SuppFig_sign_agreement`](extension/results/rerun/b58/SuppFig_sign_agreement.pdf) | agreement of sign between RNA, methylation, H3K27ac and the change after surgery |
| S8 | [`b65/SuppFig_held_out_signature`](extension/results/rerun/b65/SuppFig_held_out_signature.pdf) | activity signature selected without the cohort in which it is scored; cohort context |

The supplementary tables of the manuscript, named by their number there (S2 to S9), are in
[`extension/supplementary_tables/`](extension/supplementary_tables/README.md).

The figure sets of v1.0.0 are kept: `results/figures/jhep/` (main and supplementary) and
`results/figures/genome_research/`.

---

## Included datasets

### Main pipeline

| Dataset | Content | Role here | Reference |
| --- | --- | --- | --- |
| [GSE130970](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130970) | bulk RNA-seq, 78 liver biopsies | discovery cohort | Hoang et al., *Sci Rep* 2019 · [10.1038/s41598-019-48746-5](https://doi.org/10.1038/s41598-019-48746-5) |
| [GSE135251](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE135251) | bulk RNA-seq, 216 liver biopsies | discovery cohort | Govaere et al., *Sci Transl Med* 2020 · [10.1126/scitranslmed.aba4448](https://doi.org/10.1126/scitranslmed.aba4448) |
| [GSE162694](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162694) | bulk RNA-seq, 143 livers incl. normal histology | discovery cohort | Pantano et al., *Sci Rep* 2021 · [10.1038/s41598-021-96966-5](https://doi.org/10.1038/s41598-021-96966-5) |
| [GSE136103](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136103) | scRNA-seq, 5 healthy and 5 cirrhotic livers | within-lineage validation (non-parenchymal) | Ramachandran et al., *Nature* 2019 · [10.1038/s41586-019-1631-3](https://doi.org/10.1038/s41586-019-1631-3) |
| [GSE202379](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202379) | snRNA-seq, 59 samples from 47 SAF-staged donors | within-lineage validation incl. hepatocytes | Gribben et al., *Nature* 2024 · [10.1038/s41586-024-07465-2](https://doi.org/10.1038/s41586-024-07465-2) |
| [GTEx v8 / v10–11](https://gtexportal.org) | liver cis-eQTL; bulk expression of 11 tissues | shared eQTLs; tissue specificity | GTEx Consortium, *Science* 2020 · [10.1126/science.aaz1776](https://doi.org/10.1126/science.aaz1776) |
| [eQTL Catalogue QTD000266](https://www.ebi.ac.uk/eqtl/) | fine-mapped liver eQTL credible sets | shared eQTLs (fine-mapped) | Kerimov et al., *PLoS Genet* 2023 · [10.1371/journal.pgen.1010932](https://doi.org/10.1371/journal.pgen.1010932) |
| [GWAS Catalog](https://www.ebi.ac.uk/gwas/) | genome-wide significant associations | MASLD and cirrhosis loci, comparison traits | Sollis et al., *Nucleic Acids Res* 2023 · [10.1093/nar/gkac1010](https://doi.org/10.1093/nar/gkac1010) |
| [Liver TADs](https://github.com/emcarthur/TAD-stability-heritability) | liver topologically associating domains (hg19) | TAD tests | McArthur & Capra, *Am J Hum Genet* 2021 · [10.1016/j.ajhg.2020.12.008](https://doi.org/10.1016/j.ajhg.2020.12.008) |
| [DoRothEA](https://github.com/saezlab/dorothea) · [MSigDB Hallmark](https://www.gsea-msigdb.org) | TF regulons; Hallmark gene sets | TF activity; GSEA | Garcia-Alonso et al., *Genome Res* 2019 · Liberzon et al., *Cell Syst* 2015 |

The three bulk cohorts are shipped in `data/raw/` as raw counts; all other resources are downloaded (see [Reproduce the analysis](#reproduce-the-analysis)), because of their size and their own licences.

---


### Extension

The extension downloads its inputs with `extension/fetch_inputs.sh` (checksums in
`extension/results/rerun/b35/Table_Z4_input_manifest_sha256.csv`); steps that need files outside GEO run only when the
corresponding variable is set (see `extension/README.md`).

| Data | Accession | Role |
| --- | --- | --- |
| bulk RNA-seq and arrays, five more staged cohorts | GSE174478, GSE281797, GSE193066, GSE192959, GSE193080 | discovery (eight cohorts with the three above) |
| external cohorts | GSE225740, GSE240729, GSE276114 | validation of the scores |
| paired biopsies | GSE193066 (untreated), GSE83452 (diet, bariatric surgery), GSE150026 (tesamorelin), GSE175448 (cenicriviroc) | persistence and reversal |
| liver and plasma proteomes | ATLAS (Boel et al. 2025), Niu et al. 2022 (PXD027722), De Nardo et al. 2025 | protein layer, repeated histology |
| H3K27ac CUT&RUN, 99 biopsies; liver multiome peaks | GSE267119; GSE296875 | chromatin layer |
| DNA methylation, 325 individuals | GSE180474 | methylome with advanced fibrosis |
| single-nucleus atlases | GSE212837 (reference), GSE202379 | composition measured without marker scores |
| regulons, drugs | CollecTRI, MSigDB Hallmark, Open Targets Platform | mechanism, targets and drugs |

---

## Repository structure

```
scripts/                         main pipeline: common.py, steps 00-18, audit_numbers.py
data/raw/                        bulk counts, GEO metadata, gene-order grid (shipped)
data/external/                   downloaded resources (inventory: Data manifest, section B, below)
data/curated/drug_landscape.csv  curated pharmacology of candidate genes, with reviewed evidence categories
results/tables/                  supplementary tables of the main pipeline (CSV)
results/figures/                 v1.0.0 figure sets: jhep/ (main and supplementary) and genome_research/
extension/
    scripts/                     steps 19-67; ext_common.py (loaders), ext_stats.py (statistics), ext_fig.py, ext_opentargets.py
    run_extension.sh             launcher of steps 21b-67; fetch_inputs.sh downloads the GEO inputs
    metadata/                    sample annotation, curated drugs, signatures and programmes
    manuscript_figures/          the six main figures in their final form, with their schematics
    supplementary_tables/        tables cited in the manuscript, named by their number (step 67)
    results/primary/             every step on the primary model: the numbers to quote
    results/rerun/b19-b66/       tables and figures of each step, including the figures of the manuscript (b58)
tests/                           test suite (pytest)
CHANGELOG.md · CITATION.cff · LICENSE
```

---

## Reproduce the analysis

```bash
git clone https://github.com/Danpc11/Liver_Spectra.git && cd Liver_Spectra
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

make external     # DoRothEA, Hallmark GMT, liver TADs; then add the files listed in the Data manifest, section B, below
make all          # main pipeline, raw counts to every table and figure (~60 min, one core, < 3 GB RAM)
```

| Target | Runs |
| --- | --- |
| `make external` | downloads the public resources |
| `make analysis` | the analysis steps (tables only) |
| `make figures` | steps 09, 10, 16 and 17 (needs `results/intermediate/` from a previous run) |
| `make all` | everything, in order |
| `make audit` | checks the numbers quoted from the main pipeline against the tables |
| `make test` | runs the test suite |
| `make clean` | deletes generated results |

The extension runs after step 01 of the main pipeline, in its own environment:

```bash
conda env create -f extension/environment.yml && conda activate liver-spectra-ext
bash extension/fetch_inputs.sh /path/to/inputs              # GEO supplementary files, about 1.9 GB
bash extension/run_extension.sh /path/to/inputs /path/to/out
```

### Tests

```bash
pip install -r requirements.txt -r requirements-test.txt
python -m pytest                      # about 300 tests, 10 s; no download
LS_NETWORK_TESTS=1 python -m pytest   # also queries the Open Targets API
```

The suite checks the shared statistics against reference implementations (Benjamini-Hochberg, DerSimonian-Laird,
per-gene OLS, positional spectra on signals of known period), the integrity of the repository (every script compiles,
launchers and documentation point at existing files, every shipped table parses, metadata agree), and the numbers
quoted from the shipped tables (the 81 checks of `audit_numbers.py` and the headline counts of the primary model). One
end-to-end test runs step 01 and the meta-analysis of step 21b on the shipped inputs and reproduces
`extension/results/primary/b21` exactly (`-m "not slow"` skips it). The suite runs on every push through GitHub Actions.

---

## Limitations

- **Cross-sectional data.** Stage trajectories, the change of slope at F2 and the F4 signature compare patients, not
  times; liver stiffness was not measured. The data do not establish causality, bistability or irreversibility.
- **Cell-type scores.** Marker-based scores are not cell fractions and change with cell state; "remodelling" means the
  part of the stage effect that they absorb.
- **Set-level replication.** No single activity gene passes the modified Hartung-Knapp test with eight cohorts; the
  activity genes are a set of consistent direction, replicated across cohorts, layers and permutations.
- **Cohort structure.** Most normal biopsies come from one cohort; the paired and interventional cohorts are small.
- **Targets and drugs** are ranked hypotheses, not tested effects.

Limits of each step are in `extension/README.md` (Known limits) and in the main pipeline section below.

---

## Publication

A manuscript based on these analyses is in preparation for the *Journal of Hepatology*. Until it is published, please
cite the archived software release below.

---

## Citation

Software: Torres-Pantoja SM, Violante-Soria V, Tovar H, Pérez-Calixto MP, Vázquez-Victorio G, Cervera A, Pérez-Calixto D.
*Liver_Spectra* (v2.1.2). Zenodo; 2026. [doi:10.5281/zenodo.24886357](https://doi.org/10.5281/zenodo.24886357).
A machine-readable citation is in [`CITATION.cff`](CITATION.cff), which GitHub exposes through *Cite this repository*.

---

## Licence

Source code is distributed under the [MIT licence](LICENSE). The third-party datasets analysed here (GEO, GTEx, eQTL
Catalogue, GWAS Catalog, PRIDE, Open Targets, liver TAD partitions) remain under their own terms; values derived from
them in `results/` and `extension/results/` should be cited together with the original sources listed in
[Included datasets](#included-datasets).

---

## Main pipeline (v1.0.0)

1. **A stage-stable positional architecture.** Ordering genes by chromosomal position and computing positional
   spectra in 437 biopsies reveals 186 spatial frequencies above the 1/f background in ≥90% of biopsies, most enriched
   in liver among 11 GTEx tissues and unchanged from normal liver to F4.
2. **Composition changes with thresholds.** Composition scores change largely linearly with stage, with additional
   steps at fibrosis onset and, for cholangiocytes, at F3–F4.
3. **An F4-associated mechanotransduction signature.** After composition adjustment, 291 genes increase and 547
   decrease at F4 beyond their linear trends, including YAP/TAZ targets (*CCN1*, *CCN2*, *AMOTL2*, *THBS1*), with
   SMAD, NF-κB, STAT3 and HIF1A activity.
4. **Coordinated neighbouring genes within lineages.** Stage effects are autocorrelated between neighbouring genes
   (lag-1 r = 0.17, z = 20), independent of TADs, and coupled within cell populations, including hepatocyte nuclei
   (z = 17). Stage-coupled pairs share same-direction liver eQTLs more often (odds ratio 1.76).
5. **Candidate genes with different trajectories.** Of 154 within-lineage candidates, 86 rise with linear trends
   (*THBS2*, *TREM2*, *IL32*, *LGALS3*) and 17 increase at F4 (*CCN2*/CTGF, *CCN1*, *TIMP1*, *VWF*).

Limits specific to this part: the F4 signature rests on threshold models; GSE202379 has four biopsy-staged F4 donors;
eQTL sharing is enriched among stage-coupled pairs but not among pairs coupled after composition adjustment; the GWAS
overlap tests are nominal (15 tests, none survives Bonferroni correction).

---

## Technical reference

### Pipeline

| Step | Script | What it does | Main outputs |
| --- | --- | --- | --- |
| 00 | `00_fetch_external.sh` | downloads DoRothEA, Hallmark v7.0 GMT (public mirror), liver TAD partitions; extracts GSE136103 | `data/external/*` |
| 01 | `01_prepare_expression.py` | parses GEO characteristics, defines conditions (Normal/Control/F0–F4), median-of-ratios + log2, cohort correction protecting condition | S1, `expr*.pkl`, `meta.pkl` |
| 02 | `02_spectra.py` | per-sample positional spectra (periodogram and multitaper), 1/f whitening, grid-mask control, universal peaks, condition spectra, stage effects per frequency and band | S2a–e, `W_adj.pkl`, `W_mt.pkl` |
| 03 | `03_specparam.py` | aperiodic offset and exponent and periodic peak count per sample × chromosome; stage models | S3a–d |
| 04 | `04_differential_expression.py` | pyDESeq2 ordinal stage and F4 vs Normal; spatial autocorrelation of the DE statistic; adjacent concordant pairs; contiguous neighbourhoods | S4a–c, S5a–c, `de.pkl` |
| 05 | `05_composition_distance_tads.py` | marker-based composition; composition-adjusted stage effects; distance, orientation, co-expression; liver TADs, distance-matched TAD test and TAD containment; spectral parameters with composition; threshold-vs-linear (AIC) | S5d–k, S6a–d, S7a–b, `pairs.pkl`, `K_tad.pkl` |
| 06 | `06_single_cell.py` | GSE136103 QC, marker annotation, pseudobulk, within-population statistics, autocorrelation and neighbour co-expression | S8a–e |
| 07 | `07_gsea_tf.py` | pre-ranked GSEA (Hallmark) on raw and composition-adjusted statistics; DoRothEA TF activity; shared TFs in coupled pairs; TF × Hallmark overlap | S10a–h |
| 08 | `08_targets_fingerprint.py` | within-lineage candidates (bulk × composition × single cell, with curated pharmacology); hepatocyte class and drug targets; spectral classification with real vs shuffled gene order | S9a–d, S11 |
| 09 | `09_make_figures.py` | Genome Research figure set, Figs 1–5 | `results/figures/genome_research/` |
| 10 | `10_make_circos.py` | Genome Research Figs 6–7 (circos genome map; TF × Hallmark chord) | `results/figures/genome_research/`, S5j |
| 12 | `12_eqtl_shared_variants.py` | liver eQTL credible sets (eQTL Catalogue QTD000266): shared variants in coupled vs uncoupled neighbours | S13a–c |
| 13 | `13_gtex_tissues.py` | spectra in 11 GTEx tissues; tissue specificity; replication of biopsy peaks | S14a–f |
| 14 | `14_eqtl_gtex_signif_pairs.py` | GTEx v8 liver significant eQTL pairs: shared same-direction variants, Mantel–Haenszel stratified by distance | S13d–g |
| 15 | `15_gwas_loci_neighbourhoods.py` | MASLD and cirrhosis GWAS loci (curated and GWAS Catalog, with comparison traits) in coordinated neighbourhoods | S16, S16b–d |
| 15b | `15b_mechanical_switch.py` | mechanotransduction scores and thresholds, F4-likeness of composition, per-gene F4 step, GSEA, TF activity, positional scale, cell of origin, candidate timing, hepatocyte programme | S7c, S15, S17a–i |
| 18 | `18_snrnaseq_gse202379.py` | snRNA-seq of 47 donors: annotation, donor pseudobulk, concordance with bulk, hepatocyte class, neighbour coupling and co-expression, F4 signature within populations | S18a–h |
| 16 | `16_figures_jhep.py` | Journal of Hepatology Figs 1–6 and Table 1 | `results/figures/jhep/` |
| 17 | `17_supplementary_figures.py` | supplementary figures in order of citation | `results/figures/jhep/supplementary/` |

### Data manifest

#### A. Inputs (`data/raw/`, shipped)

| File | Content | Size | Source |
| --- | --- | --- | --- |
| `counts/counts_GSE130970.tsv` | raw gene counts, 26,808 Ensembl genes × 78 samples | 12 MB | GEO GSE130970 (Hoang 2019) |
| `counts/counts_GSE135251.tsv` | raw gene counts × 216 samples | 15 MB | GEO GSE135251 (Govaere 2020) |
| `counts/counts_GSE162694.tsv` | raw gene counts × 143 samples | 10 MB | GEO GSE162694 (Pantano 2021) |
| `metadata/metadata_GSE*.tsv` (3) | GEO sample characteristics (fibrosis stage, NAS, sex, age) | <100 kB | GEO series matrices |
| `grid/<GSE>_gene_grid.tsv` (5) | positional grid: chr, grid_index, gene_id, gene_name (union of the five files is used) | 2–3 MB | this project |

#### B. External resources (`data/external/`, downloaded)

| File | Content | Source |
| --- | --- | --- |
| `dorothea_hs.rda` | DoRothEA human regulons | github.com/saezlab/dorothea |
| `hallmark.gmt` | MSigDB Hallmark v7.0 symbols | public mirror (replace with the official MSigDB download) |
| `TAD-stability-heritability-master/…/Liver_leung2015/` | liver TAD partitions (hg19) | github.com/emcarthur/TAD-stability-heritability |
| `GSE136103/*_{matrix.mtx,genes.tsv,barcodes.tsv}.gz` | human liver scRNA-seq | GEO GSE136103 (`GSE136103_RAW.tar`, 436 MB) |
| `GSE202379/GSM*_raw_counts_csv.gz` (59) + series matrix | snRNA-seq of 47 MASLD donors | GEO GSE202379 |
| `QTD000266.credible_sets.tsv.gz` | liver eQTL credible sets | eQTL Catalogue FTP `susie/QTS000015/QTD000266/` |
| `gwas-catalog-download-associations-v1.0-full.tsv` | GWAS Catalog full associations (required by step 15) | GWAS Catalog downloads |
| `Liver.v8.signif_variant_gene_pairs.txt.gz`, `Liver.v8.egenes.txt.gz` | GTEx v8 liver cis-eQTL | GTEx Portal (GTEx_Analysis_v8_eQTL.tar) |
| `gtex/gene_reads_*_<tissue>.gct.gz` (11) | GTEx gene read counts per tissue (v11; whole blood v10) | GTEx Portal |
| GRCh37 Ensembl 100 gene table | coordinates and strand | bundled in the `pyannotables` package |

#### C. Generated tables (`results/tables/`)

| Table | Content | Script |
| --- | --- | --- |
| S1 | samples: cohort, condition, ordinal stage, sex, age, NAS | 01 |
| S2a–e | consensus spectrum and universal peaks; condition spectra; stage effects per frequency and band; band profiles | 02 |
| S3a–d | spectral parameterisation per sample and chromosome; stage models | 03 |
| S4a–c | DESeq2 (F4 vs Normal, ordinal stage); programme enrichment | 04 |
| S5a–c | autocorrelation, adjacent pairs and contiguous neighbourhoods of the DE statistic | 04 |
| S5d–k | composition-adjusted autocorrelation; TADs; adjacent pairs; distance; orientation; TAD test; pathway links (S5j, step 10); TAD containment | 05 |
| S6a–d | marker counts; composition scores; per-gene stage effects with and without composition; spectral parameters with composition | 05 |
| S7a–c | threshold vs linear models; within-stage bimodality; F4-likeness (S7c, step 15b) | 05, 15b |
| S8a–e | scRNA-seq annotation, co-expression, autocorrelation, statistics, mean expression by population | 06 |
| S9a–d | within-lineage candidates with pharmacology; bulk × single-cell integration; hepatocyte class; hepatocyte drug targets | 08 |
| S10a–h | GSEA, TF activity, shared regulators, TF × pathway matrix | 07 |
| S11 | spectral classification with real vs shuffled gene order | 08 |
| S13a–g | shared liver eQTL variants (credible sets; GTEx significant pairs) | 12, 14 |
| S14a–f | GTEx tissue spectra and peak sharing | 13 |
| S15, S15b | mechanotransduction programme scores and threshold tests | 15b |
| S16, S16b–d | GWAS loci (curated; GWAS Catalog by trait; per locus) | 15 |
| S17a–i | F4 signature: per-gene step, GSEA, TF activity, positional organisation, cell of origin, candidate timing, hepatocyte programme | 15b |
| S18a–h | snRNA-seq: composition, within-population effects, concordance, hepatocyte class and targets, coupling, F4 signature, co-expression | 18 |

### Column glossary (Spanish labels kept for provenance)

The pipeline was developed in Spanish and some column values in the generated tables retain Spanish labels. They are
stable identifiers, not free text:

| In the tables | Meaning |
| --- | --- |
| `estadio` | condition / fibrosis stage (`Normal`, `Control`, `F0`–`F4`) |
| `orden` | ordinal stage, 0 (Normal/Control) to 5 (F4) |
| `cohorte`, `muestra`, `sexo`, `edad` | cohort, sample, sex, age |
| `Hepatocito`, `HSC`, `Colangiocito`, `Macrofago`, `Linfocito`, `Endotelio` | hepatocyte, stellate/myofibroblast, cholangiocyte, macrophage, lymphocyte, endothelium |
| `Mesenquima_HSC`, `Fagocito_mononuclear` | single-cell populations: mesenchyme/stellate, mononuclear phagocyte |
| `banda`, `periodo` | period band, period in genes |

The positional grid is the union of five per-cohort grid files; two of them (GSE142530, GSE276114) come from cohorts
not otherwise analysed but contribute gene slots, so all five files are required to reproduce the grid.

### Notes on reproducibility

- Two clean end-to-end re-runs reproduce the released tables; key values include 13,816 genes, 186 universal peaks,
  422 neighbourhoods, a ~80% reduction in the variance of stage statistics after composition adjustment, and an offset
  stage t of −8.1 → +1.3 (R² 0.15 → 0.65) after composition (Table S6d).
- `pyannotables` ships Ensembl 100 GRCh37; TADs are hg19; both are GRCh37-consistent.
- The Hallmark GMT is v7.0 from a public mirror; for submission, re-run step 07 with the official MSigDB release.
- Gene-list strings in a few tables (e.g. S10g, S16) may differ in order between runs; values do not.

## Extension with public data

`extension/` holds the analyses added after v1.0.0 (steps 19 to 67): a meta-analysis of eight cohorts that separates a
remodelling (composition) component from a metabolic-activity component of the MASLD liver transcriptome, its replication
in proteomes, H3K27ac and DNA methylation, paired biopsies, reversibility after intervention, stage-resolved trajectories,
an independent measurement of composition with single-nucleus data, curated drugs and repositioning candidates, and the
figures of the manuscript. It has its own `README.md` (step by step, with the external reviews), environment and run
script. Table and file names keep "composition"; the figures say "remodelling". Numbers to quote are in
`extension/results/primary`.
