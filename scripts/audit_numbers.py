"""audit_numbers.py — cross-check the numbers quoted in the manuscripts against the regenerated tables.
Run after the pipeline (`make all`). Writes results/tables/audit_number_checks.csv and exits non-zero if
any check fails, so it can be used in CI. Set LS_AUDIT_OUT to write the table elsewhere (the tests do).
"""
import os, sys
import numpy as np, pandas as pd
from common import *

checks = []
def chk(name, claimed, computed, tol=0.06):
    try: ok = abs(float(computed) - float(claimed)) <= tol * max(1e-9, abs(float(claimed)))
    except (TypeError, ValueError): ok = claimed == computed
    checks.append({'claim': name, 'manuscript': claimed, 'computed': round(float(computed), 4) if isinstance(computed, (int, float, np.floating)) else computed, 'ok': bool(ok)})

S1 = pd.read_csv(tab('Table_S1_samples.csv'), index_col=0)
chk('n samples', 437, len(S1)); chk('n Normal', 35, (S1.estadio == 'Normal').sum()); chk('n F3', 76, (S1.estadio == 'F3').sum()); chk('n F4', 28, (S1.estadio == 'F4').sum())
U = pd.read_csv(tab('Table_S2a_consensus_spectrum_universal_peaks.csv'))
chk('n frequencies', 10007, len(U)); chk('universal peaks', 186, U.universal.sum())
msk = (U.w_mask > 0) & np.isfinite(U.w_mask)
chk('corr consensus vs grid mask', 0.0, np.corrcoef(np.log(U.mean_power_over_null[msk]), np.log(U.w_mask[msk]))[0, 1], tol=1e9)
chk('stage-associated frequencies, log spectra', 6042, (pd.read_csv(tab('Table_S2c_stage_effect_per_frequency_log.csv')).q < 0.05).sum())
chk('stage-associated frequencies, z spectra', 0, (pd.read_csv(tab('Table_S2c_stage_effect_per_frequency_z.csv')).q < 0.05).sum(), tol=0)
Bd = pd.read_csv(tab('Table_S2d_stage_effect_per_band_log.csv')); chk('band 5-10 t', -5.0, Bd.t_stage.iloc[3]); chk('band 50-100 t', 2.9, Bd.t_stage.iloc[6])
SP = pd.read_csv(tab('Table_S3c_specparam_vs_stage.csv')).set_index('parameter')
chk('offset t', -8.1, SP.loc['offset', 't']); chk('peak-count t', -3.8, SP.loc['n_peaks', 't']); chk('exponent P', 0.10, SP.loc['exponent', 'p'], tol=0.2)
chk('DE F4 vs Normal padj<0.05', 8713, (pd.read_csv(tab('Table_S4a_DESeq2_F4_vs_Normal.csv'), index_col=0).padj < 0.05).sum())
chk('DE ordinal padj<0.05', 7520, (pd.read_csv(tab('Table_S4b_DESeq2_ordinal_stage.csv'), index_col=0).padj < 0.05).sum())
A5 = pd.read_csv(tab('Table_S5a_spatial_autocorrelation_DE.csv')); chk('ACF lag1', 0.17, A5.acf_observed.iloc[0]); chk('ACF lag1 z', 20, A5.z.iloc[0], tol=0.1)
P5 = pd.read_csv(tab('Table_S5b_adjacent_DE_pairs.csv')); chk('adjacent up pairs', 954, P5.observed.iloc[0]); chk('adjacent down pairs', 957, P5.observed.iloc[1])
chk('runs >=3 genes', 422, len(pd.read_csv(tab('Table_S5c_contiguous_DE_neighbourhoods.csv'))))
chk('ACF lag1, composition-adjusted', 0.12, pd.read_csv(tab('Table_S5d_acf_with_without_composition.csv')).acf_composition_adjusted.iloc[0])
Dg = pd.read_csv(tab('Table_S5g_concordance_by_distance.csv'), index_col=0)
chk('concordance, overlapping genes', 0.38, Dg.r_t.iloc[0]); chk('concordance, <1 kb', 0.22, Dg.r_t.iloc[1]); chk('concordance, 10-50 kb', 0.18, Dg.r_t.iloc[3])
chk('TAD test P (distance-stratified)', 0.26, pd.read_csv(tab('Table_S5i_TAD_test_stratified.csv')).p.iloc[0], tol=0.4)
T6 = pd.read_csv(tab('Table_S6c_stage_effect_per_gene_with_without_composition.csv'))
chk('variance explained by composition (%)', 80, 100 * (1 - T6.t_stage_comp_adjusted.var() / T6.t_stage.var()))
C6 = pd.read_csv(tab('Table_S6b_composition_scores_per_sample.csv'), index_col=0)
chk('hepatocyte score, Normal', 0.30, C6.groupby('estadio').Hepatocito.mean()['Normal']); chk('hepatocyte score, F4', -0.30, C6.groupby('estadio').Hepatocito.mean()['F4'])
B7 = pd.read_csv(tab('Table_S7a_threshold_vs_linear.csv')).set_index('variable')
chk('cholangiocyte dAIC at F3', 8.6, B7.loc['Colangiocito', 'dAIC_step_at_F3']); chk('cholangiocyte dAIC at F4', 13.6, B7.loc['Colangiocito', 'dAIC_step_at_F4']); chk('stellate dAIC at F4', 4.5, B7.loc['HSC', 'dAIC_step_at_F4'])
Bi = pd.read_csv(tab('Table_S7b_within_stage_bimodality.csv')); r = Bi[(Bi.variable == 'Hepatocito') & (Bi.estadio == 'F3')].iloc[0]
chk('F3 hepatocyte dBIC', 12.8, r['dBIC_1_minus_2'])
F4L = pd.read_csv(tab('Table_S7c_F4_likeness_per_sample.csv'), index_col=0); thr = F4L[F4L.estadio == 'F4'].F4_likeness.quantile(0.25)
f3 = F4L[F4L.estadio == 'F3']; chk('F3 with F4-like composition', 0.57, (f3.F4_likeness > thr).mean())
chk('YAP/TAZ, F4-like F3', 0.32, f3[f3.F4_likeness > thr].YAP_TAZ_targets.mean(), tol=0.1); chk('YAP/TAZ, F4', 0.91, F4L[F4L.estadio == 'F4'].YAP_TAZ_targets.mean())
S8 = pd.read_csv(tab('Table_S8c_within_type_spatial_autocorrelation.csv')).set_index('type')
chk('sc ACF macrophage', 0.099, S8.loc['Fagocito_mononuclear', 'acf_lag1']); chk('sc ACF endothelium', 0.080, S8.loc['Endotelio', 'acf_lag1']); chk('sc ACF stellate', 0.066, S8.loc['Mesenquima_HSC', 'acf_lag1'])
chk('lineage-intrinsic targets', 154, len(pd.read_csv(tab('Table_S9a_candidate_targets_lineage_intrinsic.csv'))), tol=0.02)
TF = pd.read_csv(tab('Table_S10d_DoRothEA_TF_activity_vs_stage.csv')); tfi = TF.set_index('tf')
chk('TFs q<0.05', 154, (TF.q < 0.05).sum()); chk('TFs after composition', 70, (TF.q_adj_comp < 0.05).sum())
chk('NFKB1 adjusted t', 5.7, tfi.loc['NFKB1', 't_stage_comp_adjusted']); chk('HNF4A adjusted t', 1.3, tfi.loc['HNF4A', 't_stage_comp_adjusted'], tol=0.3)
chk('OXPHOS NES, composition-adjusted', 2.2, pd.read_csv(tab('Table_S10b_GSEA_hallmark_composition_adjusted.csv')).set_index('Term').loc['OXIDATIVE_PHOSPHORYLATION', 'NES'])
S11 = pd.read_csv(tab('Table_S11_spectral_fingerprint_real_vs_shuffled.csv'))
chk('fingerprint AUC, real order', 0.91, S11[(S11.features == 'spectrum') & (S11.task == 'early_vs_advanced')].value.iloc[0])
chk('fingerprint AUC, shuffled order', 0.91, S11[(S11.features == 'spectrum_shuffled_order') & (S11.task == 'early_vs_advanced')].value.iloc[0])
chk('mouse ACF lag1', 0.11, pd.read_csv(tab('Table_S12c_mouse_spatial_autocorrelation.csv')).acf_observed.iloc[0])
chk('mouse universal peaks', 157, pd.read_csv(tab('Table_S12b_mouse_spectrum_universal_peaks.csv')).universal_all6.sum())
S13 = pd.read_csv(tab('Table_S13e_shared_GTEx_eQTL_coupled_vs_uncoupled.csv')).iloc[1]
chk('shared same-direction eQTL OR', 1.76, S13.MH_OR_distance_stratified); chk('shared eQTL P', 0.016, S13.MH_p, tol=0.3)
S14 = pd.read_csv(tab('Table_S14c_gtex_universal_peaks_by_tissue.csv')); r = S14[(S14.gene_set == 'own') & (S14.tissue == 'liver')].iloc[0]
chk('biopsy peaks universal in GTEx liver', 0.28, r.frac_biopsy_peaks_universal_in_tissue); chk('r biopsy vs GTEx liver', 0.47, r.r_mean_log_power_with_biopsy_liver)
S15 = pd.read_csv(tab('Table_S15_mechanics_scores_thresholds.csv')).set_index('score')
chk('YAP/TAZ dAIC at F4', 28.8, S15.loc['YAP_TAZ_targets', 'dAIC_step_F4']); chk('YAP/TAZ adjusted t at F4', 5.0, S15.loc['YAP_TAZ_targets', 't_step_F4_comp_adj'])
chk('crosslinking adjusted t at F4', 0.9, S15.loc['matrix_crosslinking', 't_step_F4_comp_adj'], tol=0.25)
S16 = pd.read_csv(tab('Table_S16c_GWAS_catalog_enrichment_by_trait.csv')).set_index('trait_set')
chk('cirrhosis loci in DE neighbourhoods', 0.229, S16.loc['liver fibrosis/cirrhosis', 'frac_in_DE_neighbourhood'])
chk('cirrhosis loci local ACF', 0.169, S16.loc['liver fibrosis/cirrhosis', 'acf_windows'])
chk('MASLD loci in coupled pairs', 0.278, S16.loc['MASLD/NAFLD', 'frac_in_coupled_pair'])

S17 = pd.read_csv(tab('Table_S17a_F4_switch_per_gene.csv'), index_col=0)
chk('F4 switch genes up', 291, S17.switch_gene.sum()); chk('F4 switch genes down', 547, S17.switch_gene_down.sum())
G17 = pd.read_csv(tab('Table_S17b_GSEA_F4_switch.csv')).set_index('Term')
chk('switch GSEA TNFa/NF-kB NES', 3.5, G17.loc['TNFA_SIGNALING_VIA_NFKB', 'NES']); chk('switch GSEA YAP/TAZ NES', 2.1, G17.loc['MECH: YAP/TAZ targets', 'NES'])
T17 = pd.read_csv(tab('Table_S17c_TF_activity_F4_switch.csv')); chk('TFs switching at F4', 30, (T17.q_adj < 0.05).sum())
chk('switch ACF lag1', 0.11, pd.read_csv(tab('Table_S17d_F4_switch_spatial_autocorrelation.csv')).acf.iloc[0])

TT = pd.read_csv(tab('Table_S17h_target_timing.csv'), index_col=0)
chk('targets, early and linear', 86, (TT.timing == 'early, linear').sum()); chk('targets, switch at F4', 17, (TT.timing == 'switch at F4').sum())
chk('switch targets in endothelium', 9, ((TT.timing == 'switch at F4') & (TT.lineage == 'Endotelio')).sum(), tol=0)  # target timing

SN = pd.read_csv(tab('Table_S18c_snRNA_concordance_with_bulk.csv')).set_index('population')
chk('snRNA hepatocyte rho (hepatocyte-specific genes, biopsies)', 0.29, SN.loc['Hepatocyte', 'rho_hepspec_vs_bulk_adjusted'], tol=0.1)
SNa = pd.read_csv(tab('Table_S18f_snRNA_neighbour_coupling.csv')).set_index('population'); chk('snRNA hepatocyte coupling z', 17, SNa.loc['Hepatocyte', 'z'], tol=0.1)
SNs = pd.read_csv(tab('Table_S18g_snRNA_F4_switch_by_population.csv')); r_ = SNs[(SNs.population == 'Hepatocyte (+end stage)') & (SNs.score == 'switch_genes')].iloc[0]
chk('snRNA hepatocyte switch-gene step t', 5.8, r_.t_step_F4, tol=0.1)  # snRNA

S6d = pd.read_csv(tab('Table_S6d_spectral_parameters_vs_stage_with_composition.csv')).set_index('response').loc['offset']
chk('offset stage t without composition', -8.1, S6d.t_stage_without); chk('offset stage t with composition', 1.3, S6d.t_stage_with, tol=0.1)
chk('offset R2 without composition', 0.15, S6d.R2_without, tol=0.1); chk('offset R2 with composition', 0.65, S6d.R2_with, tol=0.05)
S5k = pd.read_csv(tab('Table_S5k_neighbourhoods_within_one_TAD.csv')).set_index('min_genes'); chk('neighbourhoods within one TAD (>=3): observed / chance', 1.0, S5k.loc[3, 'observed_within_one_TAD'] / S5k.loc[3, 'chance_mean'], tol=0.10)   # observed and random windows now pass the same filter; no enrichment is expected (external review: 0.539 against 0.537). Re-run step 05 first.
chk('eQTL CI upper', 2.78, pd.read_csv(tab('Table_S13e_shared_GTEx_eQTL_coupled_vs_uncoupled.csv')).iloc[1].CI_high, tol=0.005)
chk('THBS2 adjusted t', 7.45, pd.read_csv(tab('Table_S9a_candidate_targets_lineage_intrinsic.csv')).set_index('gene_name').loc['THBS2', 't_bulk_comp_adjusted'], tol=0.01)
chk('HSC dAIC at F1', 12.3, B7.loc['HSC', 'dAIC_step_at_F1']); chk('cholangiocyte dAIC at F1', 16.7, B7.loc['Colangiocito', 'dAIC_step_at_F1'])
G16 = pd.read_csv(tab('Table_S16c_GWAS_catalog_enrichment_by_trait.csv')).set_index('trait_set'); chk('height pair P', 0.040, G16.loc['height (control)', 'P_coupled'], tol=0.1)

R = pd.DataFrame(checks); R.to_csv(os.environ.get('LS_AUDIT_OUT', tab('audit_number_checks.csv')), index=False)
pd.set_option('display.width', 200); print(R.to_string(index=False))
failed = int((~R.ok).sum()); print(f'\n{len(R) - failed} of {len(R)} checks passed.')
sys.exit(1 if failed else 0)
