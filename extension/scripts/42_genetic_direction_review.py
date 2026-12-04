"""42 — Genetic direction of the candidate genes, reviewed gene by gene.

Replaces the unscripted genetic part of block 6. For every candidate gene (tier 2 of Table_E3 plus the known steatosis genes) the
Open Targets Platform gives (a) rare-variant burden evidence with its direction and (b) GWAS credible sets for ALT, MASLD and liver
fat with their colocalisations with expression and protein QTLs of the same gene. The sign of a colocalisation
(betaRatioSignAverage > 0) says that the allele that raises expression raises the trait.

The block-6 table read that sign directly. This script adds the checks that decide whether the sign can be read at all:
    coding or splice variant   the credible set holds a protein-altering or splice variant of the same gene (posterior >= 0.05, or
                               the lead variant itself): the trait effect can run through protein function, so the eQTL sign
                               does not give the direction of the gene's activity;
    liver                      whether any colocalisation is in liver or hepatocytes, and its sign;
    consistency                signs agree across tissues (>= 80 % of colocalisations) and between eQTL and pQTL;
    burden                     loss-of-function burden evidence, which gives the direction of the gene's activity directly;
    known genetics             for the genes with established functional genetics, the published direction (table KNOWN below);
                               a disagreement with the eQTL reading is reported, never overwritten.
The reading is a statement of direction for the trait of the credible set (ALT, MASLD or liver fat). A colocalisation supports
the hypothesis that expression mediates the association; it is not evidence that inhibiting or restoring the gene changes
fibrosis or any clinical outcome.
Verdict per gene and trait: 'supported' (liver colocalisation or burden evidence, consistent, no coding variant),
'suggestive' (consistent, no coding variant, no liver tissue), 'not interpretable' (coding or splice variant in the set),
'inconsistent' (signs disagree across tissues, QTL types or traits). Unanimous burden evidence decides the direction when present.

Usage: python 42_genetic_direction_review.py <Table_F4_genetic_direction_evidence.csv> <Table_F5_coloc_GWAS_QTL.csv>
              <credible_set_coding_variants.csv> <Table_D1_two_axes_meta_per_gene.csv> <outdir> [--fetch]
With --fetch the three input tables are downloaded again from the public Open Targets GraphQL endpoint (needs network) and written
to <outdir>; without it the stored tables are used (downloaded 2026-12-03 and 2026-12-04).
Output: Table_F6_direction_summary.csv (same content as block 6, recomputed), Table_F7_genetic_direction_review.csv
"""
import os, sys, json, time, urllib.request
import numpy as np, pandas as pd

F4, F5, CV, D1, OUT = sys.argv[1:6]; os.makedirs(OUT, exist_ok=True); FETCH = '--fetch' in sys.argv
API = 'https://api.platform.opentargets.org/api/v4/graphql'; DIS = {'ALT': 'OBA_2050062', 'MASLD': 'EFO_1001248', 'liver fat': 'EFO_0010821'}
PA = {'missense_variant', 'stop_gained', 'frameshift_variant', 'splice_donor_variant', 'splice_acceptor_variant', 'start_lost', 'stop_lost', 'inframe_deletion', 'inframe_insertion', 'splice_region_variant', 'splice_donor_5th_base_variant',
      'splice_donor_region_variant', 'protein_altering_variant'}
# Established functional genetics (effect of HIGHER gene activity on liver fat or injury). To be cited in the manuscript from the primary papers.
KNOWN = {'HSD17B13': ('raises', 'loss-of-function splice variant rs72613567:TA protects from chronic liver disease'), 'PNPLA3': ('not a dosage effect', 'I148M (rs738409) acts through the mutant protein accumulating on lipid droplets'),
         'TM6SF2': ('lowers', 'E167K (rs58542926) loss of function raises liver fat'), 'GCKR': ('lowers', 'P446L (rs1260326) loss of function raises liver fat'), 'MTARC1': ('raises', 'A165T (rs2642438) loss of function protects'),
         'GPAM': ('raises', 'I43V (rs2792751) associated with higher liver fat and ALT'), 'CIDEB': ('raises', 'rare loss-of-function variants protect from liver disease'), 'INHBE': ('raises', 'rare loss-of-function variants favour a healthier fat distribution'),
         'APOE': ('not a dosage effect', 'isoform effect'), 'MBOAT7': ('lowers', 'rs641738 lowers expression and raises risk'), 'PSD3': ('raises', 'L186T protects; knock-down lowers liver fat')}


def gql(q, v):
    for k in range(4):
        try:
            r = urllib.request.urlopen(urllib.request.Request(API, data=json.dumps({'query': q, 'variables': v}).encode(), headers={'Content-Type': 'application/json'}), timeout=60); time.sleep(0.5); return json.loads(r.read())
        except Exception as e:
            time.sleep(2 * (k + 1)); err = e
    raise RuntimeError(f'Open Targets: {err}')


def fetch(genes):
    q1 = '''query($d:String!,$g:[String!]!){ disease(efoId:$d){ evidences(ensemblIds:$g, datasourceIds:["gene_burden","gwas_credible_sets"], size:60){ rows{ datasourceId score beta oddsRatio directionOnTrait directionOnTarget statisticalMethod
      variantFunctionalConsequence{ label } target{ id approvedSymbol } credibleSet{ studyLocusId beta variant{ id } study{ traitFromSource } } } } } }'''
    rows = []
    for g in genes:
        for dn, d in DIS.items():
            for e in (((gql(q1, {'d': d, 'g': [g]}).get('data') or {}).get('disease') or {}).get('evidences') or {}).get('rows') or []:
                cs = e.get('credibleSet') or {}; rows.append({'gene_id': g, 'symbol': e['target']['approvedSymbol'], 'trait_group': dn, 'source': e['datasourceId'], 'score': e['score'], 'beta': e.get('beta') if e.get('beta') is not None else cs.get('beta'), 'OR': e.get('oddsRatio'),
                                                              'directionOnTrait': e.get('directionOnTrait'), 'directionOnTarget': e.get('directionOnTarget'), 'consequence': (e.get('variantFunctionalConsequence') or {}).get('label'), 'method': e.get('statisticalMethod'),
                                                              'trait': (cs.get('study') or {}).get('traitFromSource'), 'variant': (cs.get('variant') or {}).get('id'), 'studyLocusId': cs.get('studyLocusId')})
    E = pd.DataFrame(rows); cs = E[(E.source == 'gwas_credible_sets') & E.studyLocusId.notna()].sort_values('score', ascending=False).drop_duplicates(['gene_id', 'studyLocusId']); top = cs.groupby('gene_id').head(4)
    q2 = '''query($id:String!){ credibleSet(studyLocusId:$id){ variant{ id rsIds mostSevereConsequence{ label } } study{ id }
      colocalisation(studyTypes:[eqtl,pqtl], page:{index:0,size:300}){ rows{ h4 clpp betaRatioSignAverage rightStudyType otherStudyLocus{ study{ projectId target{ id approvedSymbol } biosample{ biosampleName } } } } }
      locus(page:{index:0,size:50}){ rows{ posteriorProbability variant{ id rsIds transcriptConsequences{ target{ id approvedSymbol } aminoAcidChange variantConsequences{ label } } } } } } }'''
    K, V = [], []
    for r in top.itertuples():
        c = (gql(q2, {'id': r.studyLocusId}).get('data') or {}).get('credibleSet')
        if not c: continue
        lead = c['variant'] or {}; base = {'studyLocusId': r.studyLocusId, 'study': c['study']['id'], 'lead_variant': lead.get('id'), 'lead_rsid': ';'.join(lead.get('rsIds') or []), 'lead_consequence': (lead.get('mostSevereConsequence') or {}).get('label')}
        for x in (c.get('colocalisation') or {}).get('rows') or []:
            st = (x.get('otherStudyLocus') or {}).get('study') or {}; tg = st.get('target') or {}
            K.append({'gene_id': r.gene_id, 'symbol': r.symbol, 'trait_group': r.trait_group, 'trait': r.trait, 'gwas_beta': r.beta, 'variant': r.variant, 'studyLocusId': r.studyLocusId, 'qtl_gene': tg.get('id'), 'qtl_symbol': tg.get('approvedSymbol'), 'qtl_type': x.get('rightStudyType'),
                      'tissue': (st.get('biosample') or {}).get('biosampleName'), 'project': st.get('projectId'), 'h4': x.get('h4'), 'clpp': x.get('clpp'), 'betaRatioSign': x.get('betaRatioSignAverage')})
        for x in (c.get('locus') or {}).get('rows') or []:
            v = x['variant'] or {}
            for tc in v.get('transcriptConsequences') or []:
                labs = {y['label'] for y in tc.get('variantConsequences') or []} & PA
                if labs: V.append({**base, 'variant': v.get('id'), 'rsid': ';'.join(v.get('rsIds') or []), 'posterior_probability': x.get('posteriorProbability'), 'gene_id': tc['target']['id'], 'symbol': tc['target']['approvedSymbol'], 'consequence': ';'.join(sorted(labs)), 'amino_acid_change': tc.get('aminoAcidChange')})
        V.append({**base, 'variant': None})
    K = pd.DataFrame(K); K['own'] = K.gene_id == K.qtl_gene; return E, K, pd.DataFrame(V)


if FETCH:
    genes = sorted(pd.read_csv(F4).gene_id.unique()); E, K, V = fetch(genes); E.to_csv(f'{OUT}/Table_F4_genetic_direction_evidence.csv', index=False); K.to_csv(f'{OUT}/Table_F5_coloc_GWAS_QTL.csv', index=False); V.to_csv(f'{OUT}/credible_set_coding_variants.csv', index=False)
else:
    E, K, V = pd.read_csv(F4), pd.read_csv(F5), pd.read_csv(CV)
G = pd.read_csv(D1, index_col=0).drop_duplicates('gene_name').set_index('gene_name'); print('genes queried', E.gene_id.nunique(), '| evidence rows', len(E), '| colocalisation rows', len(K), flush=True)

# ---------- colocalisations of the gene's own QTL ----------
O = K[K.own & ((K.h4.fillna(0) >= 0.8) | (K.clpp.fillna(0) >= 0.01))].copy(); O['liver'] = O.tissue.fillna('').str.contains('liver|hepat', case=False)


def summ(d):
    l = d[d.liver]; return pd.Series({'coloc': len(d), 'tissues': d.tissue.nunique(), 'pos': int((d.betaRatioSign > 0).sum()), 'neg': int((d.betaRatioSign < 0).sum()), 'liver coloc': len(l), 'liver pos': int((l.betaRatioSign > 0).sum()), 'liver neg': int((l.betaRatioSign < 0).sum())})


S = pd.DataFrame([{'symbol': k[0], 'trait_group': k[1], 'qtl_type': k[2], **summ(d)} for k, d in O.groupby(['symbol', 'trait_group', 'qtl_type'])])
S['A_nas_z'] = G.A_nas_z.reindex(S.symbol).values.round(1); S['A_fib_z'] = G.A_fib_z.reindex(S.symbol).values.round(1); S['higher expression -> trait'] = np.where(S.pos > 2 * S.neg, 'raises', np.where(S.neg > 2 * S.pos, 'lowers', 'mixed'))
S['expression in disease'] = np.where(S.A_nas_z.abs() >= S.A_fib_z.abs(), np.where(S.A_nas_z > 0, 'up (activity)', 'down (activity)'), np.where(S.A_fib_z > 0, 'up (fibrosis)', 'down (fibrosis)'))


def reading(h, e):
    # A shared variant supports the hypothesis that expression mediates the association with the trait (ALT, MASLD or liver fat).
    # It does not show that changing the gene changes fibrosis; the labels describe direction only.
    if h == 'raises': return 'concordant: up in disease, and higher expression goes with a higher trait' if 'up' in e else 'discordant: down in disease, but higher expression goes with a higher trait'
    if h == 'lowers': return 'discordant: up in disease, but higher expression goes with a lower trait' if 'up' in e else 'concordant: down in disease, and higher expression goes with a lower trait'
    return 'unclear'


S['reading'] = [reading(h, e) for h, e in zip(S['higher expression -> trait'], S['expression in disease'])]; S.to_csv(f'{OUT}/Table_F6_direction_summary.csv', index=False)

# ---------- review ----------
cod = V[V.variant.notna()].copy(); rows = []
for (sym, trait), d in O.groupby(['symbol', 'trait_group']):
    gid = d.gene_id.iloc[0]; sets = d.studyLocusId.unique(); own = cod[cod.studyLocusId.isin(sets) & (cod.gene_id == gid)]; strong = own[(own.posterior_probability >= 0.05) | (own.variant == own.lead_variant)]
    e, p = d[d.qtl_type == 'eqtl'], d[d.qtl_type == 'pqtl']; n = len(d); pos, neg = int((d.betaRatioSign > 0).sum()), int((d.betaRatioSign < 0).sum()); maj = max(pos, neg) / max(pos + neg, 1); sign = 'raises' if pos > neg else 'lowers' if neg > pos else 'mixed'
    es = np.sign(e.betaRatioSign).sum() if len(e) else 0; ps = np.sign(p.betaRatioSign).sum() if len(p) else 0; conflict = len(e) > 0 and len(p) > 0 and es * ps < 0; l = d[d.liver]; lsign = 'raises' if (l.betaRatioSign > 0).sum() > (l.betaRatioSign < 0).sum() else 'lowers' if len(l) and (l.betaRatioSign < 0).sum() > (l.betaRatioSign > 0).sum() else ''
    b = E[(E.symbol == sym) & (E.source == 'gene_burden') & E.directionOnTrait.notna()]; burden = ''
    if len(b): burden = 'raises' if ((b.directionOnTarget == 'LoF') & (b.directionOnTrait == 'protect')).all() else 'lowers' if ((b.directionOnTarget == 'LoF') & (b.directionOnTrait == 'risk')).all() else 'mixed'
    consistent = maj >= 0.8 and not conflict and (not lsign or lsign == sign)
    if len(strong): verdict = 'not interpretable'
    elif burden in ('raises', 'lowers'): verdict, sign = 'supported', burden          # loss-of-function burden gives the direction of the gene's activity directly
    elif pos + neg == 0 or not consistent: verdict = 'inconsistent'
    elif len(l): verdict = 'supported'
    else: verdict = 'suggestive'
    z = G.loc[sym]; expr = ('up' if z.A_nas_z > 0 else 'down') + ' (activity)' if abs(z.A_nas_z) >= abs(z.A_fib_z) else ('up' if z.A_fib_z > 0 else 'down') + ' (fibrosis)'; kn = KNOWN.get(sym)
    rows.append({'gene': sym, 'trait': trait, 'expression in disease': expr, 'activity z': round(z.A_nas_z, 1), 'fibrosis z (adjusted)': round(z.A_fib_z, 1), 'colocalisations (own QTL)': n, 'tissues': d.tissue.nunique(), 'higher expression raises / lowers the trait (n)': f'{pos} / {neg}',
                 'eQTL sign': '' if not len(e) else 'raises' if es > 0 else 'lowers' if es < 0 else 'mixed', 'pQTL sign': '' if not len(p) else 'raises' if ps > 0 else 'lowers' if ps < 0 else 'mixed', 'liver colocalisations': len(l), 'liver sign': lsign,
                 'coding or splice variant of the gene in the credible set': '; '.join(f"{r.rsid} {r.consequence}{' ' + r.amino_acid_change if isinstance(r.amino_acid_change, str) else ''} (largest PP {r.posterior_probability:.2f})" for r in strong.sort_values('posterior_probability', ascending=False).drop_duplicates('rsid').itertuples()),
                 'burden: higher activity': burden, 'verdict': verdict, 'direction if readable': sign if verdict in ('supported', 'suggestive') else '', 'reading': reading(sign, expr) if verdict in ('supported', 'suggestive') else '',
                 'known genetics: higher activity': kn[0] if kn else '', 'known genetics: basis': kn[1] if kn else '', 'agrees with known genetics': '' if not kn or kn[0] not in ('raises', 'lowers') or sign == 'mixed' else ('yes' if sign == kn[0] else 'NO') + (' (set aside by the coding-variant rule)' if verdict == 'not interpretable' else '')})
# genes with burden evidence but no colocalisation of their own QTL
for sym, b in E[(E.source == 'gene_burden') & E.directionOnTrait.notna()].groupby('symbol'):
    if sym not in {r['gene'] for r in rows} and sym in G.index:
        z = G.loc[sym]; d_ = 'raises' if ((b.directionOnTarget == 'LoF') & (b.directionOnTrait == 'protect')).all() else 'lowers' if ((b.directionOnTarget == 'LoF') & (b.directionOnTrait == 'risk')).all() else 'mixed'
        expr = ('up' if z.A_nas_z > 0 else 'down') + ' (activity)' if abs(z.A_nas_z) >= abs(z.A_fib_z) else ('up' if z.A_fib_z > 0 else 'down') + ' (fibrosis)'; kn = KNOWN.get(sym)
        rows.append({'gene': sym, 'trait': b.trait_group.iloc[0], 'expression in disease': expr, 'activity z': round(z.A_nas_z, 1), 'fibrosis z (adjusted)': round(z.A_fib_z, 1), 'colocalisations (own QTL)': 0, 'burden: higher activity': d_, 'verdict': 'supported' if d_ != 'mixed' else 'inconsistent',
                     'direction if readable': d_ if d_ != 'mixed' else '', 'reading': reading(d_, expr) if d_ != 'mixed' else '', 'known genetics: higher activity': kn[0] if kn else '', 'known genetics: basis': kn[1] if kn else '', 'agrees with known genetics': '' if not kn or kn[0] not in ('raises', 'lowers') else 'yes' if d_ == kn[0] else 'NO'})
F7 = pd.DataFrame(rows).fillna('')
for g_, d in F7[F7['direction if readable'] != ''].groupby('gene'):           # a gene whose readable direction differs between traits is not readable
    if d['direction if readable'].nunique() > 1: F7.loc[d.index, ['verdict', 'direction if readable', 'reading']] = ['inconsistent (between traits)', '', '']
F7 = F7.sort_values(['verdict', 'gene', 'trait']); F7.to_csv(f'{OUT}/Table_F7_genetic_direction_review.csv', index=False)
pd.set_option('display.width', 280, 'display.max_rows', 200, 'display.max_colwidth', 70)
print(F7[['gene', 'trait', 'expression in disease', 'higher expression raises / lowers the trait (n)', 'liver sign', 'burden: higher activity', 'coding or splice variant of the gene in the credible set', 'verdict', 'reading', 'agrees with known genetics']].to_string(index=False))
print('\nverdicts (gene-trait rows):', F7.verdict.value_counts().to_dict()); print('genes per verdict:', F7.groupby('verdict').gene.unique().apply(lambda x: ', '.join(sorted(x))).to_dict())
print('readings among supported or suggestive:', F7[F7.reading != ''].groupby('reading').gene.unique().apply(lambda x: ', '.join(sorted(x))).to_dict()); print('DONE')
