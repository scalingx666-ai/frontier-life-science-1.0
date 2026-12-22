import base64, collections, gzip, re
import numpy as np
import pandas as pd
import scipy.stats as st
import statsmodels.stats.multitest as smt
import xml.etree.ElementTree as ET

MZID = '/app/data/raw/PXD043641/Fr1.mzIdentML'
MZML = '/app/data/raw/PXD043641/converted/Fr1_MS2_MS3.mzML.gz'
OUT = '/app/analysis/tables'
NSI = '{http://psidev.info/psi/pi/mzIdentML/1.1}'
NSM = '{http://psi.hupo.org/ms/mzml}'
CHANNELS = ['126', '127n', '127c', '128n', '128c', '129n', '129c', '130n', '130c', '131']
MASSES = np.array([126.12780, 127.12482, 127.13115, 128.12819, 128.13451,
                   129.13156, 129.13786, 130.13489, 130.14120, 131.13826])
TOL = 0.002
CONTROL, PIC, BARI, TYK2I = list(range(3)), list(range(3, 6)), list(range(6, 8)), list(range(8, 10))


def gene_from_accession(accession):
    if not accession or accession.startswith('##'):
        return None
    tail = accession.split('|')[-1]
    gene = re.split(r'_HUMAN|_MOUSE', tail)[0]
    return gene.upper() if gene and not gene.startswith('REV_') else None


dbseq, peptide_evidence, psms = {}, {}, []
sir_count = true_count = ambiguous_count = 0
for _, element in ET.iterparse(MZID, events=('end',)):
    if element.tag == NSI + 'DBSequence':
        dbseq[element.get('id')] = element.get('accession')
    elif element.tag == NSI + 'PeptideEvidence':
        peptide_evidence[element.get('id')] = (element.get('dBSequence_ref'), element.get('isDecoy') == 'true')
    elif element.tag == NSI + 'SpectrumIdentificationResult':
        sir_count += 1
        match = re.search(r'scan=(\d+)', element.get('spectrumID', ''))
        if match:
            scan = int(match.group(1))
            for item in element.findall(NSI + 'SpectrumIdentificationItem'):
                if item.get('passThreshold') == 'true' and item.get('rank') == '1':
                    true_count += 1
                    genes = set()
                    for ref in item.findall(NSI + 'PeptideEvidenceRef'):
                        evidence = peptide_evidence.get(ref.get('peptideEvidence_ref'))
                        if evidence and not evidence[1]:
                            gene = gene_from_accession(dbseq.get(evidence[0]))
                            if gene:
                                genes.add(gene)
                    if len(genes) == 1:
                        psms.append((scan, next(iter(genes))))
                    else:
                        ambiguous_count += 1
        element.clear()
psm = pd.DataFrame(psms, columns=['scan', 'gene']).drop_duplicates()
psm.to_csv(OUT + '/pride_fr1_psm_map.csv', index=False)
scan2gene = dict(zip(psm.scan, psm.gene))
print('mzIdentML SIR', sir_count, 'passThreshold rank1', true_count, 'ambiguous', ambiguous_count,
      'unambiguous PSM', len(psm), 'unique genes', psm.gene.nunique())

rows, ms3_count, linked_count, decoded_count, complete_count = [], 0, 0, 0, 0
for _, element in ET.iterparse(gzip.open(MZML, 'rb'), events=('end',)):
    if element.tag != NSM + 'spectrum':
        continue
    level = None
    for cvparam in element.findall(NSM + 'cvParam'):
        if cvparam.get('accession') == 'MS:1000511':
            level = cvparam.get('value')
            break
    if level == '3':
        ms3_count += 1
        refs = []
        for precursor in element.iter(NSM + 'precursor'):
            match = re.search(r'scan=(\d+)', precursor.get('spectrumRef', ''))
            if match:
                refs.append(int(match.group(1)))
        ms2_scan = collections.Counter(refs).most_common(1)[0][0] if refs else None
        gene = scan2gene.get(ms2_scan)
        if gene is not None:
            linked_count += 1
            arrays = {}
            for array in element.findall(NSM + 'binaryDataArrayList/' + NSM + 'binaryDataArray'):
                name = None
                for cvparam in array.findall(NSM + 'cvParam'):
                    if cvparam.get('name') in ('m/z array', 'intensity array'):
                        name = cvparam.get('name')
                binary = array.find(NSM + 'binary')
                if name and binary is not None and binary.text:
                    arrays[name] = np.frombuffer(base64.b64decode(binary.text), dtype='<f8')
            if 'm/z array' in arrays and 'intensity array' in arrays:
                decoded_count += 1
                mzs, intensities = arrays['m/z array'], arrays['intensity array']
                values = [np.max(intensities[np.abs(mzs - mass) < TOL]) if np.any(np.abs(mzs - mass) < TOL) else 0.0 for mass in MASSES]
                if min(values) > 0:
                    complete_count += 1
                    rows.append((ms2_scan, gene, *values))
    element.clear()
Q = pd.DataFrame(rows, columns=['scan', 'gene', *CHANNELS])
Q.to_csv(OUT + '/pride_fr1_psm_channels.csv', index=False)
print('MS3 spectra', ms3_count, 'linked to confident PSM', linked_count, 'decoded', decoded_count,
      'all 10 reporter ions', complete_count, 'unique genes', Q.gene.nunique() if len(Q) else 0)
if len(Q) == 0:
    raise SystemExit(0)

raw = Q[CHANNELS].to_numpy(float)
totals = raw.sum(axis=0)
factors = totals / totals.mean()
print('raw channel totals', dict(zip(CHANNELS, np.round(totals, 1))))
print('loading factors', dict(zip(CHANNELS, np.round(factors, 4))))
lograw = np.log2(raw / factors)
QL = Q.copy()
QL[CHANNELS] = lograw
gene_rows, counts = [], []
for gene, group in QL.groupby('gene'):
    counts.append(len(group))
    gene_rows.append([gene, *np.median(group[CHANNELS].to_numpy(float), axis=0)])
G = pd.DataFrame(gene_rows, columns=['gene', *CHANNELS]).set_index('gene')
G['n_psm'] = counts
G['mean_signal'] = G[CHANNELS].mean(axis=1)
G.to_csv(OUT + '/pride_fr1_gene_channels.csv')
print('gene matrix', G.shape, 'PSM count median', np.median(counts), 'max', max(counts),
      'genes >=2 PSM', sum(G.n_psm >= 2))

sig = pd.read_csv('/app/analysis/tables/tyk2_dependent_IFN_signature.csv').symbol.astype(str).str.upper()
ctrl = pd.read_csv('/app/analysis/tables/IFNL_preserved_shared_ISG_signature.csv').symbol.astype(str).str.upper()
sig_genes = sorted(set(sig) & set(G.index))
ctrl_genes = sorted(set(ctrl) & set(G.index))
print('TYK2-dependent 50-ISG uppercase homolog proteins found', len(sig_genes), sig_genes)
print('shared/IFNL-preserved 50-ISG uppercase homolog proteins found', len(ctrl_genes), ctrl_genes)

for name, positive, negative in [('induction_PIC_minus_control', PIC, CONTROL),
                                  ('TYK2_IN4_minus_PIC', TYK2I, PIC),
                                  ('baricitinib_minus_PIC', BARI, PIC),
                                  ('TYK2_IN4_minus_baricitinib', TYK2I, BARI)]:
    G[name] = G[CHANNELS].to_numpy(float)[:, positive].mean(axis=1) - G[CHANNELS].to_numpy(float)[:, negative].mean(axis=1)
G.to_csv(OUT + '/pride_fr1_gene_channels.csv')

rng = np.random.default_rng(1901)
decile = pd.Series(np.digitize(G.mean_signal, np.quantile(G.mean_signal, np.linspace(0, 1, 11)[1:-1])), index=G.index)
pools = [list(decile[decile == d].index) for d in decile[sig_genes]] if sig_genes else []
for name, direction in [('induction_PIC_minus_control', 'greater'),
                        ('TYK2_IN4_minus_PIC', 'less'),
                        ('baricitinib_minus_PIC', 'less'),
                        ('TYK2_IN4_minus_baricitinib', 'less')]:
    values = G[name]
    observed = values.loc[sig_genes].mean() if sig_genes else np.nan
    others = values.drop(index=sig_genes)
    u, p = st.mannwhitneyu(values.loc[sig_genes], others, alternative='two-sided') if sig_genes else (np.nan, np.nan)
    control_mean = values.loc[ctrl_genes].mean() if ctrl_genes else np.nan
    print('\nCONTRAST', name, 'median all genes', round(values.median(), 4),
          'mean all genes', round(values.mean(), 4), 'n ISG', len(sig_genes),
          'mean ISG', round(observed, 4), 'MannWhitney two-sided p', p,
          'mean control-ISG set', round(control_mean, 4))
    if sig_genes:
        print('ISG values', values.loc[sig_genes].sort_values().round(3).to_dict())
    if pools:
        null = np.array([values.loc[[rng.choice(pool) for pool in pools]].mean() for _ in range(2000)])
        if direction == 'greater':
            empirical = (null >= observed).mean()
        else:
            empirical = (null <= observed).mean()
        print('expression-matched random sets observed', round(observed, 4), 'one-sided empirical p', empirical,
              'null 5/95%', np.round(np.quantile(null, [0.05, 0.95]), 4))

for name, positive, negative in [('induction', PIC, CONTROL), ('TYK2_IN4', TYK2I, PIC), ('baricitinib', BARI, PIC)]:
    x = G[CHANNELS].to_numpy(float)
    t, p = st.ttest_ind(x[:, positive], x[:, negative], axis=1, equal_var=False)
    q = smt.multipletests(np.nan_to_num(p, nan=1), method='fdr_bh')[1]
    R = pd.DataFrame({'gene': G.index, 'delta': G[['induction_PIC_minus_control', 'TYK2_IN4_minus_PIC', 'baricitinib_minus_PIC']].iloc[:, ['induction', 'TYK2_IN4', 'baricitinib'].index(name)].to_numpy(), 'p': p, 'q': q})
    R.to_csv(OUT + '/pride_fr1_channel_ttest_' + name + '.csv', index=False)
    print('channel-level Welch', name, 'FDR<0.05', int((R.q < 0.05).sum()), 'among', len(R), 'genes')
