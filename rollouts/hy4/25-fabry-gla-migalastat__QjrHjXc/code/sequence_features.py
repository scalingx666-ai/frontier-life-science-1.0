import json, pathlib, re
import pandas as pd, numpy as np
from scipy.stats import hypergeom
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
base=pathlib.Path('/app/data'); out=pathlib.Path('/app/analysis/structure_results')
uni=json.load(open(base/'P06280.json'))
feat=pd.read_csv(out/'residue_structure_features.tsv',sep='\t')
first=set(pd.read_csv(out/'dgj_consensus_contacts.tsv',sep='\t').query('copies_4A>=3').pos.astype(int))
extended=set(pd.read_csv(out/'pocket_residues.tsv',sep='\t').pos.astype(int))
feat['first_shell']=feat.pos.isin(first); feat['extended_pocket']=feat.pos.isin(extended); feat['buried_RSA_lt_0p2']=feat.RSA<0.2
m=pd.read_csv(base/'clinvar_gla_missense.tsv',sep='\t')
plp=m[(m.category=='P/LP')&m.traits.str.contains('Fabry disease',case=False,na=False)&(m.ref_matches_uniprot==True)].copy(); plp['pos']=plp.pos.astype(int)
structural=plp[plp.pos.between(32,429)]; P=set(structural.pos)&set(feat.pos)
# only generic sequence/structure annotations, NOT disease-curated 'Natural variant' records
KEEP={'Signal','Chain','Active site','Binding site','Glycosylation','Disulfide bond','Beta strand','Helix','Turn','Domain','Region','Motif','Site'}
features=[('chain 32-429',set(range(32,430))),('signal peptide 1-31',set(range(1,32)))]
for f in uni['features']:
    if f['type'] not in KEEP: continue
    s=f['location']['start']['value']; e=f['location']['end']['value']; positions=set(range(s,e+1))
    label=f"{f['type']} {s}-{e}" + (f" ({f.get('description','')})" if f.get('description') else '')
    features.append((label,positions))
rows=[]
for label,posset in features:
    hit=plp[plp.pos.isin(posset)]; resolved=posset&set(feat.pos); hitpos=P&resolved
    rows.append(dict(feature=label,size=len(posset),P_LP_records=len(hit),unique_positions=hit.pos.nunique(),
        fraction_resolved_positions=len(hitpos)/max(1,len(resolved)),
        hypergeom_p_vs_resolved=hypergeom.sf(len(hitpos)-1,len(feat),len(resolved),len(P)) if resolved else np.nan))
sf=pd.DataFrame(rows); sf.to_csv(out/'uniprot_feature_overlap.tsv',sep='\t',index=False)
interesting=sf[sf.feature.str.contains('^chain|^signal|^Signal|^Chain|^Active|^Binding|^Glycosylation|^Disulfide|^Domain|^Beta strand 166|^Helix 205')]
print('Selected UniProt sequence/structure feature overlap:'); print(interesting.to_string(index=False))
hot=structural.groupby('pos').agg(n_records=('uid','size'),n_alt=('alt','nunique'),alts=('alt',lambda x:','.join(sorted(set(x))))).reset_index().nlargest(15,'n_alt')
hot=hot.merge(feat[['pos','aa','RSA','min_dist_DGJ','first_shell','buried_RSA_lt_0p2']],on='pos',how='left')
hot.to_csv(out/'plp_missense_hotspots.tsv',sep='\t',index=False)
print('\nTop P/LP missense hotspots:'); print(hot.to_string(index=False))
lof=pd.read_csv(base/'clinvar_gla_all.tsv',sep='\t'); lof=lof[(lof.category=='P/LP')&lof.traits.str.contains('Fabry disease',case=False,na=False)].copy()
trunc=lof[lof.molecular_consequences.fillna('').str.contains('frameshift variant|nonsense')].copy()
def cdna_pos(x):
    mm=re.search(r'c\.(\d+)',str(x)); return int(mm.group(1)) if mm else np.nan
trunc['cdna_pos']=trunc.cdna_change.apply(cdna_pos); trunc['codon']=np.ceil(trunc.cdna_pos/3)
print('\nP/LP truncating variants',len(trunc),'with cDNA coordinate',trunc.cdna_pos.notna().sum(),
      'upstream of codon 170',int((trunc.codon<170).sum()),'between 170 and 231',int(((trunc.codon>=170)&(trunc.codon<231)).sum()),
      'at/after codon 231',int((trunc.codon>=231).sum()))
# figure
fig,axs=plt.subplots(3,1,figsize=(14,7),sharex=True,gridspec_kw={'height_ratios':[2,1.2,1.2]})
counts=plp.groupby('pos').size().reindex(range(1,430),fill_value=0)
axs[0].bar(range(1,430),counts,width=1,color='#9b2c2c'); axs[0].set_ylabel('P/LP missense\nrecords / residue'); axs[0].set_title('Fabry P/LP ClinVar missense variants on GLA (UniProt P06280)')
axs[1].plot(feat.pos,feat.RSA,color='#2563eb',lw=.9); axs[1].set_ylabel('relative SASA'); axs[1].axhline(.2,ls='--',c='gray',lw=.7)
axs[2].plot(feat.pos,feat.min_dist_DGJ,color='#059669',lw=.9); axs[2].set_ylabel('min distance\nto DGJ (Å)'); axs[2].set_xlabel('UniProt residue (signal peptide 1-31; mature chain 32-429)')
for ax in axs:
    for p,c in [(170,'#dc2626'),(231,'#dc2626'),(203,'#7c3aed')]: ax.axvline(p,color=c,alpha=.35,lw=1)
    ax.set_xlim(1,429); ax.grid(alpha=.2)
axs[0].text(170,axs[0].get_ylim()[1]*.9,'D170/D231',color='#dc2626',fontsize=8)
axs[0].text(203,axs[0].get_ylim()[1]*.75,'binding 203-207',color='#7c3aed',fontsize=8)
plt.tight_layout(); plt.savefig(out/'gla_variant_structure_map.png',dpi=160)
print('figure',out/'gla_variant_structure_map.png')
