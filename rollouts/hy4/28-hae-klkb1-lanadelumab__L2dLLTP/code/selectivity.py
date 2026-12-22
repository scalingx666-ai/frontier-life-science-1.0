"""Epitope conservation across human trypsin-like serine proteases.

KLKB1 protease domain (UniProt 391-631) is aligned pairwise (BLOSUM62 global) to the
peptidase-S1 domains of the other proteases; identity at measured epitope positions is
compared to identity elsewhere. Structure-based replication for selected homologs.
Writes tables/epitope_conservation.tsv, tables/epitope_position_matrix.tsv,
        tables/structure_epitope_divergence.tsv
"""
import os,json,glob
import numpy as np,pandas as pd
from Bio import Align
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

D='/app/analysis/data'; T='/app/analysis/tables'
al=Align.PairwiseAligner(); al.mode='global'; al.substitution_matrix=Align.substitution_matrices.load('BLOSUM62')
al.open_gap_score=-11; al.extend_gap_score=-1
blosum=al.substitution_matrix

def domain_seq(g):
    d=json.load(open(f'{D}/uniprot/{g}.json')); s=d['sequence']['value']
    feats=[f for f in d['features'] if f['type']=='Domain' and 'Peptidase S1' in f.get('description','')]
    if feats:
        a=feats[0]['location']['start']['value']-1; b=feats[0]['location']['end']['value']
        return s[a:b],a+1,b,d['primaryAccession']
    return s,1,len(s),d['primaryAccession']

GENES=[g.split('/')[-1].split('.')[0] for g in glob.glob(D+'/uniprot/*.json')]
ref,a0,b0,acc=domain_seq('KLKB1')
print('KLKB1 domain',a0,b0,len(ref),acc)
# measured epitopes
sm=pd.read_csv(T+'/interface_summary.tsv',sep='\t')
sets=[set(x.split(',')) for x in sm.epitope]
core=sorted(set.intersection(*sets),key=lambda x:int(x[1:]))
union=sorted(set.union(*sets),key=lambda x:int(x[1:]))
corepos=[int(x[1:]) for x in core]
print('core epitope',len(core),core)
# mapping KLKB1 domain index -> UniProt number
num=lambda i:a0+i

rows=[]; matrix={}
for g in GENES:
    s,s0,e0,ac=domain_seq(g)
    A=al.align(ref,s)[0]
    map_={}  # ref index -> homolog index
    for (i,j),(k,l) in zip(*A.aligned):
        for t in range(j-i): map_[i+t]=k+t
    aligned=[i for i in map_]; ident=[map_[i] for i in aligned if ref[i]==s[map_[i]]]
    ep=[i for i in aligned if num(i) in corepos]
    ep_id=[i for i in ep if ref[i]==s[map_[i]]]
    nonep=[i for i in aligned if num(i) not in corepos]
    nonep_id=[i for i in nonep if ref[i]==s[map_[i]]]
    odd,p=fisher_exact([[len(ep_id),len(ep)-len(ep_id)],[len(nonep_id),len(nonep)-len(nonep_id)]],alternative='less')
    bl=sum(1 for i in ep if blosum[ref[i],s[map_[i]]]>0)
    rows.append(dict(gene=g,uniprot=ac,domain_start=s0,domain_end=e0,domain_len=len(s),
        n_aligned=len(aligned),overall_identity=len(ident)/len(aligned),
        epitope_positions_aligned=len(ep),epitope_identity=len(ep_id)/len(ep) if ep else np.nan,
        epitope_blosum_positive=bl/len(ep) if ep else np.nan,
        nonepitope_identity=len(nonep_id)/len(nonep) if nonep else np.nan,
        odds_epitope_vs_nonepitope=odd,p_depletion=p))
    matrix[g]={num(i):(ref[i],s[map_[i]]) for i in ep}
df=pd.DataFrame(rows); df['q_bh']=multipletests(df.p_depletion.fillna(1),method='fdr_bh')[1]
df=df.sort_values('overall_identity',ascending=False)
df.to_csv(T+'/epitope_conservation.tsv',sep='\t',index=False)
print(df[['gene','uniprot','domain_len','n_aligned','overall_identity','epitope_identity','epitope_blosum_positive','odds_epitope_vs_nonepitope','p_depletion','q_bh']].to_string(index=False,float_format=lambda x:f'{x:.3f}'))
pd.DataFrame([dict(gene=g,KLKB1_position=p,KLKB1_aa=v[0],homolog_aa=v[1],identical=v[0]==v[1]) for g,m in matrix.items() for p,v in m.items()]).to_csv(T+'/epitope_position_matrix.tsv',sep='\t',index=False)
