import json, re, pathlib, collections
import pandas as pd
base=pathlib.Path('/app/data')
rows=[]
for p in sorted((base/'clinvar_esummaries').glob('*.json')):
    j=json.loads(p.read_text())['result']
    for uid in j['uids']:
        d=j[uid]; g=d.get('germline_classification') or {}
        vs=(d.get('variation_set') or [{}])[0]
        loc=next((x for x in vs.get('variation_loc',[]) if x.get('assembly_name')=='GRCh38'),{})
        traits='; '.join(sorted({t.get('trait_name','') for t in g.get('trait_set',[])}))
        scv=(d.get('supporting_submissions') or {}).get('scv',[])
        rcv=(d.get('supporting_submissions') or {}).get('rcv',[])
        rows.append(dict(
            uid=uid, accession=d.get('accession'), title=d.get('title'), obj_type=d.get('obj_type'),
            significance=g.get('description'), review_status=g.get('review_status'),
            last_evaluated=g.get('last_evaluated'), traits=traits,
            gene_symbols=';'.join(sorted({x.get('symbol','') for x in d.get('genes',[])})),
            molecular_consequences=';'.join(d.get('molecular_consequence_list',[]) or []),
            protein_change=d.get('protein_change'), cdna_change=vs.get('cdna_change'),
            variant_type=vs.get('variant_type'), canonical_spdi=vs.get('canonical_spdi'),
            chr=loc.get('chr'), start=pd.to_numeric(loc.get('start'),errors='coerce'),
            stop=pd.to_numeric(loc.get('stop'),errors='coerce'), band=loc.get('band'),
            scv_count=len(scv), rcv_count=len(rcv), scvs=';'.join(scv), rcvs=';'.join(rcv)))
df=pd.DataFrame(rows).drop_duplicates('uid')
def category(x):
    x=x or ''
    if 'Conflicting classifications' in x or 'conflicting data' in x: return 'conflicting'
    if x in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'): return 'P/LP'
    if x in ('Benign','Likely benign','Benign/Likely benign','Benign/Likely benign; other'): return 'B/LB'
    if x=='Uncertain significance': return 'VUS'
    return 'other/none'
df['category']=df.significance.apply(category)
df.to_csv(base/'clinvar_gla_all.tsv',sep='\t',index=False)
print('records',len(df),'duplicates?',len(rows)-len(df))
print('\nsignificance all GLA ClinVar:'); print(df.significance.fillna('(none)').value_counts().to_string())
fab=df[df.traits.str.contains('Fabry disease',case=False,na=False)].copy()
print('\nFabry-trait records',len(fab),'gene symbols',fab.gene_symbols.value_counts().head().to_dict())
print('significance:'); print(fab.significance.fillna('(none)').value_counts().to_string())
PL=fab[fab.category=='P/LP'].copy()
print('\nP/LP Fabry',len(PL))
print('review status:'); print(PL.review_status.value_counts().to_string())
print('consequences:'); print(PL.molecular_consequences.value_counts().head(20).to_string())
print('variant type:'); print(PL.obj_type.value_counts().to_string())
print('chr',PL.chr.value_counts().to_dict(),'GRCh38 range',PL.start.min(),PL.stop.max())
print('SCV count distribution',PL.scv_count.describe().to_dict(),'>=2',sum(PL.scv_count>=2),'>=3',sum(PL.scv_count>=3))
# parse protein missense changes from title
AA3={'Ala':'A','Arg':'R','Asn':'N','Asp':'D','Cys':'C','Gln':'Q','Glu':'E','Gly':'G','His':'H','Ile':'I','Leu':'L','Lys':'K','Met':'M','Phe':'F','Pro':'P','Ser':'S','Thr':'T','Trp':'W','Tyr':'Y','Val':'V','Ter':'*'}
pat=re.compile(r'\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)')
def parse_hgvs(title):
    m=pat.search(title or '')
    if m and m.group(1) in AA3 and m.group(3) in AA3 and m.group(3)!='Ter':
        return pd.Series({'HGVS_p':m.group(0)[1:-1],'ref':AA3[m.group(1)],'pos':int(m.group(2)),'alt':AA3[m.group(3)]})
    return pd.Series({'HGVS_p':None,'ref':None,'pos':pd.NA,'alt':None})
parsed=df.join(df.title.apply(parse_hgvs))
parsed.to_csv(base/'clinvar_gla_parsed.tsv',sep='\t',index=False)
miss=parsed[parsed.HGVS_p.notna()].copy()
# verify against UniProt sequence
from Bio import SeqIO
seq=str(SeqIO.read(base/'P06280.fasta','fasta').seq) if (base/'P06280.fasta').exists() else None
if seq is None:
    import requests
    seq=''.join(requests.get('https://rest.uniprot.org/uniprotkb/P06280.fasta',timeout=30).text.splitlines()[1:])
    (base/'P06280.fasta').write_text('>P06280\n'+'\n'.join(seq[i:i+60] for i in range(0,len(seq),60))+'\n')
miss['uniprot_ref']=miss.pos.apply(lambda p: seq[int(p)-1] if pd.notna(p) and 1<=int(p)<=len(seq) else None)
miss['ref_matches_uniprot']=miss.ref==miss.uniprot_ref
miss.to_csv(base/'clinvar_gla_missense.tsv',sep='\t',index=False)
print('\nparsed simple missense HGVS',len(miss),'reference matches UniProt',miss.ref_matches_uniprot.sum(),'mismatches',(~miss.ref_matches_uniprot).sum())
print('missense category:'); print(miss.category.value_counts().to_string())
print('Fabry P/LP missense',len(miss[(miss.category=='P/LP') & miss.traits.str.contains('Fabry disease',case=False,na=False)]))
print('Fabry B/LB/VUS missense',miss[(miss.category.isin(['B/LB','VUS'])) & miss.traits.str.contains('Fabry disease',case=False,na=False)].category.value_counts().to_dict())
print('\nexamples P/LP missense:'); print(miss[(miss.category=='P/LP') & miss.traits.str.contains('Fabry disease',case=False,na=False)][['uid','title','HGVS_p','significance','review_status','scv_count']].head(10).to_string(index=False))
