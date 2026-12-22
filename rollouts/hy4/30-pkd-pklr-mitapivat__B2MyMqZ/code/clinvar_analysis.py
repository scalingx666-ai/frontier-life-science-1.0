"""Own statistical analysis of raw ClinVar esummary records."""
import json, re, collections
from scipy.stats import fisher_exact
D='/app/data'
load=lambda n: json.load(open(f'{D}/clinvar_{n}.json'))
meta=json.load(open(f'{D}/clinvar_meta.json'))
pklr=load('PKLR_gene'); pkm=load('PKM_gene')
def traits(rec):
    return [t.get('trait_name','') for t in rec.get('germline_classification',{}).get('trait_set',[])]
def desc(rec): return rec.get('germline_classification',{}).get('description','')
def review(rec): return rec.get('germline_classification',{}).get('review_status','')
def genes(rec): return [g.get('symbol','') for g in rec.get('genes',[])]
def consequences(rec): return rec.get('molecular_consequence_list',[]) or []

print('== PKLR records ==')
print('total', len(pklr))
print('classification', collections.Counter(desc(r) for r in pklr.values()))
print('review status', collections.Counter(review(r) for r in pklr.values()))
print('traits', collections.Counter(t for r in pklr.values() for t in traits(r)).most_common(12))

trait_sets={n:load(n) for n in ['trait_deficiency','trait_redcell','trait_hyperactivity']}
for n,recs in trait_sets.items():
    print('\n==',n,'==',len(recs))
    print('genes',collections.Counter(g for r in recs.values() for g in set(genes(r))).most_common(10))
    print('classification',collections.Counter(desc(r) for r in recs.values()))
    print('review',collections.Counter(review(r) for r in recs.values()))
    print('trait names',collections.Counter(t for r in recs.values() for t in traits(r)).most_common(6))
    print('consequences',collections.Counter(c for r in recs.values() for c in consequences(r)).most_common(8))

union=set(trait_sets['trait_deficiency'])|set(trait_sets['trait_redcell'])
# intersection of PKLR gene records and disease trait records
inter=set(pklr)&union
print('\n== enrichment ==')
N=int(meta['all_clinvar']['count'])
G=len(pklr); T=len(union); I=len(inter)
print('total ClinVar VCV',N,'PKLR gene',G,'trait records',T,'intersection',I)
print('2x2 [[PKLR&trait, PKLR&nontrait],[nonPKLR&trait,nonPKLR&nontrait]]',[[I,G-I],[T-I,N-G-T+I]])
odds,p=fisher_exact([[I,G-I],[T-I,N-G-T+I]])
print('Fisher OR %.3f p %.3g'%(odds,p))
print('fraction of trait records in PKLR %.4f; fraction of PKLR records with trait %.4f'%(I/T,I/G))
print('P/LP among intersection', collections.Counter(desc(pklr[u]) for u in inter))
print('review among intersection', collections.Counter(review(pklr[u]) for u in inter))
print('consequences among P/LP intersection',collections.Counter(c for u in inter if desc(pklr[u]) in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic') for c in consequences(pklr[u])).most_common(10))

# negative control: PKM gene records with same trait
inter_pkm=set(pkm)&union
print('\nPKM gene records',len(pkm),'with PK-deficiency trait',len(inter_pkm))
odds2,p2=fisher_exact([[len(inter_pkm),len(pkm)-len(inter_pkm)],[T-len(inter_pkm),N-len(pkm)-T+len(inter_pkm)]])
print('PKM Fisher OR %.3f p %.3g'%(odds2,p2))

# hyperactivity contrast
hyp=trait_sets['trait_hyperactivity']
print('\nhyperactivity records in PKLR',len(set(pklr)&set(hyp)),'of',len(hyp))
print('hyperactivity genes',collections.Counter(g for r in hyp.values() for g in set(genes(r))).most_common(6))
print('hyperactivity classifications',collections.Counter(desc(r) for r in hyp.values()))
print('hyperactivity protein changes',[r.get('protein_change') for r in hyp.values()][:20])

# allele-frequency sets and coordinates for PKLR P/LP deficiency variants
plp=[pklr[u] for u in inter if desc(pklr[u]) in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic')]
print('\n== P/LP deficiency variants ==',len(plp))
freqs=[]
for r in plp:
    for vs in r['variation_set']:
        for af in vs.get('allele_freq_set',[]) or []: freqs.append((r['uid'],af))
print('allele_freq_set entries',len(freqs))
for f in freqs[:10]: print(f)
# coordinates
coords=[]
for r in plp:
    for vs in r['variation_set']:
        for loc in vs.get('variation_loc',[]):
            if loc.get('assembly_name')=='GRCh38' and loc.get('status')=='current':
                coords.append((int(loc['start']),int(loc['stop']),r['uid']))
print('GRCh38 coordinate span',min(c[0] for c in coords),max(c[1] for c in coords),'n',len(coords))
# parse protein changes
pat=re.compile(r'([A-Z])(\d+)([A-Z*])')
changes=[]
for r in plp:
    m=pat.search(r.get('protein_change',''))
    if m: changes.append((r['uid'],m.group(1),int(m.group(2)),m.group(3),r['protein_change']))
print('P/LP with parseable missense protein change',len(changes),'of',len(plp))
print('examples',changes[:10])
seq=json.load(open(D+'/P30613.json'))['sequence']['value']
ok=sum(1 for c in changes if 1<=c[2]<=len(seq) and seq[c[2]-1]==c[1])
print('reference-residue check against P30613 (first of paired isoform changes):',ok,'of',len(changes))
print('unique canonical residues',sorted({c[2] for c in changes}))
json.dump({'PKLR_total':G,'trait_total':T,'intersection':I,'all':N,'OR':odds,'p':p,
           'plp':len(plp),'missense':changes},open(f'{D}/clinvar_stats.json','w'),indent=1)
