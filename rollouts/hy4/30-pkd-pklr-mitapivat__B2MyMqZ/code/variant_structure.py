"""Own analyses of PKLR missense variants: conservation, structure, population frequency."""
import json, re, collections, numpy as np
from scipy.stats import mannwhitneyu
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices
from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley
from struct_utils import REF, structure_context

D='/app/data'
pklr=json.load(open(f'{D}/clinvar_PKLR_gene.json'))
trait=set(json.load(open(f'{D}/clinvar_trait_deficiency.json'))) | set(json.load(open(f'{D}/clinvar_trait_redcell.json')))
gnomad=json.load(open(f'{D}/gnomad_pklr.json'))
by_vcf=collections.defaultdict(list)
for g in gnomad: by_vcf[(g['pos'],g['ref'],g['alt'])].append(g)

def desc(r): return r.get('germline_classification',{}).get('description','')
def traits(r): return {t.get('trait_name','') for t in r.get('germline_classification',{}).get('trait_set',[])}
def spdi(r):
    s=r['variation_set'][0].get('canonical_spdi','')
    m=re.match(r'NC_000001\.11:(\d+):([ACGT]+):([ACGT]+)$',s)
    return (int(m.group(1))+1,m.group(2),m.group(3)) if m else None

# --- parse one-letter protein changes into canonical P30613 residue numbers ---
pat=re.compile(r'^([A-Z])(\d+)([A-Z*]|fs|del)$')
def parse_changes(r):
    out=[]
    for part in [x.strip() for x in (r.get('protein_change') or '').split(',')]:
        m=pat.match(part)
        if not m: continue
        aa,pos,alt=m.group(1),int(m.group(2)),m.group(3)
        if 1<=pos<=len(REF) and REF[pos-1]==aa and len(alt)==1 and alt in 'ACDEFGHIKLMNPQRSTVWY*':
            out.append((pos,aa,alt))
    return out

sets=collections.defaultdict(dict)
for uid,r in pklr.items():
    cls=desc(r); tr=traits(r)
    if cls in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic') and 'Deficiency of pyruvate kinase' in tr: group='PLP_deficiency'
    elif cls in ('Benign','Likely benign','Benign/Likely benign'): group='benign'
    elif cls=='Uncertain significance': group='VUS'
    else: continue
    ch=parse_changes(r)
    if not ch: continue
    pos,aa,alt=ch[0]
    if alt=='*': continue
    sets[group][uid]={'pos':pos,'ref':aa,'alt':alt,'protein_change':r['protein_change'],
                      'spdi':spdi(r),'review':r['germline_classification']['review_status'],
                      'title':r['title']}
    v=by_vcf.get(sets[group][uid]['spdi'])
    if v:
        g=min(v,key=lambda x:x['AF'])
        sets[group][uid]['gnomad']={'AF':g['AF'],'AC':g['AC'],'AN':g['AN'],'nhomalt':g['nhomalt'],'filter':g['filter']}
print('variant sets (unique VCVs with parseable missense change in canonical P30613 numbering):')
for k,v in sets.items(): print(' ',k,len(v),'unique residues',len({x['pos'] for x in v.values()}))
for k,v in sets.items():
    print(k,'example',list(v.values())[:3])

# --- conservation from raw UniProt vertebrate PKLR sequences ---
seqs=list(SeqIO.parse(f'{D}/PKLR_vertebrate.fasta','fasta'))
by_species=collections.defaultdict(list)
for s in seqs:
    m=re.search(r'OX=(\d+)',s.description)
    ox=m.group(1) if m else s.id
    if 500<=len(s.seq)<=650: by_species[ox].append(str(s.seq))
print('\nUniProt vertebrate PKLR sequences',len(seqs),'species with full-length seq',len(by_species))
aligner=Align.PairwiseAligner()
aligner.substitution_matrix=substitution_matrices.load('BLOSUM62')
aligner.open_gap_score=-10; aligner.extend_gap_score=-0.5
conservation=collections.defaultdict(list)
for ox,cands in by_species.items():
    # representative: best-scoring pairwise alignment to human
    best=None
    for cand in cands:
        aln=aligner.align(REF,cand)[0]
        if best is None or aln.score>best.score: best=aln
    aln=best
    for (r0,r1),(s0,s1) in zip(*aln.aligned):
        for off in range(r1-r0):
            r,s=r0+off,s0+off
            conservation[r+1].append(REF[r]==cand[s] if False else REF[r]==aln[1][s])  # replaced below
    # explicit residue string from alignment target
    tgt=str(aln[1])
    # alignment is indexed on gapped strings; use aligned blocks robustly
    conservation.clear() if False else None
    break
# robust per-species conservation using alignment blocks
conservation=collections.defaultdict(list)
for ox,cands in by_species.items():
    cand=max(cands,key=lambda c: aligner.align(REF,c)[0].score)
    aln=aligner.align(REF,cand)[0]
    for (r0,r1),(s0,s1) in zip(*aln.aligned):
        for off in range(r1-r0):
            r,s=r0+off,s0+off
            conservation[r+1].append(int(REF[r]==cand[s]))
cons={p:float(np.mean(v)) for p,v in conservation.items()}
print('conservation positions',len(cons),'mean over protein',round(float(np.mean(list(cons.values()))),3))

# --- structure: SASA and distances (8XFD chain A, X-ray 2.1 A, PKLR L isoform) ---
parser=MMCIFParser(QUIET=True)
st=parser.get_structure('8XFD',f'{D}/cif/8XFD.cif')[0]
sr=ShrakeRupley(n_points=240); sr.compute(st,level='R')
MAXASA={'ALA':129,'ARG':274,'ASN':195,'ASP':193,'CYS':167,'GLN':225,'GLU':223,'GLY':104,'HIS':224,
        'ILE':197,'LEU':201,'LYS':236,'MET':224,'PHE':240,'PRO':159,'SER':155,'THR':172,'TRP':285,
        'TYR':263,'VAL':174}
ctx=structure_context(f'{D}/cif/8XFD.cif')
chain=ctx['structure'][0]['A']
resmap={}
for r in chain:
    if r.entity_type.name!='Polymer': continue
    rn=ctx['refnum']('A',r.seqid.num)
    if rn: resmap[int(rn)]=r
bioA=st['A']
bio_res={int(ctx['refnum']('A',r.id[1])):r for r in bioA if r.id[0]==' '}
UNIPROT=json.load(open(f'{D}/P30613.json'))
BS=sorted({p for f in UNIPROT['features'] if f['type']=='Binding site'
           for p in range(f['location']['start']['value'],f['location']['end']['value']+1)})
POCKET={69,70,73,354,357,358,361,396,397,431,432,433,434,436,437,440,398}
FBP_SITE={474,475,476,477,478,479,480,525,532,556,557,558,559,560,561,562,563,564,565}
def coord(rn):
    return np.array(next((a for a in resmap[int(rn)] if a.name=='CA'),None).pos.tolist()) if int(rn) in resmap and any(a.name=='CA' for a in resmap[int(rn)]) else None

def metrics(pos):
    r=resmap.get(pos); b=bio_res.get(pos)
    if r is None or b is None: return None
    ca=coord(pos)
    near_bs=min((np.linalg.norm(ca-coord(q)) for q in BS if coord(q) is not None),default=np.nan)
    near_pocket=min((np.linalg.norm(ca-coord(q)) for q in POCKET if coord(q) is not None),default=np.nan)
    near_fbp=min((np.linalg.norm(ca-coord(q)) for q in FBP_SITE if coord(q) is not None),default=np.nan)
    return {'rsa':b.sasa/MAXASA.get(b.get_resname(),200),'sasa':b.sasa,
            'd_binding':float(near_bs),'d_pocket':float(near_pocket),'d_fbp':float(near_fbp),
            'cons':cons.get(pos,float('nan'))}
for group,d in sets.items():
    for uid,v in d.items():
        m=metrics(v['pos'])
        if m: v.update(m)
        v['in_pocket']=v['pos'] in POCKET
        v['in_binding_site']=v['pos'] in BS
print('\n== structural/conservation metrics by group (mean over VCVs with modeled residue) ==')
for group,d in sets.items():
    rows=[v for v in d.values() if 'rsa' in v]
    print(group,'n',len(rows),
          'RSA %.3f'%np.mean([v['rsa'] for v in rows]),
          'cons %.3f'%np.nanmean([v['cons'] for v in rows]),
          'd_binding %.1f'%np.mean([v['d_binding'] for v in rows]),
          'd_pocket %.1f'%np.mean([v['d_pocket'] for v in rows]),
          'in_pocket',sum(v['in_pocket'] for v in d.values()),
          'in_binding_site',sum(v['in_binding_site'] for v in d.values()))
vus=[v for v in sets['VUS'].values() if 'rsa' in v]
plp=[v for v in sets['PLP_deficiency'].values() if 'rsa' in v]
for label,alt in [('cons','greater'),('rsa','less'),('d_binding','less')]:
    a=[v[label] for v in plp]; b=[v[label] for v in vus]
    print(f'{label} P/LP vs VUS MannWhitney U p',mannwhitneyu(a,b,alternative=alt).pvalue,
          'means %.3f %.3f'%(np.mean(a),np.mean(b)))
# matched random-residue permutation control
modeled=sorted(resmap); rng=np.random.default_rng(0)
obs={k:np.mean([v[k] for v in plp]) for k in ['cons','rsa','d_binding']}
null=collections.defaultdict(list)
for _ in range(2000):
    samp=rng.choice(modeled,size=len(plp),replace=False)
    vals=[metrics(int(p)) for p in samp]
    vals=[v for v in vals if v]
    for k in obs: null[k].append(np.mean([v[k] for v in vals]))
print('random-residue permutation (2000 draws, modeled residues):')
for k in obs: print(' ',k,'observed %.3f'%obs[k],'null mean %.3f'%np.mean(null[k]),'empirical p %.4f'%(np.mean(np.array(null[k])<=obs[k]) if k!='cons' else np.mean(np.array(null[k])>=obs[k])))

print('\n== gnomAD v4.1 raw AF for ClinVar missense variants ==')
for group,d in sets.items():
    g=[v['gnomad']['AF'] for v in d.values() if 'gnomad' in v]
    hom=[v['gnomad']['nhomalt'] for v in d.values() if 'gnomad' in v]
    print(group,'matched',len(g),'of',len(d),'median AF',np.median(g) if g else None,
          'max AF',max(g) if g else None,'AF<=1e-4',sum(x<=1e-4 for x in g),'nhomalt>0',sum(x>0 for x in hom))
plp=[v['gnomad']['AF'] for v in sets['PLP_deficiency'].values() if 'gnomad' in v]
ben=[v['gnomad']['AF'] for v in sets['benign'].values() if 'gnomad' in v]
print('AF P/LP vs benign MannWhitney U p',mannwhitneyu(plp,ben,alternative='less').pvalue if plp and ben else 'no benign missense')
# all P/LP deficiency and all benign PKLR ClinVar variants (including noncoding / indels)
def af_all(group):
    out=[]
    for uid,r in pklr.items():
        cls=desc(r)
        ok=(cls in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic') and 'Deficiency of pyruvate kinase' in traits(r)) if group=='PLP' else cls in ('Benign','Likely benign','Benign/Likely benign')
        if not ok: continue
        k=spdi(r); g=by_vcf.get(k)
        if g: out.append((uid,min(g,key=lambda x:x['AF'])['AF'],min(g,key=lambda x:x['AF'])['nhomalt'],r['title']))
    return out
for grp in ['PLP','benign']:
    rows=af_all(grp)
    print(grp,'all-variant gnomAD matches',len(rows),'median AF',np.median([x[1] for x in rows]) if rows else None,'max AF',max(x[1] for x in rows) if rows else None,'nhomalt>0',sum(x[2]>0 for x in rows))
    if grp=='PLP': print('  highest-AF P/LP variants',sorted(rows,key=lambda x:-x[1])[:5])
print('background gnomAD locus AF>1e-4 fraction',np.mean([g['AF']>1e-4 for g in gnomad]))
from scipy.stats import fisher_exact
nplp,nb=54,61
print('gnomAD presence P/LP 16/%d vs benign 43/%d Fisher OR %.3f p %.3g'%(nplp,nb,*fisher_exact([[16,nplp-16],[43,nb-43]])))
print('\nP/LP deficiency variants overlapping WV2 pocket:',[(v['pos'],v['protein_change']) for v in sets['PLP_deficiency'].values() if v['in_pocket']])
print('P/LP deficiency variants overlapping UniProt binding sites:',[(v['pos'],v['protein_change']) for v in sets['PLP_deficiency'].values() if v['in_binding_site']])
json.dump({'sets':sets,'conservation':{int(k):v for k,v in cons.items()}},open(f'{D}/variant_structure.json','w'),indent=1,default=float)
