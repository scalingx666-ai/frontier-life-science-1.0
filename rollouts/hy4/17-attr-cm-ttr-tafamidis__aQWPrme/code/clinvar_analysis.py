import requests,json,collections,re,math
import numpy as np, gemmi
from scipy.stats import fisher_exact, mannwhitneyu
UNIPROT='MASHRLLLLCLAGLVFVSEAGPTGTGESKCPLMVKVLDAVRGSPAINVAVHVFRKAADDTWEPFASGKTSESGELHGLTTEEEFVEGIYKVEIDTKSYWKALGISPFHEHAEVVFTANDSGPRRYTIAALLSPYSYSTTAVVTNPKE'
MATURE=UNIPROT[20:]
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
d=requests.get(E+'esearch.fcgi',params={'db':'clinvar','term':'TTR[Gene Name]','retmax':2000,'retmode':'json'},timeout=60).json()['esearchresult']
uids=d['idlist']; print('ClinVar TTR UIDs',len(uids))
recs=[]
for k in range(0,len(uids),100):
    r=requests.get(E+'esummary.fcgi',params={'db':'clinvar','id':','.join(uids[k:k+100]),'retmode':'json'},timeout=60).json()['result']
    recs += [r[u] for u in r['uids']]
print('esummary records',len(recs))
json.dump(recs,open('/app/data/clinvar_TTR_esummary.json','w'),indent=1)
print('\n=== clinical significance ===')
sig=collections.Counter(x.get('germline_classification',{}).get('description','NA') for x in recs)
print(sig)
print('\n=== molecular consequences ===')
print(collections.Counter(tuple(x.get('molecular_consequence_list') or []) for x in recs).most_common(10))
# classify variants with simple protein change p.X###Y
AA='ACDEFGHIKLMNPQRSTVWY'
pat=re.compile(r'^([A-Za-z]{3})?([A-Z])(\d+)([A-Z])$')
def parse_pc(pc):
    if not pc: return None
    m=re.match(r'^([A-Z])(\d+)([A-Z])$',pc)
    if m and m.group(1) in AA and m.group(3) in AA: return (m.group(1),int(m.group(2)),m.group(3))
    return None
def trait_names(x):
    gc=x.get('germline_classification') or {}
    return [t.get('trait_name','') for t in (gc.get('trait_set') or [])]
V=[]
for x in recs:
    pc=parse_pc(x.get('protein_change'))
    if not pc: continue
    s=x.get('germline_classification',{}).get('description','')
    V.append({'acc':x['accession'],'title':x['title'],'pc':x['protein_change'],'ref':pc[0],'pos':pc[1],'alt':pc[2],'sig':s,
              'traits':trait_names(x),'review':x.get('germline_classification',{}).get('review_status'),
              'mc':x.get('molecular_consequence_list'),'mature':pc[1]-20})
print('\nparsed protein substitutions',len(V),'unique positions',len(set(v['pos'] for v in V)))
print('classification counts',collections.Counter(v['sig'] for v in V))
plp=[v for v in V if v['sig'] in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic') and v['mature']>=1 and v['mature']<=127]
ben=[v for v in V if v['sig'] in ('Benign','Likely benign','Benign/Likely benign') and v['mature']>=1 and v['mature']<=127]
vus=[v for v in V if v['sig'] in ('Uncertain significance','Conflicting classifications of pathogenicity','not provided') and v['mature']>=1 and v['mature']<=127]
print('P/LP missense n',len(plp),'unique mature positions',len(set(v['mature'] for v in plp)),'B/LB',len(ben),'VUS/conflicting',len(vus))
print('\n=== P/LP variants (protein change, mature position, traits) ===')
for v in sorted(plp,key=lambda x:x['mature']):
    tr='; '.join(dict.fromkeys(v['traits']))
    print(v['pc'],'mature',v['mature'],v['sig'],'|',tr[:180])
# cardiac / cardiomyopathy trait terms among P/LP vs other
card=['cardio','cardiac','heart','myocard']
def cardiac(v): return any(any(k in t.lower() for k in card) for t in v['traits'])
print('\ncardiac term in P/LP traits',sum(cardiac(v) for v in plp),'of',len(plp))
print('cardiac term in benign traits',sum(cardiac(v) for v in ben),'of',len(ben))
# structural features from apo 1DVQ assembly
st=gemmi.read_structure('/app/data/cif/1DVQ.cif')
m=gemmi.make_assembly(st.assemblies[0],st[0],gemmi.HowToNameCopiedChain.Short)
def seq_from_chain(c): return ''.join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in c if r.entity_type==gemmi.EntityType.Polymer)
off={}
for c in m:
    s=seq_from_chain(c); frag=s[:30]; pos=MATURE.find(frag)
    first=next(r.seqid.num for r in c if r.entity_type==gemmi.EntityType.Polymer)
    for r in c:
        if r.entity_type==gemmi.EntityType.Polymer and r.find_atom('CA','*'): off[(c.name,r.seqid.num)]=pos+1+(r.seqid.num-first)
# inter-dimer interface: use strong dimers A-B,C-D; weak dimer-dimer pairs A-C,A-D,B-C,B-D
chains={c.name:np.array([a.pos.tolist() for r in c if r.entity_type==gemmi.EntityType.Polymer for a in r if a.element.name not in ('H','D')]) for c in m}
resatoms={}
for c in m:
    for r in c:
        if r.entity_type==gemmi.EntityType.Polymer and (c.name,r.seqid.num) in off:
            resatoms[(c.name,off[(c.name,r.seqid.num)])]=np.array([a.pos.tolist() for a in r if a.element.name not in ('H','D')])
interface=set(); buried=set()
# dimer-dimer contact residues (atoms within 5 A of a chain in the opposite dimer)
dimerA={'A','B'}; dimerB={'C','D'}
for key,P in resatoms.items():
    c,num=key
    other=dimerB if c in dimerA else dimerA
    mind=min(np.linalg.norm(P[:,None,:]-chains[o][None,:,:],axis=2).min() for o in other)
    if mind<5.0: interface.add(num)
# relative SASA via Shrake-Rupley sphere count on monomer A only (native fold context)
pts=[]
for _ in range(92):
    z=2*np.random.default_rng(_).random()-1
    th=2*np.pi*((_+0.5)*0.618033988749895%1)
    r=np.sqrt(1-z*z); pts.append([r*np.cos(th),r*np.sin(th),z])
pts=np.array(pts)
elems={'C':1.7,'N':1.55,'O':1.52,'S':1.8}
atoms=[]; own=[]
for c in m:
    if c.name!='A':continue
    for r in c:
        if r.entity_type==gemmi.EntityType.Polymer and (c.name,r.seqid.num) in off:
            for a in r:
                if a.element.name not in ('H','D'):
                    atoms.append((off[(c.name,r.seqid.num)],np.array(a.pos.tolist()),elems.get(a.element.name,1.7)))
                    own.append(off[(c.name,r.seqid.num)])
allp=np.array([a[1] for a in atoms]); rad=np.array([a[2] for a in atoms])+1.4
sasa=collections.Counter()
for num,P,rr in atoms:
    sphere=P+pts*(rr+1.4); d=np.linalg.norm(sphere[:,None,:]-allp[None,:,:],axis=2)
    sasa[num]+=float(((d>=rad-1e-6).all(axis=1)).sum())
rel={n:sasa[n]/max(sasa.values()) for n in sasa}
for n,v in rel.items():
    if v<0.25:buried.add(n)
print('\n=== structure-derived features (1DVQ tetramer) ===')
print('dimer-dimer interface mature residues',sorted(interface))
print('buried monomer residues (rel SASA<0.25)',sorted(buried)[:40],'... n',len(buried))
print('interface n',len(interface),'buried n',len(buried),'overlap',len(interface&buried))

def frac(vs,feat): return sum(v['mature'] in feat for v in vs)/len(vs) if vs else float('nan')
print('\n=== positional enrichment (Fisher exact, P/LP vs benign+VUS) ===')
ctrl=ben+vus
for name,feat in [('interface',interface),('buried',buried),('pocket',set(json.load(open('/app/data/bfactor3.json'))['pocket']))]:
    a=sum(v['mature'] in feat for v in plp);b=len(plp)-a;c=sum(v['mature'] in feat for v in ctrl);d=len(ctrl)-c
    print(name,'P/LP',a,'/',len(plp),round(frac(plp,feat),3),'control',c,'/',len(ctrl),round(frac(ctrl,feat),3),'OR,p',fisher_exact([[a,b],[c,d]]))
# chemical severity: Grantham-like volume/hydrophobicity change (Kyte-Doolittle)
kd={'A':1.8,'R':-4.5,'N':-3.5,'D':-3.5,'C':2.5,'Q':-3.5,'E':-3.5,'G':-0.4,'H':-3.2,'I':4.5,'L':3.8,'K':-3.9,'M':1.9,'F':2.8,'P':-1.6,'S':-0.8,'T':-0.7,'W':-0.9,'Y':-1.3,'V':4.2}
dplp=[abs(kd.get(v['ref'],0)-kd.get(v['alt'],0)) for v in plp]; dctrl=[abs(kd.get(v['ref'],0)-kd.get(v['alt'],0)) for v in ctrl]
print('mean |Δhydropathy| P/LP',round(np.mean(dplp),2),'control',round(np.mean(dctrl),2),'MWU',mannwhitneyu(dplp,dctrl,alternative='greater'))
json.dump({'variants':V,'plp':plp,'ben':ben,'vus':vus,'interface':sorted(interface),'buried':sorted(buried)},open('/app/data/clinvar_analysis.json','w'),indent=1)
