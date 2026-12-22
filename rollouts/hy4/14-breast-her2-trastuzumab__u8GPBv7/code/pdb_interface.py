"""Direct structural analysis of trastuzumab/HER2 engagement from PDB coordinates.
No docking: only measured atomic coordinates from X-ray/cryo-EM depositions.
"""
import json, copy, warnings
import numpy as np
from scipy.spatial import cKDTree
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Polypeptide import protein_letters_3to1_extended
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.Align import PairwiseAligner
from Bio import SeqIO
warnings.filterwarnings('ignore')
D='/app/data/'; OUT='/app/analysis/outputs/'
res={}
parser=MMCIFParser(QUIET=True)
S={p:parser.get_structure(p,D+p+'.cif')[0] for p in ['1N8Z','1S78','6BGT','6OGE','8PWH','7MN8']}
unip=str(SeqIO.read(D+'P04626.fasta','fasta').seq)

def chain(p,c): return S[p][c]
def one(rn): return protein_letters_3to1_extended.get(rn.upper(),'X')
def atoms(ch):
    rows=[]
    for r in ch:
        if r.id[0]!=' ': continue
        aa=one(r.get_resname())
        for a in r:
            if a.element in ('H','D',None): continue
            rows.append((r.id[1],aa,a.name,a.element,np.asarray(a.coord,float),float(a.bfactor)))
    return rows
def seq_of(ch):
    return ''.join(one(r.get_resname()) for r in ch if r.id[0]==' ')

def sasa_sum(entities):
    st=Structure('tmp')
    md=Model(0); st.add(md)
    for e in entities: md.add(copy.deepcopy(e))
    ShrakeRupley().compute(st,level='A')
    return sum(a.sasa for a in st.get_atoms())

def contacts(a,b,cut=4.5,hcut=3.5):
    A,B=atoms(a),atoms(b)
    ca=np.array([x[4] for x in A]); cb=np.array([x[4] for x in B])
    pairs=list(cKDTree(cb).query_ball_tree(cKDTree(ca),cut)) if False else None
    ta,tb=cKDTree(ca),cKDTree(cb)
    pl=ta.query_ball_tree(tb,cut)
    rp=set(); hb=[]; sb=[]
    charged={'ARG','LYS','ASP','GLU'}
    n_atom=0
    for i,js in enumerate(pl):
        for j in js:
            n_atom+=1
            x,y=A[i],B[j]
            d=float(np.linalg.norm(x[4]-y[4]))
            rp.add((x[0],y[0]))
            if x[3] in ('N','O') and y[3] in ('N','O') and d<=hcut: hb.append((x[0],x[1],x[2],y[0],y[1],y[2],round(d,2)))
    for (r1,r2) in rp:
        # salt bridge if any N-O contact within 4.5 A between charged residues
        for x in A:
            if x[0]!=r1 or x[1] not in ('R','K','D','E') or x[3] not in ('N','O'): continue
            for y in B:
                if y[0]!=r2 or y[1] not in ('R','K','D','E') or y[3] not in ('N','O'): continue
                if ((x[1] in 'RK' and y[1] in 'DE') or (x[1] in 'DE' and y[1] in 'RK')) and np.linalg.norm(x[4]-y[4])<=4.5:
                    sb.append((r1,x[1],r2,y[1])); break
            else: continue
            break
    return {'atom_pairs':n_atom,'residue_pairs':len(rp),'pairs':sorted(rp),'hbonds':hb,'saltbridges':sb,
            'A_contacts':sorted({r[0] for r in rp}),'B_contacts':sorted({r[1] for r in rp})}

def uniprot_map(ch):
    """Map auth residue numbers of a HER2 chain to UniProt P04626 positions."""
    rs=[r for r in ch if r.id[0]==' ']
    seq=''.join(one(r.get_resname()) for r in rs)
    al=PairwiseAligner(mode='local',match_score=2,mismatch_score=-1,open_gap_score=-5,extend_gap_score=-0.5)
    a=al.align(unip,seq)[0]
    # a.aligned: [[[ustart,uend],[sstart,send]], ...]
    mapping={}
    for (us,ue),(ss,se) in zip(a.aligned[0],a.aligned[1]):
        for k in range(se-ss): mapping[rs[ss+k].id[1]]=us+k+1
    return mapping,seq,float(a.score)

# ---- identity of the Fab: sequences labelled Herceptin vs Trastuzumab vs Pertuzumab
def identity(s1,s2):
    al=PairwiseAligner(mode='global',match_score=1,mismatch_score=-1,open_gap_score=-0.5,extend_gap_score=-0.1)
    a=al.align(s1,s2)[0]; blocks=a.aligned
    identical=aligned=0
    for (a1,a2),(b1,b2) in zip(blocks[0],blocks[1]):
        for k in range(a2-a1):
            aligned+=1; identical+= (s1[a1+k]==s2[b1+k])
    return {'pct_identity':100*identical/aligned,'aligned':aligned,'identical':identical}
def entity_seq(p,e):
    d=MMCIF2Dict(D+p+'.cif')
    ids=d.get('_entity_poly.pdbx_strand_id',[]); seqs=d.get('_entity_poly.pdbx_seq_one_letter_code_can',[])
    if isinstance(ids,str): ids=[ids]; seqs=[seqs]
    for i,s in zip(ids,seqs):
        if str(e) in str(i).split(','): return ''.join(s.split())
    return None
res['fab_sequence_identity']={}
seqs={
 '1N8Z_L':entity_seq('1N8Z','A'),'1N8Z_H':entity_seq('1N8Z','B'),
 '8PWH_Tras_L':entity_seq('8PWH','A'),'8PWH_Tras_H':entity_seq('8PWH','B'),
 '6OGE_Tras_L':entity_seq('6OGE','D'),'6OGE_Tras_H':entity_seq('6OGE','E'),
 '1S78_Pert_L':entity_seq('1S78','C'),'1S78_Pert_H':entity_seq('1S78','D')}
for ref in ['8PWH_Tras_L','6OGE_Tras_L','1S78_Pert_L']:
    res['fab_sequence_identity']['1N8Z_L_vs_'+ref]=identity(seqs['1N8Z_L'],seqs[ref])
for ref in ['8PWH_Tras_H','6OGE_Tras_H','1S78_Pert_H']:
    res['fab_sequence_identity']['1N8Z_H_vs_'+ref]=identity(seqs['1N8Z_H'],seqs[ref])
res['fab_sequences']=seqs
res['fab_positional_identity']={}
def posid(a,b,n):
    x,y=seqs[a],seqs[b]; n=min(n,len(x),len(y)); return {'pct_identity':100*sum(x[i]==y[i] for i in range(n))/n,'n_positions':int(n)}
for ref in ['8PWH_Tras_L','6OGE_Tras_L','1S78_Pert_L']:
    res['fab_positional_identity']['1N8Z_L_vs_'+ref]=posid('1N8Z_L',ref,214)
for ref in ['8PWH_Tras_H','6OGE_Tras_H','1S78_Pert_H']:
    res['fab_positional_identity']['1N8Z_H_vs_'+ref]=posid('1N8Z_H',ref,220)

# variable-domain-only identity (constant domains are shared by humanized IgG1/kappa Fabs)
res['fab_variable_domain_identity']={}
for ref in ['8PWH_Tras_L','6OGE_Tras_L','1S78_Pert_L']:
    res['fab_variable_domain_identity']['1N8Z_L(v)_vs_'+ref]=identity(seqs['1N8Z_L'][:110],seqs[ref][:110])
for ref in ['8PWH_Tras_H','6OGE_Tras_H','1S78_Pert_H']:
    res['fab_variable_domain_identity']['1N8Z_H(v)_vs_'+ref]=identity(seqs['1N8Z_H'][:120],seqs[ref][:120])

# ---- 1N8Z: HER2(C) vs Herceptin Fab light(A)/heavy(B)
complexes={
 '1N8Z':('C',['A','B']),
 '6BGT':('C',['A','B']),
 '6OGE':('A',['D','E']),
 '8PWH':('E',['A','B']),
 '7MN8':('B',['C','D']),
 '1S78':('A',['C','D']),
}
res['complexes']={}
epi_unip={}
for p,(ag,fabs) in complexes.items():
    agchain=chain(p,ag); mp,agseq,alscore=uniprot_map(agchain)
    c={f:contacts(agchain,chain(p,f)) for f in fabs}
    allpairs=sum(x['residue_pairs'] for x in c.values())
    epi=sorted(set(sum([x['A_contacts'] for x in c.values()],[])))
    epi_u=sorted({mp[r] for r in epi if r in mp})
    epi_unip[p]=epi_u
    bsa=(sasa_sum([agchain])+sasa_sum([chain(p,f) for f in fabs])-sasa_sum([agchain]+[chain(p,f) for f in fabs]))/2
    par=sum([x['B_contacts'] for x in c.values()],[])
    # B factors: interface vs other antigen residues
    ab=[a for a in atoms(agchain) if a[0] in epi]; nb=[a for a in atoms(agchain) if a[0] not in epi]
    res['complexes'][p]={
     'antigen_chain':ag,'fab_chains':fabs,'resolution_A':(lambda v: float(v) if str(v).replace('.','',1).isdigit() else None)(MMCIF2Dict(D+p+'.cif').get('_refine.ls_d_res_high',['?'])[0]),
     'n_atom_pairs':sum(x['atom_pairs'] for x in c.values()),'n_residue_pairs':allpairs,
     'n_epitope_residues':len(epi),'n_paratope_residues':len(set(par)),
     'buried_SASA_A2':float(bsa),
     'n_hbonds':sum(len(x['hbonds']) for x in c.values()),
     'n_saltbridges':sum(len(x['saltbridges']) for x in c.values()),
     'epitope_auth':epi,'epitope_uniprot':epi_u,
     'U_start':min(epi_u) if epi_u else None,'U_end':max(epi_u) if epi_u else None,
     'per_fab':{f:{'atom_pairs':c[f]['atom_pairs'],'residue_pairs':c[f]['residue_pairs'],
                   'hbonds':c[f]['hbonds'],'saltbridges':c[f]['saltbridges'],'paratope':c[f]['B_contacts']} for f in fabs},
     'mean_Bfactor_interface':float(np.mean([a[5] for a in ab])),'mean_Bfactor_noninterface':float(np.mean([a[5] for a in nb])),
     'uniprot_alignment_score':alscore}
res['epitope_overlap_with_1N8Z']={}
base=set(epi_unip['1N8Z'])
for p in epi_unip:
    s=set(epi_unip[p]); res['epitope_overlap_with_1N8Z'][p]={'n_1N8Z':len(base),'n_other':len(s),'intersection':len(base&s),
      'jaccard':float(len(base&s)/len(base|s)),'fraction_of_1N8Z_recovered':float(len(base&s)/len(base))}

# ---- CDR involvement (SAbDab2 canonical CDR sequences for 1N8Z Fab)
try:
    import requests
    d=requests.get('https://sabdab.opig.stats.ox.ac.uk/api/antibody-instances',params={'pdb_entry':'pdb_00001n8z'},timeout=30).json()['results'][0]
    cdrs={'A':[d['light_like_segment'][k] for k in ['cdr1','cdr2','cdr3']],
          'B':[d['heavy_like_segment'][k] for k in ['cdr1','cdr2','cdr3']]}
    res['sabdab_cdrs']=cdrs
    n_tot=n_cdr=0; pair_tot=pair_cdr=0
    for f in ['A','B']:
        ch=chain('1N8Z',f); rs=[r for r in ch if r.id[0]==' ']
        s=''.join(one(r.get_resname()) for r in rs)
        cdr_res=set()
        for cdr in cdrs[f]:
            k=s.find(cdr)
            if k>=0: cdr_res.update(rs[k+j].id[1] for j in range(len(cdr)))
        cc=contacts(chain('1N8Z','C'),ch)
        par=set(cc['B_contacts']); n_tot+=len(par); n_cdr+=len(par&cdr_res)
        pair_tot+=cc['residue_pairs']; pair_cdr+=sum(1 for r1,r2 in cc['pairs'] if r2 in cdr_res)
    res['cdr_contact_fraction']={'paratope_residues':n_tot,'paratope_in_CDR':n_cdr,'pct':100*n_cdr/n_tot,
                                 'residue_pairs':pair_tot,'pairs_with_CDR':pair_cdr,'pct_pairs':100*pair_cdr/pair_tot}
except Exception as e: res['cdr_error']=str(e)

# ---- negative control 1: pertuzumab Fab placed in 1N8Z HER2 frame by HER2 superposition
p1,p2='1N8Z','1S78'; a1,a2=chain(p1,'C'),chain(p2,'A')
m1,_,_=uniprot_map(a1); m2,_,_=uniprot_map(a2)
ca1={m1[r.id[1]]:r['CA'].coord for r in a1 if r.id[0]==' ' and 'CA' in r and r.id[1] in m1}
ca2={m2[r.id[1]]:r['CA'].coord for r in a2 if r.id[0]==' ' and 'CA' in r and r.id[1] in m2}
common=sorted(set(ca1)&set(ca2))
X=np.array([np.asarray(ca2[k],float) for k in common]); Y=np.array([np.asarray(ca1[k],float) for k in common])
Xc=X-X.mean(axis=0); Yc=Y-Y.mean(axis=0)
U,sv,Vt=np.linalg.svd(Xc.T@Yc)
if np.linalg.det(U@Vt)<0: U[:,-1]*=-1
rot=U@Vt; tran=Y.mean(axis=0)-X.mean(axis=0)@rot
rmsd=float(np.sqrt(((X@rot+tran-Y)**2).sum(axis=1).mean()))
res['decoy_superposition']={'n_common_CA':len(common),'RMSD_A':rmsd}
class Transformed:
    def __init__(self,ch,R,T):
        rows=[]
        for r in ch:
            if r.id[0]!=' ': continue
            for a in r:
                if a.element in ('H','D',None): continue
                rows.append((r.id[1],one(r.get_resname()),a.name,a.element,np.asarray(np.dot(a.coord,R)+T,float),float(a.bfactor)))
        self.rows=rows
    def __iter__(self): return iter([])
def contacts_rows(A,B,cut=4.5):
    ta,tb=cKDTree(np.array([x[4] for x in A])),cKDTree(np.array([x[4] for x in B]))
    pl=ta.query_ball_tree(tb,cut); rp=set(); n=0
    for i,js in enumerate(pl):
        for j in js: n+=1; rp.add((A[i][0],B[j][0]))
    return {'atom_pairs':n,'residue_pairs':len(rp),'A_contacts':sorted({r[0] for r in rp})}
Ag=atoms(a1)
dec={f:contacts_rows(Ag,Transformed(chain(p2,f),rot,tran).rows) for f in ['C','D']}
res['decoy_superposition']['pertuzumab_Fab_in_1N8Z_frame']={f:{'atom_pairs':dec[f]['atom_pairs'],'residue_pairs':dec[f]['residue_pairs']} for f in dec}
res['decoy_superposition']['epitope_overlap']=len(set(res['complexes']['1N8Z']['epitope_auth'])&set(sum([dec[f]['A_contacts'] for f in dec],[])))

# ---- negative control 2: random rigid-body orientations of the 1N8Z Fab around HER2
rng=np.random.default_rng(0)
Ag=atoms(chain('1N8Z','C')); F=[atoms(chain('1N8Z',f)) for f in ['A','B']]
ca=np.array([x[4] for x in Ag]).mean(axis=0); fc=np.array([x[4] for f in F for x in f]).mean(axis=0)
radius=np.linalg.norm(fc-ca); Fcent=np.array([x[4] for f in F for x in f])-fc
nulls=[]
for k in range(200):
    q=rng.normal(size=4); q/=np.linalg.norm(q); w,x,y,z=q
    R=np.array([[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],[2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],[2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]])
    u=rng.normal(size=3); u/=np.linalg.norm(u)
    moved=[]
    for f in F:
        for a in f: moved.append((a[0],a[1],a[2],a[3],np.dot(a[4]-fc,R)+ca+u*radius,a[5]))
    nulls.append(contacts_rows(Ag,moved)['atom_pairs'])
obs=res['complexes']['1N8Z']['n_atom_pairs']
res['random_orientation_control']={'n_null':len(nulls),'observed_atom_pairs':obs,'null_mean':float(np.mean(nulls)),
 'null_median':float(np.median(nulls)),'null_95pct':float(np.percentile(nulls,95)),'null_max':float(np.max(nulls)),
 'n_null_ge_observed':int(np.sum(np.array(nulls)>=obs)),'empirical_p':float((1+np.sum(np.array(nulls)>=obs))/(len(nulls)+1))}


# ---- specificity control: is recurrence of the 1N8Z epitope explained by HER2 surface accessibility?
ag=chain('1N8Z','C')
ShrakeRupley().compute(ag,level='A')
surf_res=sorted({r.id[1] for r in ag if r.id[0]==' ' and any(a.sasa>1 for a in r)})
mp,_,_=uniprot_map(ag)
surf_u=sorted({mp[r] for r in surf_res if r in mp})
base_u=set(epi_unip['1N8Z'])
res['surface_patch_control']={'n_surface_residues':len(surf_u),'n_epitope_residues':len(base_u),
  'expected_overlap_fraction':float(len(base_u)/len(surf_u))}
for p in ['6BGT','6OGE','8PWH','7MN8','1S78']:
    s=set(epi_unip[p]); obs=len(base_u&s)
    # exact hypergeometric / binomial-style p for observing >= obs of n_other residues in a patch of size base among surface residues
    pv=float(sum(__import__('math').comb(len(base_u),k)*__import__('math').comb(len(surf_u)-len(base_u),len(s)-k) for k in range(obs,min(len(base_u),len(s))+1))/__import__('math').comb(len(surf_u),len(s)))
    res['surface_patch_control'][p]={'n_other_epitope':len(s),'observed_overlap':obs,'hypergeometric_p':pv}

json.dump(res,open(OUT+'pdb_interface.json','w'),indent=2,default=float)
for k in ['fab_positional_identity','fab_sequence_identity','fab_variable_domain_identity','surface_patch_control','cdr_contact_fraction','decoy_superposition','random_orientation_control','epitope_overlap_with_1N8Z']:
    print(k,res.get(k))
print('complexes summary')
for p,v in res['complexes'].items():
    print(p,'pairs',v['n_atom_pairs'],'res_pairs',v['n_residue_pairs'],'epi',v['n_epitope_residues'],'BSA',round(v['buried_SASA_A2'],1),
          'hb',v['n_hbonds'],'sb',v['n_saltbridges'],'Urange',v['U_start'],v['U_end'])
