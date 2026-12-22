"""Own analysis of PDB depositions: erenumab Fab / CGRP-receptor ECD co-crystal (6UMG)
and CGRP / full CGRP receptor / Gs cryo-EM (6E3Y). All numbering is UniProt auth numbering."""
import json, itertools, math
from collections import defaultdict, Counter
import numpy as np
from Bio.PDB import MMCIFParser, ShrakeRupley, Superimposer
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
import copy
from Bio.PDB.Polypeptide import protein_letters_3to1
from scipy.stats import hypergeom

P=MMCIFParser(QUIET=True)
def load(pdb): return P.get_structure(pdb,'/app/analysis/data/'+pdb+'.cif')[0]
def seq(acc): return ''.join(open('/app/analysis/data/'+acc+'.fasta').read().split('\n')[1:])
def heavy(residues):
    return [a for r in residues for a in r if a.element!='H' and a.element is not None]
def res_of(ch): return [r for r in ch if r.id[0]==' ' and r.get_resname() in protein_letters_3to1]
def key(r): return (r.get_parent().id, r.id[1], protein_letters_3to1[r.get_resname()])

def contacts(A,B,cut=4.0):
    """residue-pair and atom-pair contacts between two atom sets"""
    pairs=defaultdict(list)
    for a,b in itertools.product(A,B):
        d=np.linalg.norm(a.coord-b.coord)
        if d<=cut: pairs[(key(a.get_parent()),key(b.get_parent()))].append((a.get_name(),b.get_name(),round(float(d),2)))
    return pairs

def hbonds(A,B,cut=3.5):
    out=[]
    for a,b in itertools.product(A,B):
        if a.element in ('N','O') and b.element in ('N','O'):
            d=np.linalg.norm(a.coord-b.coord)
            if 1.5<d<=cut: out.append((key(a.get_parent()),a.get_name(),key(b.get_parent()),b.get_name(),round(float(d),2)))
    return out

def sasa(chains, model, n_points=960):
    st=Structure('x'); md=Model(0); st.add(md)
    for c in chains: md.add(copy.deepcopy(model[c]))
    sr=ShrakeRupley(n_points=n_points); sr.compute(st,level='A')
    return sum(a.sasa for a in st.get_atoms())

g=load('6UMG'); e=load('6E3Y')
out={}
out['pdb_titles']={'6UMG':'Crystal structure of erenumab Fab bound to the extracellular domain of CGRP receptor',
                  '6E3Y':'Cryo-EM structure of the active, Gs-protein complexed, human CGRP receptor'}
# ---------- direct interface in 6UMG, two crystallographic copies ----------
for name,fab,rec in [('copy1',['H','L'],['C','R']),('copy2',['h','l'],['c','r'])]:
    fa=[heavy(res_of(g[c])) for c in fab]; ra=[heavy(res_of(g[c])) for c in rec]
    fat=[a for x in fa for a in x]; rat=[a for x in ra for a in x]
    cp=contacts(fat,rat)
    epi=sorted(set((k[1][0],k[1][1],k[1][2]) for k in cp))
    par=sorted(set((k[0][0],k[0][1],k[0][2]) for k in cp))
    bychain=Counter(k[1][0] for k in cp)
    # buried surface area (fresh residue copies to avoid SASA cross-talk)
    sA,sB=sasa(fab,g),sasa(rec,g); sAB=sasa(fab+rec,g)
    bsa=(sA+sB-sAB)/2
    hb=hbonds(fat,rat)
    salt=[x for x in hb if (protein_letters_3to1.get(x[0][0],'X') in 'DE' and x[1] in ('OD1','OD2') and x[2][0] in 'KRH' ) or False]
    out[name]={
      'fab_chains':fab,'receptor_chains':rec,
      'n_contact_residue_pairs':len(cp),'n_atom_pairs':sum(len(v) for v in cp.values()),
      'contact_pairs_by_receptor_chain':dict(bychain),
      'epitope_residues':epi,'n_epitope':len(epi),
      'paratope_residues':par,'n_paratope':len(par),
      'BSA_A2':round(bsa,1),'SASA_fab':round(sA,1),'SASA_receptor':round(sB,1),'SASA_complex':round(sAB,1),
      'n_NO_contacts_le3.5A':len(hb)}
    out[name]['epitope_CALCRL']=[x[1] for x in epi if x[0] in ('C','c')]
    out[name]['epitope_RAMP1']=[x[1] for x in epi if x[0] in ('R','r')]
    out[name]['paratope_CDR_heavy']=[x[1] for x in par if x[0] in ('H','h')]
    out[name]['paratope_CDR_light']=[x[1] for x in par if x[0] in ('L','l')]
    # min distances per receptor chain
    out[name]['min_distance_by_chain']={c:round(float(min(np.linalg.norm(a.coord-b.coord) for a in fat for b in heavy(res_of(g[c])))),2) for c in rec}

# ---------- CGRP footprint on the receptor from 6E3Y ----------
pep=heavy(res_of(e['P'])); clr=heavy(res_of(e['R'])); ramp=heavy(res_of(e['E']))
cp_c=contacts(pep,clr+ramp)
fp=sorted(set((k[1][0],k[1][1],k[1][2]) for k in cp_c))
out['6E3Y_CGRP_footprint']={
  'n_contact_residue_pairs':len(cp_c),'n_atom_pairs':sum(len(v) for v in cp_c.values()),
  'footprint':fp,'CALCRL_positions':sorted(x[1] for x in fp if x[0]=='R'),
  'RAMP1_positions':sorted(x[1] for x in fp if x[0]=='E'),
  'CALCRL_ECD_positions':sorted(x[1] for x in fp if x[0]=='R' and x[1]<=140),
  'CALCRL_7TM_or_loops_positions':sorted(x[1] for x in fp if x[0]=='R' and x[1]>140),
  'peptide_residues_contacting':sorted(set(k[0][1] for k in cp_c))}

# ---------- overlap of epitope and CGRP footprint (UniProt numbering) ----------
epi1=set((x[0].upper(),x[1]) for x in out['copy1']['epitope_residues'])
epi2=set((x[0].upper(),x[1]) for x in out['copy2']['epitope_residues'])
epi=epi1|epi2
foot=set((('R' if x[0]=='R' else 'RAMP1'),x[1]) for x in fp)
foot_ecd=set((('R' if x[0]=='R' else 'RAMP1'),x[1]) for x in fp if (x[0]=='R' and x[1]<=140) or x[0]=='E')
# unify chain labels: CALCRL C/c/R ; RAMP1 R/r/E
def uni(k):
    ch,n,_=k
    return ('CALCRL' if ch in 'CcR' and ch not in 'rE' else 'RAMP1',n) if False else None
epi_u=set()
for k in out['copy1']['epitope_residues']+out['copy2']['epitope_residues']:
    ch,n,aa=k
    if ch in ('C','c') and n<23: continue
    epi_u.add(('CALCRL' if ch in ('C','c') else 'RAMP1',n))
foot_u=set()
for k in fp:
    ch,n,aa=k
    foot_u.add(('CALCRL' if ch=='R' else 'RAMP1',n))
foot_ecd_u={x for x in foot_u if (x[0]=='CALCRL' and x[1]<=140) or x[0]=='RAMP1'}
bg=set()
for ch in ['C','R']:
    for r in res_of(g[ch]):
        if (ch=='C' and r.id[1]>=23) or ch=='R':
            bg.add(('CALCRL' if ch=='C' else 'RAMP1',r.id[1]))
ov=epi_u&foot_u
p=hypergeom.sf(len(ov)-1,len(bg),len(foot_u&bg),len(epi_u&bg))
out['epitope_vs_CGRP_footprint']={
  'background_modeled_ECD_residues':len(bg),'epitope_union':len(epi_u),'footprint_ECD':len(foot_ecd_u),
  'overlap':sorted(ov),'n_overlap':len(ov),'hypergeom_p':float(p),
  'jaccard':len(ov)/len(epi_u|foot_ecd_u),
  'epitope_residues_not_CGRP_contact':sorted(epi_u-foot_u)}
# ---------- superposition: does bound Fab sterically exclude CGRP? ----------
# common CALCRL ECD CA atoms (and RAMP1 ECD CA) by UniProt auth numbering
def ca(ch,model,lo=1,hi=10000):
    return {r.id[1]:r['CA'] for r in res_of(model[ch]) if 'CA' in r and lo<=r.id[1]<=hi}
a1,a2=ca('C',g),ca('R',e)
b1,b2=ca('R',g),ca('E',e)
common_clr=sorted(set(a1)&set(a2)); common_ramp=sorted(set(b1)&set(b2))
si=Superimposer(); si.set_atoms([a2[n] for n in common_clr],[a1[n] for n in common_clr]); si.apply([a for c in ['H','L'] for a in g[c].get_atoms()])
out['superposition']={'n_common_CALCRL_CA':len(common_clr),'n_common_RAMP1_CA':len(common_ramp),
                      'RMSD_CALCRL_ECD_A':round(float(si.rms),2)}
fab_atoms=[a for c in ['H','L'] for r in res_of(g[c]) for a in r if a.element!='H']
clash=[]; mind=1e9
for a,b in itertools.product(fab_atoms,pep):
    d=np.linalg.norm(a.coord-b.coord); mind=min(mind,d)
    if d<=2.0: clash.append((key(a.get_parent()),a.get_name(),key(b.get_parent()),b.get_name(),round(float(d),2)))
out['superposition']['min_Fab_CGRP_distance_A']=round(float(mind),2)
out['superposition']['n_Fab_CGRP_atom_pairs_le2A']=len(clash)
out['superposition']['n_Fab_CGRP_atom_pairs_le3A']=sum(1 for a,b in itertools.product(fab_atoms,pep) if np.linalg.norm(a.coord-b.coord)<=3.0)
out['superposition']['CGRP_residues_clashing']=sorted(set(x[2][1] for x in clash))
out['superposition']['clash_examples']=clash[:10]
# distance of Fab to receptor transmembrane bundle (CLR residues >140)
dist7tm=min(np.linalg.norm(a.coord-b.coord) for a in fab_atoms for b in clr if b.get_parent().id[1]>140)
out['superposition']['min_Fab_to_CALCRL_7TM_distance_A']=round(float(dist7tm),2)
# ---------- which CGRP-contact receptor residues are covered by the Fab ----------
covered=[]
for r in res_of(e['R'])+res_of(e['E']):
    n=r.id[1]; gene='CALCRL' if r.get_parent().id=='R' else 'RAMP1'
    if (gene,n) not in foot_u: continue
    dd=min(np.linalg.norm(a.coord-b.coord) for a in fab_atoms for b in r if b.element!='H')
    covered.append((gene,n,round(float(dd),2)))
out['footprint_coverage']={'residues':covered,'n_le4A':sum(1 for x in covered if x[2]<=4),
                          'n_le8A':sum(1 for x in covered if x[2]<=8)}
# control: alternative superposition on RAMP1 ECD only
g2=load('6UMG'); b1b=ca('R',g2)
si2=Superimposer(); si2.set_atoms([b2[n] for n in common_ramp],[b1b[n] for n in common_ramp]); si2.apply([a for c in ['H','L'] for a in g2[c].get_atoms()])
fab_atoms2=[a for c in ['H','L'] for r in res_of(g2[c]) for a in r if a.element!='H']
out['superposition']['control_RAMP1_alignment']={'RMSD_A':round(float(si2.rms),2),
   'n_Fab_CGRP_atom_pairs_le2A':sum(1 for a,b in itertools.product(fab_atoms2,pep) if np.linalg.norm(a.coord-b.coord)<=2.0),
   'min_Fab_CGRP_distance_A':round(float(min(np.linalg.norm(a.coord-b.coord) for a,b in itertools.product(fab_atoms2,pep))),2)}
json.dump(out,open('/app/analysis/results/structure.json','w'),indent=1)
# readable summary
for k in ['copy1','copy2','6E3Y_CGRP_footprint','epitope_vs_CGRP_footprint','superposition','footprint_coverage']:
    print('===',k)
    v=out[k]
    for kk,vv in v.items():
        s=str(vv)
        print(' ',kk,':',s[:600])
