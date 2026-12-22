import gemmi, json, numpy as np, os, collections, gzip, xml.etree.ElementTree as ET
from scipy.stats import mannwhitneyu
import statsmodels.formula.api as smf, pandas as pd
CIF='/app/data/cif'
holo=json.load(open('/app/data/3MI_entries.json'))
apo=list(dict.fromkeys(json.load(open('/app/data/apo_ttr_entries.json'))))
UNIPROT='MASHRLLLLCLAGLVFVSEAGPTGTGESKCPLMVKVLDAVRGSPAINVAVHVFRKAADDTWEPFASGKTSESGELHGLTTEEEFVEGIYKVEIDTKSYWKALGISPFHEHAEVVFTANDSGPRRYTIAALLSPYSYSTTAVVTNPKE'
MATURE=UNIPROT[20:]
def cifblock(pdb): return gemmi.cif.read_file(f'{CIF}/{pdb}.cif').sole_block()
def resolution(pdb):
    b=cifblock(pdb)
    for tag in ['_refine.ls_d_res_high','_em_3d_reconstruction.resolution']:
        v=b.find_value(tag)
        if v and v not in ('?','.'):
            try:return float(v)
            except:pass
    return None
def seq_from_chain(chain):
    return ''.join(gemmi.find_tabulated_residue(r.name).one_letter_code.upper() for r in chain if r.entity_type==gemmi.EntityType.Polymer)
def offset_map(model):
    maps={}
    for c in model:
        s=seq_from_chain(c); frag=s[:min(len(s),30)]
        scores=[(sum(a!=b for a,b in zip(MATURE[k:k+len(frag)],frag)),k) for k in range(len(MATURE)-len(frag)+1)]
        d,pos=min(scores)
        if d>2: continue
        first=next((r.seqid.num for r in c if r.entity_type==gemmi.EntityType.Polymer),None)
        for r in c:
            if r.entity_type==gemmi.EntityType.Polymer and r.find_atom('CA','*'):
                maps[(c.name,r.seqid.num)]=pos+1+(r.seqid.num-first)
    return maps
def assembly(pdb):
    st=gemmi.read_structure(f'{CIF}/{pdb}.cif')
    m=gemmi.make_assembly(st.assemblies[0],st[0],gemmi.HowToNameCopiedChain.Short)
    return st,m,offset_map(m)

def ligand_contacts(st,m,off,cut=4.5):
    ns=gemmi.NeighborSearch(m,st.cell,6).populate(include_h=False)
    out=[]
    for c in m:
        for lr in c:
            if lr.name!='3MI': continue
            alts=sorted(set(a.altloc for a in lr if a.altloc not in ('','\0')))
            alt=alts[0] if alts else '\0'
            latoms=[a for a in lr if a.altloc in ('\0','',alt) and a.element.name not in ('H','D')]
            perchain=collections.Counter(); residues=collections.Counter(); hbonds=[]; halogens=[]
            for a in latoms:
                for mk in ns.find_atoms(a.pos,'\0',radius=cut):
                    cra=mk.to_cra(m)
                    if cra.residue.entity_type!=gemmi.EntityType.Polymer or cra.residue.name=='HOH': continue
                    p2=st.cell.find_nearest_pbc_position(a.pos,mk.pos,mk.image_idx)
                    d=a.pos.dist(p2)
                    if d>cut: continue
                    perchain[f'{cra.chain.name}@{mk.image_idx}']+=1
                    num=off.get((cra.chain.name,cra.residue.seqid.num))
                    if num: residues[num]+=1
                    if a.element.name in ('O','N') and cra.atom.element.name in ('O','N') and d<3.6:
                        hbonds.append((cra.chain.name,mk.image_idx,cra.residue.seqid.num,cra.atom.name,num,round(d,2)))
                    if a.element.name=='Cl' and cra.atom.element.name in ('O','N','S') and d<4.0:
                        halogens.append((cra.chain.name,mk.image_idx,cra.residue.seqid.num,cra.atom.name,num,round(d,2)))
            out.append({'chain':c.name,'seqid':lr.seqid.num,'natoms':len(latoms),'contacts':sum(perchain.values()),
                        'chains':dict(perchain),'residues':dict(residues),'hbonds':hbonds,'halogens':halogens,
                        'nbridging':sum(1 for v in perchain.values() if v>=10)})
    return out

print('=== tafamidis (3MI) contacts in crystallographic assemblies with PBC ===')
allres={}
for pdb in holo:
    st,m,off=assembly(pdb); lc=ligand_contacts(st,m,off)
    allres[pdb]={'ligands':lc,'resolution':resolution(pdb),'assembly_chains':[c.name for c in m]}
    print('\n',pdb,'resolution',resolution(pdb),'assembly',allres[pdb]['assembly_chains'],'deposited ligands',len(lc))
    for l in lc:
        print(' ligand',l['chain'],l['seqid'],'atoms',l['natoms'],'contacts',l['contacts'],'by (chain,image)',l['chains'],
              'bridging',l['nbridging'],'mature residues',sorted(l['residues']))
        print('  H-bonds',l['hbonds'][:8],'Cl...O/N/S',l['halogens'][:8])
json.dump(allres,open('/app/data/structure_sym3.json','w'),indent=1)
pocket=collections.Counter()
for d in allres.values():
    for l in d['ligands']:
        for r in l['residues']: pocket[r]+=1
cons=sorted([r for r,c in pocket.items() if c>=len(holo)*0.6])
print('\n=== consensus pocket residues (mature numbering) ===')
print(cons,{r:pocket[r] for r in cons})

# B factors
pocket=set(cons)
def bdata(pdb):
    st=gemmi.read_structure(f'{CIF}/{pdb}.cif'); off=offset_map(st[0]); vals=[]
    for c in st[0]:
        for r in c:
            if r.entity_type==gemmi.EntityType.Polymer:
                a=r.find_atom('CA','*')
                if a and (c.name,r.seqid.num) in off: vals.append((off[(c.name,r.seqid.num)],a.b_iso))
    if not vals: return None
    med=np.median([v[1] for v in vals]); pk=[v[1]/med for v in vals if v[0] in pocket]; rest=[v[1]/med for v in vals if v[0] not in pocket]
    return {'pdb':pdb,'res':resolution(pdb),'medianB':float(med),'pocket':float(np.mean(pk)) if pk else None,
            'rest':float(np.mean(rest)) if rest else None,'ratio':float(np.mean(pk)/np.mean(rest)) if pk and rest else None}
bap=[bdata(p) for p in apo]; bho=[bdata(p) for p in holo]
bap=[x for x in bap if x and x['ratio'] and x['res']]; bho=[x for x in bho if x and x['ratio'] and x['res']]
print('\n=== B-factor controls (each structure normalized by median CA B) ===')
print('apo n',len(bap),'res',min(x['res'] for x in bap),max(x['res'] for x in bap))
print('holo n',len(bho),'res',min(x['res'] for x in bho),max(x['res'] for x in bho))
for name,arr in [('apo',bap),('holo',bho)]:
    print(name,'mean pocket',round(np.mean([x['pocket'] for x in arr]),3),'mean rest',round(np.mean([x['rest'] for x in arr]),3),'median ratio',round(np.median([x['ratio'] for x in arr]),3))
mx=max(x['res'] for x in bho); sub=[x for x in bap if x['res']<=mx]
print('resolution-matched apo n',len(sub),'mean pocket',round(np.mean([x['pocket'] for x in sub]),3),'median ratio',round(np.median([x['ratio'] for x in sub]),3))
print('MWU holo<apo',mannwhitneyu([x['ratio'] for x in bho],[x['ratio'] for x in sub],alternative='less'))
df=pd.DataFrame([{'ratio':x['ratio'],'holo':1,'res':x['res']} for x in bho]+[{'ratio':x['ratio'],'holo':0,'res':x['res']} for x in sub])
fit=smf.ols('ratio ~ holo + res',data=df).fit()
print('OLS holo coef %.4f p=%.3g; res coef %.4f p=%.3g; R2=%.3f'%(fit.params['holo'],fit.pvalues['holo'],fit.params['res'],fit.pvalues['res'],fit.rsquared))
json.dump({'apo':bap,'holo':bho,'matched_apo':[x['pdb'] for x in sub],'pocket':cons},open('/app/data/bfactor3.json','w'),indent=1)
# validation
print('\n=== validation: ligand real-space correlation ===')
vres=[]
for pdb in holo:
    fn=f'{CIF}/{pdb}_validation.xml.gz'
    if not os.path.exists(fn): continue
    r=ET.parse(gzip.open(fn)).getroot(); lig=[]; prot=[]
    for e in r.iter('ModelledSubgroup'):
        a=e.attrib
        if 'rscc' not in a: continue
        (lig if a.get('resname')=='3MI' else prot).append(float(a['rscc']))
    if lig:
        vres.append({'pdb':pdb,'lig_rscc':lig,'protein_median_rscc':float(np.median(prot))})
        print(pdb,'n',len(lig),'ligand RSCC mean',round(np.mean(lig),3),'min',min(lig),'protein median',round(np.median(prot),3))
print('pooled ligand RSCC',round(np.mean([x for v in vres for x in v['lig_rscc']]),4),'n',sum(len(v['lig_rscc']) for v in vres))
json.dump(vres,open('/app/data/validation_rscc3.json','w'),indent=1)
