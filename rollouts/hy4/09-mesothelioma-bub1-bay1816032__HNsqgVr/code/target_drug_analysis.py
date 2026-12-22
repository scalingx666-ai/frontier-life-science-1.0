import json, math, numpy as np, gemmi
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from Bio.PDB import PDBParser, Superimposer

OUT={}
# 1. PubChem identity
pubchem=json.load(open('pubchem_identity.json'))['PropertyTable']['Properties'][0] if __import__('os').path.exists('pubchem_identity.json') else None
if pubchem is None:
 import urllib.request
 pubchem=json.load(urllib.request.urlopen('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/BAY-1816032/property/Title,CanonicalSMILES,IsomericSMILES,InChI,InChIKey,MolecularFormula,MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,RotatableBondCount/JSON'))['PropertyTable']['Properties'][0]
 json.dump({'PropertyTable':{'Properties':[pubchem]}},open('pubchem_identity.json','w'),indent=2)
p=Chem.MolFromSmiles(pubchem['SMILES'])
OUT['pubchem']={'CID':pubchem['CID'],'formula':pubchem['MolecularFormula'],'MW':pubchem['MolecularWeight'],'InChIKey':pubchem['InChIKey'],'rdkit_InChIKey':Chem.MolToInchiKey(p),'rdkit_formula':rdMolDescriptors.CalcMolFormula(p)}

# 2. Build chemical graph from the PDB chemical-component dictionary
block=gemmi.cif.read_file('CVQ.cif').sole_block()
atom_table=block.find('_chem_comp_atom.',['atom_id','type_symbol','charge','pdbx_aromatic_flag','model_Cartn_x','model_Cartn_y','model_Cartn_z'])
bond_table=block.find('_chem_comp_bond.',['atom_id_1','atom_id_2','value_order','pdbx_aromatic_flag'])
rw=Chem.RWMol(); idx={}
for row in atom_table:
 name=row[0]; el=row[1]; charge=int(row[2]); arom=row[3]=='Y'
 if el=='H': continue
 a=Chem.Atom(el); a.SetFormalCharge(charge); a.SetIsAromatic(arom); a.SetProp('name',name)
 idx[name]=rw.AddAtom(a)
for row in bond_table:
 a,b,order,arom=row[0],row[1],row[2],row[3]
 if a in idx and b in idx:
  bt=Chem.BondType.AROMATIC if arom=='Y' else (Chem.BondType.DOUBLE if order=='DOUB' else Chem.BondType.SINGLE)
  rw.AddBond(idx[a],idx[b],bt)
lig=rw.GetMol()
Chem.SanitizeMol(lig)
OUT['CVQ']={'formula':rdMolDescriptors.CalcMolFormula(lig),'MW':Descriptors.MolWt(lig),'InChIKey':Chem.MolToInchiKey(lig),
            'canonical_smiles':Chem.MolToSmiles(lig),'n_heavy':lig.GetNumHeavyAtoms()}
OUT['identity_match']={'formula':OUT['CVQ']['formula']==OUT['pubchem']['formula'],
 'InChIKey':OUT['CVQ']['InChIKey']==OUT['pubchem']['InChIKey'],
 'canonical_smiles':OUT['CVQ']['canonical_smiles']==Chem.MolToSmiles(p)}

# 3. Parse coordinate records
def atoms(pdbfile):
 d=[]
 for line in open(pdbfile):
  if line.startswith(('ATOM  ','HETATM')):
   rec=line[:6].strip(); name=line[12:16].strip(); alt=line[16]; res=line[17:20].strip(); chain=line[21]; num=int(line[22:26]);
   xyz=np.array([float(line[30+8*i:38+8*i]) for i in range(3)]); occ=float(line[54:60]); b=float(line[60:66]); el=line[76:78].strip()
   if alt not in (' ','A'): continue
   d.append(dict(rec=rec,name=name,res=res,chain=chain,num=num,xyz=xyz,occ=occ,b=b,el=el))
 return d
A=atoms('6F7B.pdb'); B=atoms('5DMZ.pdb')
cvq=[a for a in A if a['res']=='CVQ']; adp=[a for a in B if a['res']=='ADP' and a['chain']=='A']
prot=[a for a in A if a['rec']=='ATOM' and a['el']!='H']
xyzp=np.array([a['xyz'] for a in prot]); xyzl=np.array([a['xyz'] for a in cvq])
D=np.linalg.norm(xyzl[:,None,:]-xyzp[None,:,:],axis=2)
contacts=[]
for i,j in zip(*np.where(D<4.0)):
 contacts.append((cvq[i]['name'],prot[j]['res'],prot[j]['num'],prot[j]['name'],float(D[i,j]),cvq[i]['el'],prot[j]['el']))
contacts=sorted(contacts,key=lambda x:x[4])
res4=sorted(set((c[1],c[2]) for c in contacts))
polar=[c for c in contacts if c[5] in ('N','O') and c[6] in ('N','O') and c[4]<3.5]
OUT['structure']={'pdb':'6F7B','resolution_A':2.0,'uniprot':'O43683','auth_range':[726,1085],
 'ligand_res':'CVQ A1101','n_ligand_heavy_atoms':len(cvq),'occupancy':sorted(set(a['occ'] for a in cvq)),
 'ligand_B_mean':float(np.mean([a['b'] for a in cvq])),'ligand_B_range':[float(np.min([a['b'] for a in cvq])),float(np.max([a['b'] for a in cvq]))],
 'protein_B_mean':float(np.mean([a['b'] for a in prot])),
 'n_protein_atoms_within_4A':len(contacts),'n_residues_within_4A':len(res4),'residues_within_4A':res4,
 'contacts':contacts,'short_polar_contacts':polar}

# 4. Superpose ADP-bound 5DMZ chain A onto 6F7B chain A on shared C-alpha atoms
parser=PDBParser(QUIET=True)
s1=parser.get_structure('a','6F7B.pdb')[0]; s2=parser.get_structure('b','5DMZ.pdb')[0]
ca1={r.id[1]:r['CA'] for r in s1['A'] if 'CA' in r and r.id[0]==' '}
ca2={r.id[1]:r['CA'] for r in s2['A'] if 'CA' in r and r.id[0]==' '}
keys=sorted(set(ca1)&set(ca2)); fixed=[ca1[k] for k in keys]; moving=[ca2[k] for k in keys]
sup=Superimposer(); sup.set_atoms(fixed,moving); sup.apply(s2['A'])
OUT['superposition']={'n_CA':len(keys),'CA_RMSD_A':float(sup.rms)}
# transformed ADP atoms
rot,tran=sup.rotran
adp_xyz=np.array([np.array(a['xyz']).dot(rot)+tran for a in adp])
cvl=np.array([a['xyz'] for a in cvq])
DD=np.linalg.norm(cvl[:,None,:]-adp_xyz[None,:,:],axis=2)
# ADP pocket residues in 5DMZ chain A
protB=[a for a in B if a['rec']=='ATOM' and a['chain']=='A' and a['el']!='H']
xyzB=np.array([a['xyz'].dot(rot)+tran for a in protB])
DB=np.linalg.norm(np.array([a['xyz'] for a in adp])[:,None,:]-np.array([a['xyz'] for a in protB])[None,:,:],axis=2)
adpres=sorted(set((protB[j]['res'],protB[j]['num']) for i,j in zip(*np.where(DB<4.0))))
cvqres=set(res4)
OUT['ADP_overlap']={'reference':'5DMZ chain A ADP1101','n_ADP_heavy_atoms':len(adp),
 'centroid_distance_A':float(np.linalg.norm(cvl.mean(0)-adp_xyz.mean(0))),
 'minimum_atom_distance_A':float(DD.min()),'mean_nearest_CVQ_to_ADP_A':float(np.mean(DD.min(1))),
 'n_CVQ_atoms_within_2A_of_ADP':int(np.sum(DD.min(1)<2.0)),'n_CVQ_atoms_within_3A_of_ADP':int(np.sum(DD.min(1)<3.0)),
 'ADP_contact_residues':adpres,'CVQ_contact_residues':sorted(cvqres),
 'intersection':sorted(cvqres & set(adpres)),'union':len(cvqres|set(adpres)),
 'contact_residue_Jaccard':float(len(cvqres&set(adpres))/len(cvqres|set(adpres)))}

# 5. PubChem BioAssay rows
import pandas as pd, os
assays={}
for aid in [2041397,2056821,2056822,2056823,2056824,2039605,2041239,2039604]:
 fn=f'assay_{aid}.csv'
 if not os.path.exists(fn):
  import urllib.request; urllib.request.urlretrieve(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/CSV',fn)
 df=pd.read_csv(fn,comment='#')
 rows=df[pd.to_numeric(df['PUBCHEM_CID'],errors='coerce')==118958833]
 row=rows.iloc[0]
 assays[aid]={'outcome':row['PUBCHEM_ACTIVITY_OUTCOME'],'standard_type':row['Standard Type'],
   'relation':row['Standard Relation'],'standard_value':float(row['PubChem Standard Value']),
   'original_value':float(row['Standard Value']),'units':row['Standard Units'],
   'name':json.load(open(f'assay_{aid}_desc.json'))['PC_AssayContainer'][0]['assay']['descr']['name']}
OUT['assays']=assays
# selectivity panel counts from compound assay summary
summ=pd.read_csv('pubchem_assays.csv')
pan=summ[summ['Assay Name'].fillna('').str.contains('DiscoveRx kinase panel',case=False)]
OUT['kinase_panel_counts']=pan['Activity Outcome'].value_counts().to_dict()
OUT['non_BUB1_active_records']=summ[(summ['Activity Outcome']=='Active') & (summ['Target Accession']!='O43683')][['AID','Target Accession','Activity Value [uM]','Activity Name','Assay Name']].to_dict('records')
json.dump(OUT,open('target_drug_results.json','w'),indent=2)
# human-readable summary
print(json.dumps({k:OUT[k] for k in ['pubchem','CVQ','identity_match','superposition','ADP_overlap','assays','kinase_panel_counts','non_BUB1_active_records']},indent=2))
print('\nSTRUCTURE')
for k,v in OUT['structure'].items():
 if k not in ('contacts','residues_within_4A','short_polar_contacts'): print(k,v)
print('\nALL SHORT POLAR CONTACTS (<3.5 A)')
for c in polar: print(c)
print('\nFIRST 25 CONTACTS')
for c in contacts[:25]: print(c)
