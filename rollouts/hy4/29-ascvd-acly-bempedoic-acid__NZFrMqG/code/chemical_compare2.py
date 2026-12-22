from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, DataStructs
import requests
M={}
for name,cid in [('parent',10472693),('bempedoyl_CoA',71462327)]:
 M[name]=Chem.SDMolSupplier(f'/app/data/chem/{cid}.sdf')[0]
for cc in ['A1JTY','W1K','COA']:
 d=requests.get(f'https://data.rcsb.org/rest/v1/core/chemcomp/{cc}').json(); smi=d['rcsb_chem_comp_descriptor'].get('SMILES_stereo') or d['rcsb_chem_comp_descriptor']['SMILES']; M[cc]=Chem.MolFromSmiles(smi)
F={n:Chem.rdMolDescriptors.GetMorganFingerprintAsBitVect(Chem.RemoveHs(m),2,nBits=2048) for n,m in M.items()}
print('Identity checks: parent vs A1JTY InChI',Chem.MolToInchi(M['parent'])==Chem.MolToInchi(M['A1JTY']),'Tanimoto',DataStructs.TanimotoSimilarity(F['parent'],F['A1JTY']))
print('Tanimoto matrix:')
for i,a in enumerate(M):
 print(a,[round(DataStructs.TanimotoSimilarity(F[a],F[b]),3) for b in M])
print('',list(M.keys()))
# CoA substructure in bempedoyl-CoA and W1K (use neutralized CoA skeleton)
coa=M['COA']
for n in ['bempedoyl_CoA','W1K','parent','A1JTY']:
 print('CoA substructure in',n,M[n].HasSubstructMatch(coa))
# bempedoic-acid carbon skeleton fragment: strip terminal carboxyl oxygens? Make query with RDKit SMARTS for dimethyl-hydroxy-diacid chain
q=Chem.MolFromSmarts('CC(C)(CCCCCC(O)CCCCCC(C)(C)C(=O)O)C(=O)O')
for n in M: print('parent neutral skeleton SMARTS in',n,M[n].HasSubstructMatch(q))
