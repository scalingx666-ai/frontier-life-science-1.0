import json
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, DataStructs
p=json.load(open('/app/analysis/pubchem_deucravacitinib_properties.json'))['PropertyTable']['Properties'][0]
c=json.load(open('/app/analysis/rcsb_LB7.json'))['rcsb_chem_comp_descriptor']
drug=Chem.MolFromSmiles(p['SMILES']); lig=Chem.MolFromSmiles(c['SMILES'])
for a in drug.GetAtoms(): a.SetIsotope(0)
deiso=Chem.MolToSmiles(Chem.RemoveHs(drug)); lb7=Chem.MolToSmiles(lig)
fp1=Chem.rdMolDescriptors.GetMorganFingerprintAsBitVect(Chem.RemoveHs(drug),2,2048)
fp2=Chem.rdMolDescriptors.GetMorganFingerprintAsBitVect(lig,2,2048)
inch_drug=p['InChI']; inch_lig=c['InChI']
print('PubChem CID',p['CID'],'formula',p['MolecularFormula'],'MW',p['MolecularWeight'],'InChIKey',p['InChIKey'])
print('LB7 formula',json.load(open('/app/analysis/rcsb_LB7.json'))['chem_comp']['formula'],'MW',json.load(open('/app/analysis/rcsb_LB7.json'))['chem_comp']['formula_weight'],'InChIKey',c['InChIKey'])
print('drug isotope layer',inch_drug.split('/i')[-1])
print('nonisotopic InChI identical',inch_drug.split('/i')[0]==inch_lig)
print('canonical SMILES after isotope removal',deiso)
print('LB7 canonical SMILES',lb7)
print('canonical SMILES identical',deiso==lb7)
print('Morgan Tanimoto',DataStructs.TanimotoSimilarity(fp1,fp2))
print('drug heavy atoms',drug.GetNumHeavyAtoms(),'LB7 heavy atoms',lig.GetNumHeavyAtoms())
