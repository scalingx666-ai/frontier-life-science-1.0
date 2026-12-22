from rdkit import Chem
from rdkit.Chem import inchi, rdMolDescriptors
import json,requests
sdf='/app/data/tafamidis.sdf'
m=Chem.SDMolSupplier(sdf,removeHs=False)[0]
ccd=json.load(open('/app/data/3MI.json'))['rcsb_chem_comp_descriptor']['SMILES']
mc=Chem.MolFromSmiles(ccd)
pub=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/11001318/property/MolecularFormula,CanonicalSMILES,InChIKey/JSON',timeout=30).json()['PropertyTable']['Properties'][0]
print('=== raw chemical identity ===')
print('PubChem CID',pub['CID'],'formula',pub['MolecularFormula'],'InChIKey',pub['InChIKey'])
print('PubChem SDF formula',rdMolDescriptors.CalcMolFormula(m),'atoms',m.GetNumAtoms(),'InChIKey',inchi.MolToInchiKey(m))
print('PDB CCD 3MI SMILES',ccd,'formula',rdMolDescriptors.CalcMolFormula(mc),'InChIKey',inchi.MolToInchiKey(mc))
print('PubChem==CCD InChIKey',inchi.MolToInchiKey(m)==inchi.MolToInchiKey(mc)==pub['InChIKey'])
print('PubChem==CCD canonical SMILES',Chem.MolToSmiles(m)==Chem.MolToSmiles(mc))
