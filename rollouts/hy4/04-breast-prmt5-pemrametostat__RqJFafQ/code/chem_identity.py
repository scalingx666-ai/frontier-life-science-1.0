from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
import gemmi, json
m=Chem.SDMolSupplier('/app/data/chem/pemrametostat_CID90241742_2d.sdf',removeHs=False)[0]
print('PubChem SDF parsed',m is not None,'formula',rdMolDescriptors.CalcMolFormula(m),'MW',Descriptors.MolWt(m))
print('canonical SMILES',Chem.MolToSmiles(Chem.RemoveHs(m),isomericSmiles=True))
print('InChIKey',Chem.MolToInchiKey(Chem.RemoveHs(m)))
b=gemmi.cif.read('/app/data/pdb/A1BLM.cif').sole_block()
print('CCD comp',b.find_value('_chem_comp.id'),'name',b.find_value('_chem_comp.name'))
print('CCD formula',b.find_value('_chem_comp.formula'),'synonyms',b.find_value('_chem_comp.pdbx_synonyms'))
tab=b.find('_pdbx_chem_comp_descriptor.',['type','descriptor'])
rows=list(tab)
ccd_key=[str(row[1]) for row in rows if row[0]=='InChIKey'][0]
ccd_inchi=[str(row[1]) for row in rows if row[0]=='InChI'][0]
print('CCD InChIKey',ccd_key)
print('CCD InChI',ccd_inchi)
ccd_smi=[str(row[1]).strip('"') for row in rows if row[0]=='SMILES_CANONICAL'][0]
print('CCD canonical SMILES (CACTVS)',ccd_smi)
print('RDKit canonical of CCD SMILES',Chem.MolToSmiles(Chem.MolFromSmiles(ccd_smi),isomericSmiles=True))
print('InChIKey match',Chem.MolToInchiKey(Chem.RemoveHs(m))==ccd_key)
