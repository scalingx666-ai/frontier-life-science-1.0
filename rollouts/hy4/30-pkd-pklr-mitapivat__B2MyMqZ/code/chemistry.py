"""Verify that the PubChem mitapivat record and the RCSB WV2 ligand are the same molecule."""
import json, gemmi
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors, inchi

props=json.load(open('/app/data/mitapivat_properties.json'))['PropertyTable']['Properties'][0]
pub=Chem.SDMolSupplier('/app/data/mitapivat.sdf',removeHs=False)[0]
pub_noH=Chem.RemoveHs(pub)
print('PubChem CID',props['CID'],'name',props['IUPACName'])
print('SDF atoms / heavy',pub.GetNumAtoms(),pub_noH.GetNumAtoms())
print('SDF formula',rdMolDescriptors.CalcMolFormula(pub))
print('SDF InChIKey',inchi.MolToInchiKey(pub))
print('SDF canonical SMILES',Chem.MolToSmiles(pub_noH))
print('SDF MW %.3f logP %.2f TPSA %.1f HBD %d HBA %d rot %d rings %d'%(
    Descriptors.MolWt(pub),Descriptors.MolLogP(pub),Descriptors.TPSA(pub),
    rdMolDescriptors.CalcNumHBD(pub),rdMolDescriptors.CalcNumHBA(pub),
    rdMolDescriptors.CalcNumRotatableBonds(pub),rdMolDescriptors.CalcNumRings(pub)))

doc=gemmi.cif.read_file('/app/data/WV2.cif').sole_block()
atoms=doc.find('_chem_comp_atom.',['atom_id','type_symbol','charge'])
bonds=doc.find('_chem_comp_bond.',['atom_id_1','atom_id_2','value_order'])
rw=Chem.RWMol(); idx={}
for row in atoms:
    if str(row[1])=='H': continue
    a=Chem.Atom(str(row[1])); a.SetFormalCharge(int(str(row[2])))
    idx[str(row[0])]=rw.AddAtom(a)
for row in bonds:
    a,b,o=str(row[0]),str(row[1]),str(row[2])
    if a not in idx or b not in idx: continue
    typ={'SING':Chem.BondType.SINGLE,'DOUB':Chem.BondType.DOUBLE,'TRIP':Chem.BondType.TRIPLE,'AROM':Chem.BondType.AROMATIC}[o]
    rw.AddBond(idx[a],idx[b],typ)
lig=rw.GetMol(); Chem.SanitizeMol(lig)
print('\nWV2 CIF heavy atoms',lig.GetNumAtoms(),'bonds',lig.GetNumBonds())
print('WV2 formula',rdMolDescriptors.CalcMolFormula(lig))
print('WV2 InChIKey',inchi.MolToInchiKey(lig))
print('WV2 canonical SMILES',Chem.MolToSmiles(lig))
print('WV2 formula from CIF',list(doc.find_values('_chem_comp.formula'))[0],
      'weight',list(doc.find_values('_chem_comp.formula_weight'))[0])
print('WV2 InChIKey descriptor',list(doc.find_values('_pdbx_chem_comp_descriptor.descriptor'))[3] if False else
      [str(r[2]) for r in doc.find('_pdbx_chem_comp_descriptor.',['type','program','descriptor']) if str(r[0])=='InChIKey'])
print('\nIdentity checks:',
      'InChIKey SDF vs WV2 graph',inchi.MolToInchiKey(pub)==inchi.MolToInchiKey(lig),
      'InChIKey SDF vs CIF descriptor',inchi.MolToInchiKey(pub)=='XAYGBKHKBBXDAK-UHFFFAOYSA-N',
      'canonical SMILES match',Chem.MolToSmiles(pub_noH)==Chem.MolToSmiles(lig),
      'formula match',rdMolDescriptors.CalcMolFormula(pub).replace('H','H')==rdMolDescriptors.CalcMolFormula(lig),
      'graph match',pub_noH.HasSubstructMatch(lig) and lig.HasSubstructMatch(pub_noH))
out={'cid':props['CID'],'sdf_inchikey':inchi.MolToInchiKey(pub),'wv2_inchikey':inchi.MolToInchiKey(lig),
     'sdf_smiles':Chem.MolToSmiles(pub_noH),'wv2_smiles':Chem.MolToSmiles(lig),
     'formula':rdMolDescriptors.CalcMolFormula(lig),'mw':Descriptors.MolWt(lig),
     'logP':Descriptors.MolLogP(lig),'tpsa':Descriptors.TPSA(lig)}
json.dump(out,open('/app/data/chemistry.json','w'),indent=1)
