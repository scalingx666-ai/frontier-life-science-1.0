import requests
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

components = ['72Q', '86D', 'UXU', 'UY3', 'UYF', 'FO7', 'FOJ', 'FOV', 'UKJ', 'ULG', 'ULD', 'ULS', 'ULM', '43L', '0X3']
generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fingerprints = {}
print('=== C5.1 chemical components and stereochemical SMILES ===')
print('fingerprint: ECFP4/Morgan radius=2 fpSize=2048')
for component in components:
    payload = requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/' + component, timeout=30).json()
    descriptor = payload.get('rcsb_chem_comp_descriptor', {})
    smiles = descriptor.get('SMILES_stereo') or descriptor.get('SMILES')
    molecule = Chem.MolFromSmiles(smiles) if smiles else None
    if molecule:
        fingerprints[component] = generator.GetFingerprint(molecule)
    print(component, 'formula', payload.get('chem_comp', {}).get('formula'), 'InChIKey', descriptor.get('InChIKey'), 'SMILES', smiles)
print('\n=== C5.2 ECFP4/Morgan Tanimoto similarity to belzutifan 72Q ===')
reference = fingerprints['72Q']
for component, fingerprint in fingerprints.items():
    if component != '72Q':
        print(component, round(DataStructs.TanimotoSimilarity(reference, fingerprint), 4))
