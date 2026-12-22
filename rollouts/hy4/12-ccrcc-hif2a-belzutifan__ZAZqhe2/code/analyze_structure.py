from Bio.PDB import PDBParser, Superimposer
import numpy as np

parser = PDBParser(QUIET=True)
structures = {name: parser.get_structure(name, f'structures/{name}.pdb')[0] for name in ['7W80', '5UFP', '8CK3', '6D0C']}
chains = {'7W80': 'B', '5UFP': 'A', '8CK3': 'A', '6D0C': 'A'}


def ligand(structure, chain, excluded=('HOH', 'DMS')):
    return [residue for residue in structure[chain] if residue.id[0] != ' ' and residue.resname not in excluded][0]


def alpha_carbons(structure, chain, first=239, last=348):
    return {residue.id[1]: residue['CA'] for residue in structure[chain]
            if residue.id[0] == ' ' and first <= residue.id[1] <= last and 'CA' in residue}


ligands = {'7W80': ligand(structures['7W80'], 'B'),
           '5UFP': ligand(structures['5UFP'], 'A'),
           '8CK3': ligand(structures['8CK3'], 'A')}

print('=== C3.1 7W80 belzutifan coordinate model ===')
for name, molecule in ligands.items():
    print(name, 'ligand', molecule.resname, 'auth residue', molecule.id[1],
          'heavy atoms', len(list(molecule.get_atoms())),
          'occupancies', sorted(set(atom.occupancy for atom in molecule.get_atoms())),
          'mean B factor', round(np.mean([atom.bfactor for atom in molecule.get_atoms()]), 4))
belzutifan = ligands['7W80']
ligand_coordinates = np.array([atom.coord for atom in belzutifan.get_atoms()])
chain_b_protein_b = np.array([atom.bfactor for residue in structures['7W80']['B']
                              if residue.id[0] == ' ' for atom in residue.get_atoms()])
print('7W80 chain B protein mean B factor', round(chain_b_protein_b.mean(), 4))
contacts = {}
for residue in structures['7W80']['B']:
    if residue.id[0] != ' ':
        continue
    distances = [np.linalg.norm(ligand_coordinates - np.array(atom.coord), axis=1).min() for atom in residue.get_atoms()]
    minimum = min(distances)
    if minimum < 5.0:
        contacts[residue.id[1]] = (residue.resname, minimum)
print('residues within 4.0 A', len([value for value in contacts.values() if value[1] < 4.0]))
print('residues within 4.5 A', len([value for value in contacts.values() if value[1] < 4.5]))
for number, (residue_name, distance) in sorted(contacts.items()):
    print('contact', number, residue_name, 'minimum heavy-atom distance', round(distance, 4))
polar = []
for residue in structures['7W80']['B']:
    if residue.id[0] != ' ':
        continue
    for atom in residue.get_atoms():
        distances = np.linalg.norm(ligand_coordinates - np.array(atom.coord), axis=1)
        index = distances.argmin()
        distance = distances[index]
        ligand_atom = list(belzutifan.get_atoms())[index]
        if distance <= 3.5 and ((atom.element in 'NO' and ligand_atom.element in 'NOSF') or (ligand_atom.element in 'NO' and atom.element in 'NOSF')):
            polar.append((residue.id[1], residue.resname, atom.name, ligand_atom.name, round(distance, 3)))
print('polar heteroatom contacts <=3.5 A', len(polar))
for item in polar:
    print('polar contact', *item)

print('\n=== C3.2 ligand-contact sets in human PAS-B structures ===')
first_shell = {number for number, (name, distance) in contacts.items() if distance < 4.0}
for name in ['5UFP', '8CK3']:
    molecule = ligands[name]
    coordinates = np.array([atom.coord for atom in molecule.get_atoms()])
    human_contacts = {}
    for residue in structures[name]['A']:
        if residue.id[0] != ' ':
            continue
        minimum = min(np.linalg.norm(coordinates - np.array(atom.coord), axis=1).min() for atom in residue.get_atoms())
        if minimum < 4.0:
            human_contacts[residue.id[1]] = (residue.resname, minimum)
    print(name, 'human first shell', len(human_contacts), 'overlap with 7W80 first shell', len(first_shell & set(human_contacts)),
          '7W80 residues missing', sorted(first_shell - set(human_contacts)),
          'extra human residues', sorted(set(human_contacts) - first_shell))
    for number in sorted(set(human_contacts) - first_shell):
        print(' extra', number, human_contacts[number][0], round(human_contacts[number][1], 4))

print('\n=== C3.3 cross-structure C-alpha superpositions and ligand overlap ===')
for name in ['5UFP', '8CK3', '6D0C']:
    mobile = alpha_carbons(structures['7W80'], 'B')
    target = alpha_carbons(structures[name], 'A')
    common = sorted(set(mobile) & set(target))
    superimposer = Superimposer()
    superimposer.set_atoms([target[number] for number in common], [mobile[number] for number in common])
    rotation, translation = superimposer.rotran

    def transform(point):
        coordinate = point.coord if hasattr(point, 'coord') else point
        return np.dot(coordinate, rotation) + translation

    pocket = [number for number in common if any(abs(number - contact) <= 6 for contact in first_shell)]
    pocket_rmsd = np.sqrt(np.mean([np.sum((transform(mobile[number]) - np.array(target[number].coord)) ** 2) for number in pocket]))
    transformed_ligand = np.array([transform(atom) for atom in belzutifan.get_atoms()])
    centroid = transformed_ligand.mean(axis=0)
    print('superposition 7W80 to', name, 'common CA atoms', len(common),
          'CA RMSD', round(superimposer.rms, 4), 'pocket-neighborhood CA RMSD', round(pocket_rmsd, 4))
    if name in ligands:
        other = np.array([atom.coord for atom in ligands[name].get_atoms()])
        distance_matrix = np.linalg.norm(transformed_ligand[:, None, :] - other[None, :, :], axis=2)
        print(' ligand centroid distance', round(np.linalg.norm(centroid - other.mean(axis=0)), 4),
              'fraction of transformed 72Q atoms within 2.5 A of human ligand', round((distance_matrix.min(axis=1) <= 2.5).mean(), 4))

print('\n=== C3.4 distances at engineered and genotype-marked residues ===')
for name in ['7W80', '5UFP']:
    molecule = ligands[name]
    coordinates = np.array([atom.coord for atom in molecule.get_atoms()])
    chain = chains[name]
    for number in [247, 323]:
        matches = [residue for residue in structures[name][chain] if residue.id[0] == ' ' and residue.id[1] == number]
        if not matches:
            print(name, number, 'not modeled')
            continue
        residue = matches[0]
        distances = [(np.linalg.norm(coordinates - np.array(atom.coord), axis=1).min(), atom.name) for atom in residue.get_atoms()]
        minimum, atom_name = min(distances)
        nearest_index = np.linalg.norm(coordinates - np.array(residue[atom_name].coord), axis=1).argmin()
        ligand_atom = list(molecule.get_atoms())[nearest_index]
        print(name, number, residue.resname, 'closest ligand atom distance', round(minimum, 4), 'protein atom', atom_name, 'ligand atom', ligand_atom.name, 'ligand element', ligand_atom.element)
