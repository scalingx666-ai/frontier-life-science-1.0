import sys
from pdbfixer import PDBFixer
from openmm.app import PDBFile
inp,out=sys.argv[1:]
fixer=PDBFixer(filename=inp)
fixer.findMissingResidues(); print('missing residues',fixer.missingResidues)
fixer.findNonstandardResidues(); print('nonstandard',fixer.nonstandardResidues)
fixer.findMissingAtoms(); print('missing atoms',fixer.missingAtoms,'missing terminals',fixer.missingTerminals)
fixer.addMissingAtoms(); fixer.addMissingHydrogens(7.4)
with open(out,'w') as f: PDBFile.writeFile(fixer.topology,fixer.positions,f)
print('wrote',out,'atoms',len(fixer.positions))
