import json,gemmi
j=json.load(open('/app/data/CTSS_P25774.json'))
seq=j['sequence']['value']; active=[f['location']['start']['value'] for f in j['features'] if f['type']=='Active site']; prop=[f['location'] for f in j['features'] if f['type']=='Propeptide'][0]
print('UniProt',j['primaryAccession'],j['uniProtkbId'],'length',len(seq),'propeptide',prop,'active site positions',active,'residues',[seq[i-1] for i in active])
offset=prop['end']['value']; print('mature numbering = UniProt -',offset,[(i-offset,seq[i-1]) for i in active])
for pdb in ['4P6G','6YYO','2R9M']:
 st=gemmi.read_structure(f'/app/data/pdb/{pdb}.cif');st.setup_entities()
 for ch in st[0]:
  found=[(r.seqid.num,r.name) for r in ch.get_polymer() if r.seqid.num in [25,164,184]]
  if found: print(pdb,'chain',ch.name,'auth catalytic residues',found);break
