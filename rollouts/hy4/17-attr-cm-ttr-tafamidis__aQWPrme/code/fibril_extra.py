import gemmi,json,numpy as np
CIF='/app/data/cif'
UNIPROT='MASHRLLLLCLAGLVFVSEAGPTGTGESKCPLMVKVLDAVRGSPAINVAVHVFRKAADDTWEPFASGKTSESGELHGLTTEEEFVEGIYKVEIDTKSYWKALGISPFHEHAEVVFTANDSGPRRYTIAALLSPYSYSTTAVVTNPKE'
def mature_map(pdb,st):
    b=gemmi.cif.read_file(f'{CIF}/{pdb}.cif').sole_block()
    seq=gemmi.cif.as_string(list(b.find_values('_entity_poly.pdbx_seq_one_letter_code_can'))[0]).replace('\n','').replace(' ','')
    pos=UNIPROT.find(seq[:30]);return {(c.name,r.seqid.num):pos+r.label_seq-20 for c in st[0] for r in c if r.entity_type==gemmi.EntityType.Polymer and r.label_seq and r.find_atom('CA','*')}
def ca_one(c,off):return {off[(c.name,r.seqid.num)]:r.find_atom('CA','*').pos.tolist() for r in c if r.entity_type==gemmi.EntityType.Polymer and (c.name,r.seqid.num) in off and r.find_atom('CA','*')}
def contacts(M,cut=8):
    keys=sorted(M);P=np.array([M[k] for k in keys]);d=np.linalg.norm(P[:,None,:]-P[None,:,:],axis=2)
    return {(keys[i],keys[j]) for i in range(len(keys)) for j in range(i+4,len(keys)) if d[i,j]<cut}
st=gemmi.read_structure(f'{CIF}/1DVQ.cif');off=mature_map('1DVQ',st);R=ca_one(st[0]['A'],off);C=contacts(R)
print('=== intrachain native monomer fold vs fibril chain ===')
print('native chain A residues',len(R),'long-range intrachain contacts',len(C))
out=[]
for pdb in ['8E7D','8E7H','8G9R','8GBR','8ADE','8E7E','8E7J','9NNN','8PKE','8PKF','8PKG','6SDZ']:
 s=gemmi.read_structure(f'{CIF}/{pdb}.cif');o=mature_map(pdb,s)
 c=max(s[0],key=lambda c:sum(1 for r in c if r.entity_type==gemmi.EntityType.Polymer))
 F=ca_one(c,o);CF=contacts(F);common=sorted(set(F)&set(R));ov=len(C&CF);jac=len(C&CF)/len(C|CF)
 P=np.array([F[k] for k in common]);Q=np.array([R[k] for k in common]);Pc=P-P.mean(0);Qc=Q-Q.mean(0);U,S,Vt=np.linalg.svd(Pc.T@Qc);Rot=U@np.diag([1,1,np.sign(np.linalg.det(U@Vt))])@Vt
 rms=float(np.sqrt(((Pc@Rot-Qc)**2).sum()/len(P)))
 out.append((pdb,len(common),len(CF),ov,round(ov/len(C),3),round(jac,3),round(rms,2)))
 print(pdb,'common',len(common),'fibril contacts',len(CF),'native retained',ov,'/',len(C),'frac',round(ov/len(C),3),'Jaccard',round(jac,3),'RMSD',round(rms,2))
json.dump({'native_intrachain':len(C),'rows':out},open('/app/data/fibril_intrachain_compare.json','w'),indent=1)
# strand orientation relative to z axis for heart-derived wild-type fibril 8E7D
print('\n=== strand orientation (8E7D, 8PKG) ===')
for pdb in ['8E7D','8PKG']:
 s=gemmi.read_structure(f'{CIF}/{pdb}.cif');o=mature_map(pdb,s)
 ang=[]
 for c in s[0]:
  F=ca_one(c,o); ks=sorted(F)
  for i in range(len(ks)-3):
   if ks[i+3]-ks[i]!=3:continue
   v=np.array(F[ks[i+3]])-np.array(F[ks[i]])
   if np.linalg.norm(v)>0:ang.append(np.degrees(np.arccos(abs(v[2])/np.linalg.norm(v))))
 print(pdb,'n strand 4-mers',len(ang),'median angle to fibril axis',round(np.median(ang),1),'fraction >60deg',round(np.mean(np.array(ang)>60),3))
