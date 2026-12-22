import numpy as np,pandas as pd,collections,json
lines=open('/app/data/7D76.pdb').readlines()
lig=[x for x in lines if x.startswith('HETATM') and x[17:20]=='GXR']
prot=[x for x in lines if x.startswith('ATOM') and x[21]=='R' and x[12:16].strip() not in ('',) ]
other=[x for x in lines if x.startswith('ATOM') and x[21] in ('A','B','G')]
def xyz(x): return np.array([float(x[30:38]),float(x[38:46]),float(x[46:54])])
L=np.array([xyz(x) for x in lig]); P=np.array([xyz(x) for x in prot]); O=np.array([xyz(x) for x in other])
dR=np.sqrt(((L[:,None,:]-P[None,:,:])**2).sum(2)); dO=np.sqrt(((L[:,None,:]-O[None,:,:])**2).sum(2))
print('ligand atoms',len(L),'GPR97 chain R protein atoms',len(P),'G-protein atoms',len(O))
print('min distance to GPR97',dR.min(),'to other chains',dO.min())
contacts={}
for i,j in zip(*np.where(dR<4.0)):
 aa=prot[j]; key=(aa[22:27].strip(),aa[17:20].strip(),aa[12:16].strip())
 contacts[key]=min(contacts.get(key,99),float(dR[i,j]))
print('residues within 4A',len(contacts))
for k,v in sorted(contacts.items(),key=lambda x:x[1]): print(k,round(v,2))
print('contacts <4A',int((dR<4.0).sum()),'<4.5A',int((dR<4.5).sum()))
json.dump({'min_distance_GPR97':float(dR.min()),'min_distance_other_chains':float(dO.min()),'n_residue_contacts_4A':len(contacts),'n_atom_contacts_4A':int((dR<4.0).sum()),'residues':[{'chain_resnum_resname_atom':'_'.join(k),'distance':v} for k,v in sorted(contacts.items(),key=lambda x:x[1])]},open('7D76_contacts.json','w'),indent=1)
