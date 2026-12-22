import gemmi, numpy as np, requests, io, json
from Bio import SeqIO
from Bio.Align import PairwiseAligner
D='/app/analysis/data'
s2=str(next(SeqIO.parse(io.StringIO(requests.get('https://rest.uniprot.org/uniprotkb/P31639.fasta').text),'fasta')).seq)
s1=str(next(SeqIO.parse(io.StringIO(requests.get('https://rest.uniprot.org/uniprotkb/P13866.fasta').text),'fasta')).seq)
al=PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-8,extend_gap_score=-0.5).align(s2,s1)[0]
m21={};m12={}
for (a,b),(c,d) in zip(*al.aligned):
 for o in range(b-a):
  m21[a+o+1]=c+o+1;m12[c+o+1]=a+o+1

def coords(p):
 st=gemmi.read_structure(f'{D}/{p}.cif.gz');st.setup_entities()
 ca={};lig={};prot=[]
 for ch in st[0]:
  if ch.name not in ('A','B'):continue
  for r in ch:
   for at in r:
    pos=np.array([at.pos.x,at.pos.y,at.pos.z]);el=at.element.name.upper()
    if r.het_flag=='H':lig.setdefault(r.name,[]).append((at.name,pos))
    else:
     prot.append((ch.name,r.name,r.seqid.num,at.name,pos))
     if ch.name=='A' and at.name=='CA':ca[r.seqid.num]=pos
 return ca,lig,prot
C8,L8,P8=coords('8HEZ');C1,L1,P1=coords('7WMV');CS,LS,PS=coords('7YNI')
# Kabsch: map 7WMV (Y) to 8HEZ (X) using sequence-equivalent CAs
pairs=[(m12[k],k) for k in C1 if k in m12 and m12[k] in C8]
X=np.array([C8[i] for i,j in pairs]);Y=np.array([C1[j] for i,j in pairs])
xc,yc=X.mean(0),Y.mean(0);U,S,Vt=np.linalg.svd((Y-yc).T@(X-xc));det=np.linalg.det(U@Vt);R=U@np.diag([1,1,det])@Vt
rms=np.sqrt(np.mean(np.sum(((Y-yc)@R+xc-X)**2,axis=1)))
print('matched CAs',len(pairs),'superposition RMSD',round(rms,2),'A')
tr=lambda v:(v-yc)@R+xc
lev=np.array([x[1] for x in L8['LE6']]);lx=np.array([tr(x[1]) for x in L1['1YI']]);sub=np.array([tr(x[1]) for x in LS['KQC']])
print('LE6 centroid',np.round(lev.mean(0),1),'LX2761 centroid(aligned)',np.round(lx.mean(0),1),'separation',round(np.linalg.norm(lev.mean(0)-lx.mean(0)),2))
print('min LE6-LX2761 atom dist',round(np.min(np.linalg.norm(lev[:,None]-lx[None],axis=2)),2),'A')
# Measured contacts in experimental SGLT1 structure
def contact_res(ligarr,prot,cut=4.0):
 A=np.array([x[4] for x in prot]);dm=np.linalg.norm(ligarr[:,None,:]-A[None,:,:],axis=2)
 out={}
 for i,j in zip(*np.where(dm<=cut)):
  key=(prot[j][1],prot[j][2]);out[key]=min(out.get(key,99),float(dm[i,j]))
 return out
c1=contact_res(np.array([x[1] for x in L1['1YI']]),P1,4.0)
cs=contact_res(np.array([x[1] for x in LS['KQC']]),PS,4.0)
c8=json.load(open('/app/analysis/LE6_contacts_5A.json'));c8r={}
for x in c8:
 if x['dist']<=4.0:c8r[(x['res'],x['seq'])]=min(c8r.get((x['res'],x['seq']),99),x['dist'])
print('\n7WMV LX2761 <=4A measured contacts (SGLT1 -> corresponding SGLT2 residue):')
for k,v in sorted(c1.items(),key=lambda z:z[0][1]): print(k[0]+str(k[1]),round(v,2),'->',m12.get(k[1],'gap'))
mapped1={m12[k[1]] for k in c1 if k[1] in m12}
c8n={k[1] for k in c8r}
print('\nSGLT2 LE6 <=4A residues',len(c8n),'SGLT1 LX2761 <=4A residues',len(c1),'LX2761 mapped-to-SGLT2',len(mapped1),'overlap with LE6 set',len(mapped1&c8n))
print('overlap',sorted(mapped1&c8n))
print('LE6-only',sorted(c8n-mapped1));print('LX2761-only (mapped)',sorted(mapped1-c8n))
# Cross-structure projection: residues of aligned SGLT1 protein near 8HEZ LE6 (NOT a docking calculation)
A1=np.array([tr(x[4]) for x in P1]);dm=np.linalg.norm(lev[:,None,:]-A1[None,:,:],axis=2);proj={}
for i,j in zip(*np.where(dm<=4.0)):
 key=(P1[j][1],P1[j][2]);proj[key]=min(proj.get(key,99),float(dm[i,j]))
print('\nSGLT1 atoms within 4 A of superimposed SGLT2 LE6 coordinates (structural projection only):')
for k,v in sorted(proj.items(),key=lambda z:z[1]):print(k[0]+str(k[1]),round(v,2),'->SGLT2',m12.get(k[1],'gap'))
