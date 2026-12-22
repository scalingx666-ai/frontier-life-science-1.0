"""Gaussian-network-model (GNM) calculation of ligand-induced rigidity in a PKLR dimer."""
import json, numpy as np, gemmi
from struct_utils import structure_context
p='9WDT'
c=structure_context(f'/app/data/cif/{p}.cif'); st=c['structure'][0]
nodes=[]; pos=[]
for ch in st:
    for r in ch:
        if r.entity_type!=gemmi.EntityType.Polymer: continue
        rn=c['refnum'](ch.name,r.seqid.num)
        a=next((a for a in r if a.name=='CA'),None)
        if rn is None or a is None: continue
        nodes.append((ch.name,int(rn))); pos.append(np.array(a.pos.tolist()))
pos=np.array(pos); n_pro=len(nodes)
lig_nodes=[]; lig_pos=[]
for ch in st:
    for r in ch:
        if r.name!='WV2': continue
        for a in r:
            if a.element.name in ('H','D'): continue
            lig_nodes.append((ch.name,r.seqid.num,a.name)); lig_pos.append(np.array(a.pos.tolist()))
lig_pos=np.array(lig_pos); allpos=np.vstack([pos,lig_pos]); N=len(allpos)
D=np.sqrt(((allpos[:,None,:]-allpos[None,:,:])**2).sum(2))
idx={nd:i for i,nd in enumerate(nodes)}
UNIPROT=json.load(open('/app/data/P30613.json'))
BS=sorted({q for f in UNIPROT['features'] if f['type']=='Binding site'
           for q in range(f['location']['start']['value'],f['location']['end']['value']+1)})
POCKET={69,70,73,354,357,358,361,396,397,431,432,433,434,436,437,440,398}
ACTIVE=[q for q in BS if q<400]; FBP=[q for q in BS if q>=400]
def msf(K):
    vals,vecs=np.linalg.eigh(K)
    keep=vals>1e-6
    inv=(vecs[:,keep]/vals[keep])@vecs[:,keep].T
    return np.diag(inv)
def build(k_lig=1.0,cut_lig=8.0,cut_pro=12.0):
    K=np.zeros((N,N))
    def spring(i,j,k):
        K[i,j]=K[j,i]=-k
    for i in range(n_pro):
        for j in range(i+1,n_pro):
            if D[i,j]<cut_pro: spring(i,j,1.0)
    n_contact=0
    for i in range(n_pro,N):
        for j in range(i+1,N):
            if D[i,j]<2.0: spring(i,j,1.0)
    for i in range(n_pro):
        for j in range(n_pro,N):
            if D[i,j]<cut_lig: spring(i,j,k_lig); n_contact+=1
    np.fill_diagonal(K,-K.sum(1))
    return K,n_contact
# apo: protein-only GNM
Kp,_=build(k_lig=0)
f_apo=msf(Kp)
def ratios(f_lig):
    def group(reslist):
        ii=[idx[nd] for nd in nodes if nd[1] in reslist]
        return np.mean(f_lig[ii])/np.mean(f_apo[ii]),len(ii)
    return {name:group(res)[0] for name,res in [('pocket',POCKET),('active',ACTIVE),('fbp_site',FBP),('all',set(range(1,575)))]}
print('9WDT GNM: protein CA',n_pro,'ligand heavy atoms',N-n_pro,'ligands',len({(x[0],x[1]) for x in lig_nodes}))
print('apo springs',int((Kp<0).sum()/2))
print('k_lig cut_lig ligand_springs pocket active fbp_site all')
rows=[]
for k_lig in [0.5,1.0,2.0]:
    for cut_lig in [6.0,8.0,10.0]:
        K,nc=build(k_lig,cut_lig)
        r=ratios(msf(K))
        print('%.1f %.1f %4d %.4f %.4f %.4f %.4f'%(k_lig,cut_lig,nc,r['pocket'],r['active'],r['fbp_site'],r['all']))
        rows.append({'k_lig':k_lig,'cut_lig':cut_lig,'springs':nc,**r})
json.dump({'pdb':p,'sensitivity':rows},open('/app/data/enm.json','w'),indent=1)
