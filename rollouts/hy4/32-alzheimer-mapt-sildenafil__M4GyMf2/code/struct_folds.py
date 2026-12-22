import requests, os, json, gzip, numpy as np, itertools, collections
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
D='/app/data/cif'; os.makedirs(D,exist_ok=True)
groups={
 'AD':['5O3L','5O3T','6HRE','6HRF','6VHL','6VI3','34RF','7NRV','7NRX','8FUG','8UQ7','8BGS','9CZI','9CZL'],
 'CTE':['6NWP','6NWQ','8BYN','37VX','8OT6','8OTC'],
 'PSP':['7P65','7U0Z'],
 'CBD':['6TJO','6TJX','6VH7'],
 'Pick':['6GX5'],
 'PART':['7NRQ','7NRS','7NRT'],
 'Down':['8SEH'],
 'PrPCAA':['7MKF','7MKG'],
}
allp=sorted(set(sum(groups.values(),[])))
def dl(p):
    f=f'{D}/{p}.cif'
    if os.path.exists(f) and os.path.getsize(f)>10000: return p
    for i in range(3):
        try:
            r=requests.get(f'https://files.rcsb.org/download/{p}.cif',timeout=60)
            if r.status_code==200 and len(r.content)>10000:
                open(f,'wb').write(r.content); break
        except Exception: pass
    return p
import concurrent.futures
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex: list(ex.map(dl,allp))
print('downloaded',len([p for p in allp if os.path.exists(f'{D}/{p}.cif')]),'of',len(allp))
def chain_coords(p):
    d=MMCIF2Dict(f'{D}/{p}.cif')
    n=len(d['_atom_site.id'])
    out=collections.defaultdict(dict)
    for i in range(n):
        if d['_atom_site.label_atom_id'][i]!='CA': continue
        ch=d['_atom_site.auth_asym_id'][i]
        try: r=int(d['_atom_site.auth_seq_id'][i])
        except: continue
        comp=d['_atom_site.label_comp_id'][i]
        xyz=np.array([float(d['_atom_site.Cartn_x'][i]),float(d['_atom_site.Cartn_y'][i]),float(d['_atom_site.Cartn_z'][i])])
        out[ch][r]=(xyz,comp)
    if not out: return None
    ch=max(out,key=lambda c:len(out[c]))
    return {r:v[0] for r,v in out[ch].items()},{r:v[1] for r,v in out[ch].items()}
C={}; SEQ={}
for p in allp:
    try:
        z=chain_coords(p)
        if z: C[p],SEQ[p]=z
    except Exception as e: print('parse err',p,e)
print('parsed',len(C),'chains; residue counts',{p:len(C[p]) for p in sorted(C)})
json.dump({p:{str(k):v.tolist() for k,v in c.items()} for p,c in C.items()},open('/app/data/meta/tau_ca.json','w'))
json.dump({p:{str(k):v for k,v in s.items()} for p,s in SEQ.items()},open('/app/data/meta/tau_seq.json','w'))
# verify sequence identity vs UniProt P10636 (2N4R tau, 758 aa)
import urllib.request
fasta=''.join(l.strip() for l in urllib.request.urlopen('https://rest.uniprot.org/uniprotkb/P10636.fasta').read().decode().splitlines()[1:])
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M'}
for p in ['5O3L','6NWP','7P65','6GX5','6TJO','9CZI']:
    if p not in SEQ: continue
    s=SEQ[p]; ok=tot=0
    for r,c in s.items():
        a=AA3.get(c)
        if a and 1<=r<=len(fasta): tot+=1; ok+= (a==fasta[r-1])
    print('SEQCHECK',p,'ordered residues',len(s),'range',min(s),max(s),'identity vs P10636',round(ok/tot,4) if tot else None,'n',tot)
def kabsch(A,B):
    a=A-A.mean(0); b=B-B.mean(0)
    U,S,Vt=np.linalg.svd(a.T@b)
    d=np.sign(np.linalg.det(U@Vt)); Dm=np.diag([1,1,d])
    R=U@Dm@Vt
    return np.sqrt(((a@R-b)**2).sum(1).mean())
def rmsd(p,q):
    common=sorted(set(C[p])&set(C[q]))
    if len(common)<20: return None,len(common)
    A=np.array([C[p][r] for r in common]); B=np.array([C[q][r] for r in common])
    return kabsch(A,B),len(common)
pairs=[]
for a,b in itertools.combinations(sorted(C),2):
    v,n=rmsd(a,b)
    if v is not None: pairs.append((a,b,v,n))
G={p:[q for q,ps in groups.items() if p in ps][0] for p in C}
within=[v for a,b,v,n in pairs if G[a]==G[b] and G[a]=='AD']
ad_other=[v for a,b,v,n in pairs if (G[a]=='AD')!=(G[b]=='AD')]
ad_cte=[v for a,b,v,n in pairs if (G[a]=='AD' and G[b]=='CTE') or (G[b]=='AD' and G[a]=='CTE')]
print('N pairs',len(pairs),'AD-AD',len(within),'AD-other',len(ad_other),'AD-CTE',len(ad_cte))
print('AD-AD RMSD mean/median/min/max',np.mean(within),np.median(within),min(within),max(within))
print('AD-other RMSD mean/median/min/max',np.mean(ad_other),np.median(ad_other),min(ad_other),max(ad_other))
print('AD-CTE RMSD mean/median/min/max',np.mean(ad_cte),np.median(ad_cte),min(ad_cte),max(ad_cte))
from scipy import stats
print('Mann-Whitney AD-AD vs AD-other',stats.mannwhitneyu(within,ad_other,alternative='less'))
# representative table
rep=['5O3L','5O3T','6HRE','6VHL','9CZI','6NWP','6NWQ','7P65','6TJO','6GX5','7NRQ','8SEH']
for p in rep:
    if p not in C: continue
    vs=[(q,v,n) for a,b,v,n in pairs for q in [b if a==p else a] if (a==p or b==p) and q=='5O3L']
    print('VS 5O3L',p,G[p],'ordered',len(C[p]),'range',(min(C[p]),max(C[p])),'rmsd',vs[:1])
json.dump({'groups':groups,'pairs':[(a,b,v,n,G[a],G[b]) for a,b,v,n in pairs]},open('/app/analysis/tables/tau_fold_rmsd.json','w'))
