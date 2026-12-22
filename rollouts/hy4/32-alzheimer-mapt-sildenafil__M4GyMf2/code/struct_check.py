import json, numpy as np, itertools, urllib.request
from scipy import stats
C={p:{int(k):np.array(v) for k,v in c.items()} for p,c in json.load(open('/app/data/meta/tau_ca.json')).items()}
SEQ={p:{int(k):v for k,v in s.items()} for p,s in json.load(open('/app/data/meta/tau_seq.json')).items()}
d=json.load(open('/app/analysis/tables/tau_fold_rmsd.json')); pairs=d['pairs']; G=d['groups']
G={p:[k for k,v in G.items() if p in v][0] for p in C}
fasta=''.join(l.strip() for l in urllib.request.urlopen('https://rest.uniprot.org/uniprotkb/P10636.fasta').read().decode().splitlines()[1:])
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V','MSE':'M'}
print('P10636 length',len(fasta))
for p in ['5O3L','6NWP','7P65','6GX5','6TJO','9CZI']:
    s=''.join(AA3.get(SEQ[p][r],'X') for r in sorted(SEQ[p]))
    best=(0,None,0)
    for off in range(0,len(fasta)-len(s)+1):
        m=sum(a==b for a,b in zip(s,fasta[off:off+len(s)]))
        if m>best[0]: best=(m,off,len(s))
    print('SEQALIGN',p,'best offset',best[1],'identity',round(best[0]/best[2],4),'of',best[2])
# group comparisons excluding AD-fold-bearing 'other' groups
adfold_others={'PART','Down','PrPCAA'}
for label,sel in [('AD vs PART/Down/PrP-CAA',lambda ga,gb: ga in adfold_others or gb in adfold_others),
                  ('AD vs CTE',lambda ga,gb: 'CTE' in (ga,gb)),
                  ('AD vs PSP/CBD/Pick',lambda ga,gb: any(x in (ga,gb) for x in ('PSP','CBD','Pick')))]:
    v=[r[2] for r in pairs if (r[4]=='AD')!=(r[5]=='AD') and sel(r[4],r[5])]
    print(label,'n',len(v),'mean',round(np.mean(v),3),'median',round(np.median(v),3),'range',round(min(v),3),round(max(v),3))
# contact-map Jaccard on common residues
def contacts(p,q):
    common=sorted(set(C[p])&set(C[q])); idx={r:i for i,r in enumerate(common)}
    def cm(x):
        A=np.array([C[x][r] for r in common]); dd=np.linalg.norm(A[:,None,:]-A[None,:,:],axis=2)
        return set((i,j) for i in range(len(common)) for j in range(i+4,len(common)) if dd[i,j]<8.0)
    a,b=cm(p),cm(q); u=len(a|b)
    return len(a&b)/u if u else np.nan,len(common)
cs=[]
for a,b,v,n,ga0,gb0 in pairs:
    j,_=contacts(a,b); cs.append((a,b,j,G[a],G[b]))
w=[j for a,b,j,ga,gb in cs if ga=='AD' and gb=='AD']
o=[j for a,b,j,ga,gb in cs if (ga=='AD')!=(gb=='AD') and ga not in adfold_others and gb not in adfold_others]
ao=[j for a,b,j,ga,gb in cs if (ga=='AD')!=(gb=='AD') and (ga in adfold_others or gb in adfold_others)]
print('contact Jaccard AD-AD mean',np.mean(w),'median',np.median(w))
print('contact Jaccard AD-nonADfold other mean',np.mean(o),'median',np.median(o))
print('contact Jaccard AD-ADfold other mean',np.mean(ao),'median',np.median(ao))
print('MWU contact',stats.mannwhitneyu(w,o,alternative='greater'))
json.dump({'contacts':cs},open('/app/analysis/tables/tau_fold_contacts.json','w'))
