import gemmi, numpy as np
D='/app/analysis/data'
extra=[(1,22),(86,93),(167,173),(218,275),(332-332+332,375),(447,451),(506,523),(671,672)]
# short loops only, to orient the membrane normal
extra_short=[(86,93),(167,173),(218,275),(332,375),(447,451),(506,523)]
cyto_short=[(45,63),(115,136),(296,309),(407,424),(478,482)]
tms=[(23,44),(64,85),(94,114),(137,166),(174,195),(196,217),(276,295),(310,331),(376,406),(425,446),(452,477),(483,505),(524,547),(652,670)]
def ca(p):
 st=gemmi.read_structure(f'{D}/{p}.cif.gz'); st.setup_entities()
 return {r.seqid.num:np.array([a.pos.x,a.pos.y,a.pos.z]) for r in st[0]['A'] if r.het_flag!='H' for a in r if a.name=='CA'}
def axis(ca):
 vecs=[]
 for a,b in tms:
  X=np.array([ca[n] for n in range(a,b+1) if n in ca])
  if len(X)<5:continue
  w,v=np.linalg.eigh(np.cov((X-X.mean(0)).T)); ax=v[:,-1]
  vecs.append(ax)
 M=sum(np.outer(v,v) for v in vecs)/len(vecs)
 w,V=np.linalg.eigh(M); n=V[:,-1]
 e=np.array([ca[k] for a,b in extra_short for k in range(a,b+1) if k in ca])
 c=np.array([ca[k] for a,b in cyto_short for k in range(a,b+1) if k in ca])
 if (e@n).mean() < (c@n).mean(): n=-n
 return n, (e@n).mean()-(c@n).mean(), w[-1]/w.sum()
if __name__=='__main__':
 for p in ['8HEZ','7VSI','7YNJ','7YNK','8HDH','8HIN','9KKQ','9KL0','9KMN','7WMV','7YNI']:
  try: print(p,np.round(axis(ca(p))[0],3),'loop sep',round(axis(ca(p))[1],2),'eig frac',round(axis(ca(p))[2],2))
  except Exception as ex: print(p,ex)
