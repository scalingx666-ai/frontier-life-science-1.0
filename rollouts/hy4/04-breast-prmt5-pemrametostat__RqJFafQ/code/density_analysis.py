import gemmi,numpy as np,json
P='/app/data/pdb/'
doc=gemmi.cif.read_file(P+'9MGL-sf.cif'); rb=gemmi.as_refln_blocks(doc)[0]
grid=rb.transform_f_phi_to_map('pdbx_FWT','pdbx_PHWT',sample_rate=3.0)
diff=rb.transform_f_phi_to_map('pdbx_DELFWT','pdbx_DELPHWT',sample_rate=3.0)
arr=np.array(grid,copy=False); darr=np.array(diff,copy=False)
print('grid shape',arr.shape,'mean',arr.mean(),'sd',arr.std(),'diff sd',darr.std())
st=gemmi.read_structure(P+'9MGL.cif'); model=st[0]
def val(pos,g): return g.interpolate_value(gemmi.Position(*pos))
def atoms(resname,num=None,chain='A'):
 out=[]
 for ch in model:
  if ch.name!=chain: continue
  for res in ch:
   if res.name!=resname or (num and res.seqid.num!=num): continue
   for a in res:
    if a.element.name not in ['H','D']: out.append((a.name,np.array([a.pos.x,a.pos.y,a.pos.z])))
 return out
for lab,res,num in [('A1BLM','A1BLM',701),('MTA','MTA',702)]:
 aa=atoms(res,num); v=np.array([val(p,grid) for _,p in aa]); dv=np.array([val(p,diff) for _,p in aa])
 print(lab,'n',len(v),'2mFo-DFc mean',v.mean(),'sigma',v.mean()/arr.std(),'min',v.min(),'diff mean',dv.mean(),'abs diff sigma',np.abs(dv).mean()/darr.std())
# random control points in unit cell (mostly solvent; fraction near atoms is tiny)
rng=np.random.default_rng(42); pts=[]
for _ in range(10000):
 pos=gemmi.Position(*(rng.uniform(0,1,3)*[st.cell.a,st.cell.b,st.cell.c]))
 pts.append(grid.interpolate_value(pos))
pts=np.array(pts); print('random cell points mean',pts.mean(),'sd',pts.std(),'fraction > ligand mean',np.mean(pts>np.mean([val(p,grid) for _,p in atoms('A1BLM',701)])))
# protein CA control density
ca=[]
for ch in model:
 for res in ch:
  a=res.find_atom('CA','*')
  if a:ca.append(val(np.array([a.pos.x,a.pos.y,a.pos.z]),grid))
ca=np.array(ca); print('protein CA mean',ca.mean(),'sigma',ca.mean()/arr.std(),'n',len(ca))
