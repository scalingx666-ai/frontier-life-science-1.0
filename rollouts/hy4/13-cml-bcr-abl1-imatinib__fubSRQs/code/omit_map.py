import gemmi, numpy as np, time
rng=np.random.default_rng(20261219)
doc=gemmi.cif.read_file('/app/data/1IEP-sf.cif'); rb=gemmi.as_refln_blocks(doc)[0]
mtz=gemmi.CifToMtz().convert_block_to_mtz(rb)
hkl=mtz.make_miller_array(); fobs=mtz.column_with_label('FP').array.copy(); sigma=mtz.column_with_label('SIGFP').array.copy()
st=gemmi.read_structure('/app/data/1IEP.cif')
lig_atoms=[]
for ch in st[0]:
 for r in ch:
  if r.name=='STI':
   for a in r: lig_atoms.append((ch.name,r.seqid.num,a.name,np.array([a.pos.x,a.pos.y,a.pos.z])))
print('ligand copies',len(set((c,n) for c,n,_,_ in lig_atoms)),'ligand heavy atoms',len(lig_atoms))
omit=gemmi.read_structure('/app/data/1IEP.cif')
for ch in omit[0]:
 for i in reversed(range(len(ch))):
  if ch[i].name=='STI': del ch[i]
calcs={}
for label,model in [('omit',omit),('full',st)]:
 t=time.time(); calc=gemmi.StructureFactorCalculatorX(model.cell)
 fc=np.array([calc.calculate_sf_from_model(model[0],tuple(h)) for h in hkl],dtype=complex)
 calcs[label]=fc
 print(label,'Fc calculation sec',round(time.time()-t,2),'mean |Fc|',np.abs(fc).mean())
# Fit overall scale and isotropic B: log(Fobs/|Fc_omit|) = log(k) - B*s^2/4
d=rb.make_d_array(); s2=1/d**2
valid=(fobs>0)&(np.abs(calcs['omit'])>0)&(d>=2.1)&np.isfinite(s2)
X=np.c_[np.ones(valid.sum()),s2[valid]]; y=np.log(fobs[valid]/np.abs(calcs['omit'][valid]))
coef=np.linalg.lstsq(X,y,rcond=None)[0]; k=np.exp(coef[0]); B=-4*coef[1]
print('global scale k',k,'fitted isotropic B',B,'corr Fobs vs scaled Fc',np.corrcoef(fobs[valid],k*np.abs(calcs['omit'][valid])*np.exp(-B*s2[valid]/4))[0,1])
# Resolution-shell least-squares scales to reduce model error; fit k(shell)*exp(-B*s2/4)
bins=np.linspace(np.min(s2[valid]),np.max(s2[valid]),21)
shell_scale=np.ones(len(s2))
for i in range(len(bins)-1):
 mask=valid&(s2>=bins[i])&(s2<bins[i+1] if i<len(bins)-2 else s2<=bins[i+1])
 if mask.sum()>50:
  shell_scale[mask]=np.sum(fobs[mask]*np.abs(calcs['omit'][mask])*np.exp(-B*s2[mask]/4))/np.sum((np.abs(calcs['omit'][mask])*np.exp(-B*s2[mask]/4))**2)
 else: shell_scale[mask]=k
print('shell scale median/min/max',np.median(shell_scale[valid]),shell_scale[valid].min(),shell_scale[valid].max())
# Add difference coefficients for omit and full model
maps={}
for label in ['omit','full']:
 fc=calcs[label]
 fcol=mtz.add_column('DEL'+label.upper(),'F'); pcol=mtz.add_column('PH'+label.upper(),'P')
 fscaled=shell_scale*np.abs(fc)*np.exp(-B*s2/4)
 mtz.array[:,fcol.idx]=fobs-fscaled
 mtz.array[:,pcol.idx]=np.degrees(np.angle(fc))
 grid=mtz.transform_f_phi_to_map(fcol.label,pcol.label,sample_rate=2.5)
 arr=np.array(grid,copy=False)
 mean,std=arr.mean(),arr.std()
 print(label,'difference-map grid',arr.shape,'mean',round(mean,4),'std(sigma)',round(std,4),'min/max',round(arr.min(),2),round(arr.max(),2))
 vals=np.array([grid.interpolate_value(gemmi.Position(*pos)) for _,_,_,pos in lig_atoms])
 valsA=vals[:37]; valsB=vals[37:]
 # random positions around the protein (uniform fractional coordinates, symmetry-expanded grid handles wrapping)
 rand=[]
 for _ in range(3700):
  frac=rng.random(3); xyz=np.array(st.cell.orthogonalize(gemmi.Fractional(*frac)).tolist())
  rand.append(grid.interpolate_value(gemmi.Position(*xyz)))
 rand=np.array(rand)
 print(label,'ligand A mean sigma',round((valsA.mean()-mean)/std,2),'median',round((np.median(valsA)-mean)/std,2),'fraction >2sigma',round(np.mean(valsA>mean+2*std),2))
 print(label,'ligand B mean sigma',round((valsB.mean()-mean)/std,2),'median',round((np.median(valsB)-mean)/std,2),'fraction >2sigma',round(np.mean(valsB>mean+2*std),2))
 print(label,'random unit-cell points mean sigma',round((rand.mean()-mean)/std,2),'fraction >2sigma',round(np.mean(rand>mean+2*std),3))
 maps[label]=(grid,mean,std,vals)
# same coordinate controls: randomly translate ligand A atom cloud to 1000 nearby shifts, preserve internal shape
grid,mean,std,vals=maps['omit']
A=np.array([p for c,n,_,p in lig_atoms[:37]]); cent=A.mean(0); shifts=[]
for _ in range(1000):
 q=A+(rng.random(3)-0.5)*30
 shifts.append(np.mean([grid.interpolate_value(gemmi.Position(*p)) for p in q]))
shifts=np.array(shifts)
print('omit shifted-cloud controls mean sigma',round((shifts.mean()-mean)/std,2),'95pct',round((np.quantile(shifts,.95)-mean)/std,2),'fraction of shifts with density >= observed ligand mean',round(np.mean(shifts>=vals[:37].mean()),4))
