import numpy as np, gemmi, json
st=gemmi.read_structure('6F7B.cif')
sg=gemmi.find_spacegroup_by_name(st.spacegroup_hm)
lig_atoms=[a for c in st[0] for r in c if r.name=='CVQ' for a in r]
lig_xyz=np.array([list(a.pos) for a in lig_atoms])
for chain in st[0]:
    for i in reversed(range(len(chain))):
        if chain[i].name=='CVQ': del chain[i]
calc=gemmi.StructureFactorCalculatorX(st.cell)
dencalc=gemmi.DensityCalculatorX(); dencalc.set_grid_cell_and_spacegroup(st)
block=gemmi.cif.read_file('6F7B-sf.cif').sole_block()
table=block.find(['_refln.index_h','_refln.index_k','_refln.index_l','_refln.status','_refln.F_meas_au'])
rows=[r for r in table if r[3]=='o' and r[4] not in ('?','.')]
hkl=np.array([[int(r[0]),int(r[1]),int(r[2])] for r in rows],dtype=np.int32)
fo=np.array([gemmi.cif.as_number(r[4]) for r in rows],dtype=np.float64)
fe=np.array([calc.calculate_sf_from_model(st[0],h.tolist()) for h in hkl])
k=float(np.dot(fo,abs(fe))/np.dot(abs(fe),abs(fe)))
R=float(np.sum(abs(k*fo-abs(fe)))/np.sum(k*fo))
phase=np.exp(1j*np.angle(fe))
maps={
 'Fo_omit_phases':fo*phase,
 '2Fo_Fc':(2*k*fo-abs(fe))*phase,
 'Fo_Fc':(k*fo-abs(fe))*phase,
}
out={'n_work_reflections':len(fo),'omit_scale_k':k,'unrefined_amplitude_R':R,'n_ligand_atoms':len(lig_atoms),'maps':{}}
for name,values in maps.items():
    data=gemmi.ComplexAsuData(st.cell,sg,hkl,np.asarray(values,dtype=np.complex64))
    grid=data.transform_f_phi_to_map(sample_rate=3.0)
    arr=np.asarray(grid); sd=arr.std()
    vals=np.array([grid.interpolate_value(st.cell.fractionalize(gemmi.Position(*p))) for p in lig_xyz])
    z=vals/sd
    out['maps'][name]={'map_sd':float(sd),'mean_ligand_density':float(vals.mean()),'mean_ligand_z':float(z.mean()),
      'median_ligand_z':float(np.median(z)),'n_z_gt_1':int((z>1).sum()),'n_z_gt_2':int((z>2).sum()),
      'n_z_gt_3':int((z>3).sum()),'ligand_mean_percentile':float((arr<vals.mean()).mean())}
    print(name,'map sd',sd,'mean ligand z',z.mean(),'median z',np.median(z),
          'z>1',int((z>1).sum()),'z>2',int((z>2).sum()),'z>3',int((z>3).sum()), 'mean percentile',(arr<vals.mean()).mean())
print('n reflections',len(fo),'scale k',k,'unrefined R',R)
json.dump(out,open('pdb_omit_map_results.json','w'),indent=2)
