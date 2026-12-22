import gemmi,sys
pdb,chain_out,out=sys.argv[1],sys.argv[2],sys.argv[3]
st=gemmi.read_structure(f'/app/data/pdb/{pdb}.cif'); st.setup_entities()
m=st[0]; ch=m[chain_out]
new=gemmi.Model('1'); nc=gemmi.Chain(ch.name if len(ch.name)==1 else 'A')
for res in ch:
 if res.het_flag=='A': nc.add_residue(res)
new.add_chain(nc); ns=gemmi.Structure(); ns.add_model(new); ns.spacegroup_hm=st.spacegroup_hm; ns.cell=st.cell
ns.write_pdb(out)
print('wrote',out,'residues',len(nc))
