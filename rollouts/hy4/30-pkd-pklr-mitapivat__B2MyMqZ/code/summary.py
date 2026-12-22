"""Consolidated, traceable numeric summary of the two links."""
import json, collections, numpy as np
D='/app/data'
chem=json.load(open(f'{D}/chemistry.json'))
inv=json.load(open(f'{D}/rcsb_inventory.json'))
inv={x['pdb']:x for x in inv}
cont=json.load(open(f'{D}/contacts.json'))
sites=json.load(open(f'{D}/ligand_sites.json'))
vs=json.load(open(f'{D}/variant_structure.json'))
cl=json.load(open(f'{D}/clinvar_stats.json'))
enm=json.load(open(f'{D}/enm.json'))
print('=== chemical identity ===')
print({k:chem[k] for k in ['cid','sdf_inchikey','wv2_inchikey','formula','mw']})
print('=== drug-bound PDB entries ===')
for p in cont['entries']:
    cs=[c for c in cont['ligands'] if c['pdb']==p]
    md=[min(c['binding_site_min'].values()) for c in cs]
    print(p,'method',inv[p]['method'],'resolution',inv[p]['resolution'],'WV2',len(cs),
          'deposited_polymer_residues',inv[p]['deposited_polymer_monomer_count'],
          'ligands contacting >=2 chains',sum(c['n_chains']>=2 for c in cs),
          'min protein-contact residues per ligand',min(len(c['contacts']) for c in cs),
          'min distance to any UniProt binding-site residue',min(md))
cnt=collections.Counter(); per_instance=collections.defaultdict(set)
for c in cont['ligands']:
    for x in c['contacts']:
        cnt[x['ref']]+=1; per_instance[(c['pdb'],c['ligand_chain'],c['ligand_seqid'])].add(x['ref'])
print('WV2 ligand instances',len(cont['ligands']),'distinct PDB entries',len(cont['entries']))
print('residues contacted in all 14 instances',[(r,cnt[r]) for r,n in cnt.most_common() if cnt[r]==28])
print('consensus pocket size',len(cnt),'min distance to nearest binding site across ligands',
      min(min(c['binding_site_min'].values()) for c in cont['ligands']))
print('UniProt binding-site residues',cont['binding_sites'])
print('=== other ligands sharing the pocket ===')
shared=[s for s in sites if s['comp'] not in ('FBP','OXL','PEP','PGA','AFP') and s['jaccard']>0.4]
print('distinct non-WV2 ligands with Jaccard>0.4',len(shared),'components',sorted({s['comp'] for s in shared}),
      'Jaccard range',round(min(s['jaccard'] for s in shared),2),round(max(s['jaccard'] for s in shared),2))
for comp in ['FBP','OXL','PEP','PGA','AFP']:
    ss=[s for s in sites if s['comp']==comp]
    print(comp,'entries',len(ss),'max pocket Jaccard',max(s['jaccard'] for s in ss),
          'mean binding-site overlap',round(np.mean([len(s['binding_overlap']) for s in ss]),1))
print('=== disease-target genetics ===')
print('ClinVar total',cl['all'],'PKLR gene',cl['PKLR_total'],'deficiency trait',cl['trait_total'],
      'intersection',cl['intersection'],'OR',round(cl['OR'],1),'p',cl['p'])
print('P/LP deficiency variants',cl['plp'],'parseable missense',len(cl['missense']))
print('=== structural/evolutionary controls ===')
for g in ['PLP_deficiency','VUS']:
    rows=[v for v in vs['sets'][g].values() if 'rsa' in v]
    print(g,'n',len(rows),'conservation',round(np.mean([v['cons'] for v in rows]),3),
          'RSA',round(np.mean([v['rsa'] for v in rows]),3),
          'd_binding',round(np.mean([v['d_binding'] for v in rows]),1),
          'd_pocket',round(np.mean([v['d_pocket'] for v in rows]),1),
          'pocket overlap',sum(v.get('in_pocket',False) for v in vs['sets'][g].values()),
          'binding-site overlap',sum(v.get('in_binding_site',False) for v in vs['sets'][g].values()))
print('=== GNM sensitivity ===')
for r in enm['sensitivity']:
    if r['k_lig']==1.0: print('k=1 cutoff',r['cut_lig'],'springs',r['springs'],'pocket',round(r['pocket'],3),'active',round(r['active'],3),'fbp',round(r['fbp_site'],3))
