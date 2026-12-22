import requests, json, csv, time
S='https://search.rcsb.org/rcsbsearch/v2/query'; D='https://data.rcsb.org/rest/v1/core/'
def search(q,rt='entry',rows=500):
    d={'query':q,'return_type':rt,'request_options':{'paginate':{'start':0,'rows':rows},'results_content_type':['experimental']}}
    r=requests.post(S,json=d); r.raise_for_status(); return [x['identifier'] for x in r.json()['result_set']]
ids=search({'type':'terminal','service':'full_text','parameters':{'value':'P25774'}})
out=[]
for pdb in ids:
    e=requests.get(D+'entry/'+pdb).json()
    ex=e.get('exptl',[{}])[0].get('method','')
    res=(e.get('rcsb_entry_info',{}).get('resolution_combined') or [None])[0]
    nonpoly=e.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[])
    ligs=[]
    for eid in nonpoly:
        n=requests.get(D+f'nonpolymer_entity/{pdb}/{eid}').json()
        cc=n.get('rcsb_nonpolymer_entity_container_identifiers',{}).get('chem_comp_id')
        desc=n.get('rcsb_nonpolymer_entity',{}).get('pdbx_description')
        ligs.append(f'{cc}:{desc}')
    desc=[x.get('rcsb_polymer_entity',{}).get('pdbx_description') for x in [requests.get(D+f'polymer_entity/{pdb}/1').json()]]
    out.append(dict(pdb=pdb,method=ex,resolution=res,ligands=';'.join(ligs),entity1=desc[0]))
    print(pdb,ex,res,';'.join(ligs))
with open('ctss_pdb_catalog.tsv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=out[0].keys(),delimiter='\t'); w.writeheader(); w.writerows(out)
# chemical search for riluzole
for rt,q in [('entry',{'type':'terminal','service':'full_text','parameters':{'value':'riluzole'}}),('nonpolymer_entity',{'type':'terminal','service':'text','parameters':{'attribute':'rcsb_chem_comp.name','operator':'contains_phrase','value':'riluzole'}}),('nonpolymer_entity',{'type':'terminal','service':'full_text','parameters':{'value':'riluzole'}})]:
    try:
        r=search(q,rt=rt); print('RILUZOLE SEARCH',rt,len(r),r[:20])
    except Exception as ex: print('RILUZOLE SEARCH FAIL',rt,ex)
