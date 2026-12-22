import requests,json
S='https://search.rcsb.org/rcsbsearch/v2/query';D='https://data.rcsb.org/rest/v1/core/'
def search(q,rt='entry'):
    r=requests.post(S,json={'query':q,'return_type':rt,'request_options':{'paginate':{'start':0,'rows':500},'results_content_type':['experimental']}})
    print('status',r.status_code); r.raise_for_status(); return [x['identifier'] for x in r.json()['result_set']]
ctss=search({'type':'terminal','service':'full_text','parameters':{'value':'P25774'}})
ril=search({'type':'terminal','service':'full_text','parameters':{'value':'riluzole'}})
print('CTSS UniProt-P25774 entry count',len(ctss),'riluzole-text entry count',len(ril),'intersection',sorted(set(ctss)&set(ril)))
combo={'type':'group','logical_operator':'and','nodes':[
 {'type':'terminal','service':'full_text','parameters':{'value':'P25774'}},
 {'type':'terminal','service':'text','parameters':{'attribute':'rcsb_nonpolymer_entity.pdbx_entity_nonpoly.comp_id','operator':'exact_match','value':'657'}}]}
try: print('RCSB combined query',search(combo))
except Exception as e: print('combined query failed',e)
# independently verify all ligand comp IDs in CTSS entries
cc=[]
for pdb in ctss:
    e=requests.get(D+'entry/'+pdb).json()
    for eid in e.get('rcsb_entry_container_identifiers',{}).get('non_polymer_entity_ids',[]):
        n=requests.get(D+f'nonpolymer_entity/{pdb}/{eid}').json()
        comp=n.get('pdbx_entity_nonpoly',{}).get('comp_id')
        if comp: cc.append((pdb,comp))
print('CTSS-associated nonpolymer components',len(cc),'unique',len(set(c for _,c in cc)),"'657' occurrences",sum(c=='657' for _,c in cc))
print('riluzole-containing entries from text search',ril)
open('rcsb_intersection.txt','w').write(f'CTSS entries {len(ctss)}\nriluzole entries {len(ril)}\nintersection {sorted(set(ctss)&set(ril))}\n657 in CTSS entries {sum(c=="657" for _,c in cc)}\n')
