import json,urllib.request,numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors,Crippen,rdFingerprintGenerator,DataStructs
import glob,os
def search(q,rt='entry',rows=200):
    data=json.dumps({'query':q,'return_type':rt,'request_options':{'paginate':{'start':0,'rows':rows}}}).encode()
    req=urllib.request.Request('https://search.rcsb.org/rcsbsearch/v2/query',data=data,headers={'Content-Type':'application/json'})
    return json.load(urllib.request.urlopen(req,timeout=60))
def term(attr,op,val): return {'type':'terminal','service':'text','parameters':{'attribute':attr,'operator':op,'value':val}}
for attr in ['rcsb_chem_comp_descriptor.pdbx_synonyms','chem_comp.name','rcsb_chem_comp_descriptor.InChIKey']:
    try:
        r=search({'type':'terminal','service':'text','parameters':{'attribute':attr,'operator':'contains_phrase','value':'crizotinib'}},'chem_comp')
        print('synonym search',attr,r.get('total_count'),[x['identifier'] for x in r.get('result_set',[])][:10])
    except Exception as e: print('ERR',attr,str(e)[:100])
# find crizotinib chem comp id via chemical API search for InChIKey from PubChem
