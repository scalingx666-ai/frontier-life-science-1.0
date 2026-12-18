import json,requests,os
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
accs={'TYK2':'P29597','JAK1':'P23458','JAK2':'O60674','JAK3':'P52333'}
S={}; dom={}
for g,a in accs.items():
    S[g]=str(SeqIO.read(f'raw/{a}.fasta','fasta').seq)
    f=f'raw/{a}.json'
    if not os.path.exists(f):
        open(f,'w').write(requests.get(f'https://rest.uniprot.org/uniprotkb/{a}.json',timeout=30).text)
    d=json.load(open(f)); dom[g]=[(x['type'],x['location']['start']['value'],x['location']['end']['value'],x.get('description','')) for x in d['features'] if x['type']=='Domain']
    print(g,'len',len(S[g]),'domains',dom[g])
# align JH2 (protein kinase 1) of each JAK to TYK2 JH2 with local alignment (Smith-Waterman)
al=PairwiseAligner(); al.mode='local'; al.substitution_matrix=substitution_matrices.load('BLOSUM62'); al.open_gap_score=-11; al.extend_gap_score=-1
t0,t1=589,875
tyk=S['TYK2'][t0-1:t1]
aa3to1={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
conts=sorted(set([(int(x['resnum']),aa3to1[x['res']]) for x in __import__('pandas').read_csv('tables/6NZP_LB7_contacts.tsv',sep='\t').to_dict('records') if str(x['ligel'])!='H' and x['dist']<4.0]))
print('contact residues heavy-atom<4A:',len(conts),conts)
print('TYK2 JH2 length',len(tyk),'first/last',tyk[:10],tyk[-10:])
for g in ['JAK1','JAK2','JAK3']:
    d=[x for x in dom[g] if 'Protein kinase 1' in x[3]][0]
    sub=S[g][d[1]-1:d[2]]
    a=al.align(tyk,sub)[0]
    # map TYK2 residue index -> target residue index
    mp={}
    for (s0,s1),(q0,q1) in zip(a.aligned[0],a.aligned[1]):
        for k in range(s1-s0): mp[t0+s0+k]=d[1]+q0+k
    ident=sum(1 for pos,r in conts if mp.get(pos) and S[g][mp[pos]-1]==r)
    mapped=[pos for pos,r in conts if mp.get(pos)]
    # domain-wide identity
    dom_id=sum(1 for i in range(s1-s0+1) if False)
    tot=0; same=0
    for (s0,s1),(q0,q1) in zip(a.aligned[0],a.aligned[1]):
        for k in range(s1-s0):
            tot+=1; same+= (tyk[s0+k]==sub[q0+k])
    print(f'{g}: JH2 domain aligned {tot} aa identity {same/tot:.3f}; contact residues mapped {len(mapped)}/{len(conts)}, identical {ident}/{len(mapped)}={ident/len(mapped):.3f}')
    print('  nonconserved contacts:',[(p,r,S[g][mp[p]-1]) for p,r in conts if mp.get(p) and S[g][mp[p]-1]!=r])
