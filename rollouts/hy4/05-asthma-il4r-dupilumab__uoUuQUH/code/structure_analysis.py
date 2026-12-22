"""Direct X-ray structure analysis: dupilumab Fab/IL4Ra ECD (6WGL) versus
IL-4/IL-4Ra/IL13Ra1 (3BPN) and IL-13/IL-4Ra/IL13Ra1 (3BPO) complexes."""
import numpy as np, json, copy, warnings
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial import cKDTree
warnings.filterwarnings('ignore')
P=MMCIFParser(QUIET=True,auth_residues=False)
RAW='/app/data/raw/'
CUT=4.5

def get_structure(pdb):
    return P.get_structure(pdb,RAW+pdb+'.cif')[0]

def cdata(model, chain_id, prefix):
    ch=model[chain_id]
    res=[r for r in ch.get_residues() if r.id[0]==' ' and r.has_id('CA')]
    lab=[(prefix,r.id[1]) for r in res]
    coords={k:np.array([a.coord for a in r.get_atoms() if a.element!='H'],dtype=float)
            for k,r in zip(lab,res)}
    ca={k:r['CA'].coord.astype(float) for k,r in zip(lab,res)}
    return dict(label=lab,coords=coords,ca=ca)

def merge(*cs):
    return dict(label=sum([c['label'] for c in cs],[]),
                coords={k:v for c in cs for k,v in c['coords'].items()},
                ca={k:v for c in cs for k,v in c['ca'].items()})

def allatoms(c, labels=None):
    labs=labels if labels is not None else c['label']
    arr=np.vstack([c['coords'][k] for k in labs])
    off=np.cumsum([0]+[len(c['coords'][k]) for k in labs])
    return arr,off,labs

def contact_residues(A,B,cut=CUT):
    arrA,offA,labsA=allatoms(A); arrB,offB,labsB=allatoms(B)
    tree=cKDTree(arrA); mins={}
    d,idx=tree.query(arrB,k=8,distance_upper_bound=cut)
    for j in range(len(arrB)):
        for dd,ii in zip(d[j],idx[j]):
            if ii>=len(arrA) or dd>cut: continue
            i=int(np.searchsorted(offA,ii,side='right')-1); jj=int(np.searchsorted(offB,j,side='right')-1)
            ka,kb=labsA[i],labsB[jj]
            mins[(ka,kb)]=min(mins.get((ka,kb),99),float(dd))
    return mins

def min_distance(A,B):
    arrA,_,_=allatoms(A); arrB,_,_=allatoms(B)
    d,_=cKDTree(arrA).query(arrB,k=1)
    return float(d.min())

def clashes(A,B,cut):
    arrA,_,_=allatoms(A); arrB,_,_=allatoms(B)
    pairs=cKDTree(arrA).query_ball_tree(cKDTree(arrB),cut)
    return sum(len(p) for p in pairs), int(np.sum([len(p)>0 for p in pairs]))

def bsa(model, chain_ids, sr=None):
    """Buried solvent-accessible surface area for a set of chains, using Shrake-Rupley."""
    sr=sr or ShrakeRupley(n_points=960)
    def sasa(chs):
        st=copy.deepcopy(model)
        for ch in list(st.get_chains()):
            if ch.id not in chs: st[0].detach_child(ch.id)
        # remove heteroatom residues/waters
        for ch in st.get_chains():
            for r in list(ch.get_residues()):
                if r.id[0]!=' ': ch.detach_child(r.id)
        sr.compute(st,level='A')
        return sum(a.sasa for ch in st.get_chains() for r in ch for a in r)
    return (sasa([chain_ids[0]])+sasa([chain_ids[1]])-sasa(chain_ids))/2

def sifts_uniprot(label, offset):
    return label[1]+offset

def report():
    wgl=get_structure('6WGL'); bpn=get_structure('3BPN'); bpo=get_structure('3BPO'); bpl=get_structure('3BPL')
    C6=cdata(wgl,'C','6C'); H6=cdata(wgl,'A','6H'); L6=cdata(wgl,'B','6L')
    FAB=merge(H6,L6)
    B3=cdata(bpn,'B','3B'); A3=cdata(bpn,'A','3A'); R13=cdata(bpn,'C','3R')
    B3o=cdata(bpo,'B','oB'); A13=cdata(bpo,'A','oA'); R13o=cdata(bpo,'C','oR')
    B3l=cdata(bpl,'B','lB'); A4l=cdata(bpl,'A','lA'); GCl=cdata(bpl,'C','lG')
    rec_offsets={'6WGL':(C6,25),'3BPN':(B3,22),'3BPO':(B3o,22),'3BPL':(B3l,22)}
    out={}
    for name,(rec,off) in rec_offsets.items():
        out[name]={'n_res':len(rec['label']),'uniprot_range':[l[1]+off for l in rec['label']][0:1]+[l[1]+off for l in rec['label']][-1:]}
    print('Receptor chains (label_seq_id -> UniProt P24394):',json.dumps(out))
    # contacts in 6WGL
    fab_rec=contact_residues(FAB,C6)
    rec_fab={k[1] for k in fab_rec}
    fab_at_rec={k[0] for k in fab_rec}
    print('\n=== 6WGL dupilumab Fab / IL4Ra ECD interface ===')
    print('contact residue pairs',len(fab_rec))
    print('IL4Ra residues contacting Fab (UniProt):',sorted(k[1]+25 for k in rec_fab))
    print('Fab residues contacting IL4Ra:', sorted(fab_at_rec))
    print('heavy-chain contacts',sorted(k[1] for k in fab_at_rec if k[0]=='6H'))
    print('light-chain contacts',sorted(k[1] for k in fab_at_rec if k[0]=='6L'))
    # BSA
    def sasa_of(st,chs):
        s=copy.deepcopy(st)
        for ch in list(s.get_chains()):
            if ch.id not in chs: s.detach_child(ch.id)
        for ch in s.get_chains():
            for r in list(ch.get_residues()):
                if r.id[0]!=' ': ch.detach_child(r.id)
        ShrakeRupley(n_points=960).compute(s,level='A')
        return sum(a.sasa for ch in s.get_chains() for r in ch for a in r)
    rec_only=sasa_of(wgl,['C']); fab_only=sasa_of(wgl,['A','B']); both=sasa_of(wgl,['A','B','C'])
    print(f'SASA receptor alone {rec_only:.0f} A2, Fab alone {fab_only:.0f} A2, complex {both:.0f} A2 -> BSA {(rec_only+fab_only-both)/2:.0f} A2 (one side)')
    # cytokine interface on receptor
    for name,model,rec,cytok,il13,off in [('3BPN (IL-4)',bpn,B3,A3,R13,22),('3BPO (IL-13)',bpo,B3o,A13,R13o,22),('3BPL (IL-4/common-gamma)',bpl,B3l,A4l,GCl,22)]:
        c1=contact_residues(cytok,rec); c2=contact_residues(il13,rec)
        R1={sifts_uniprot(k[1],off) for k in c1}; R2={sifts_uniprot(k[1],off) for k in c2}
        F={k[1]+25 for k in rec_fab}
        print(f'\n=== {name} ===')
        print('cytokine-contact receptor residues:',sorted(R1))
        print('second receptor-contact residues:',sorted(R2))
        print('Fab-overlap with cytokine-contact residues:',sorted(F&R1),'n=',len(F&R1),'Jaccard',round(len(F&R1)/len(F|R1),3))
        print('Fab-overlap with second receptor-contact residues:',sorted(F&R2),'n=',len(F&R2))
        out[name]={'cytokine_res':sorted(R1),'fab_overlap':sorted(F&R1)}
    # superposition: 6WGL receptor onto each ternary receptor
    for name,rec,cytok,il13,model in [('3BPN',B3,A3,R13,bpn),('3BPO',B3o,A13,R13o,bpo),('3BPL',B3l,A4l,GCl,bpl)]:
        common=[(k6,k3) for k6 in C6['ca'] for k3 in rec['ca'] if k6[1]+25==k3[1]+22]
        # ensure uniqueness
        common=sorted(set(common),key=lambda x:x[0][1])
        si=Superimposer()
        si.set_atoms_fixed([C6['ca'][a] for a,b in common],[rec['ca'][b] for a,b in common]) if False else None
        # Superimposer requires Bio.PDB Atom lists; use Kabsch directly
        X=np.array([C6['ca'][a] for a,b in common]); Y=np.array([rec['ca'][b] for a,b in common])
        xc=X.mean(0); yc=Y.mean(0)
        U,S,Vt=np.linalg.svd((X-xc).T@(Y-yc))
        d=np.sign(np.linalg.det(U@Vt)); D=np.diag([1,1,d]); Rot=U@D@Vt
        def rot(c): return (c-xc)@Rot+yc
        fa,_,_=allatoms(FAB); fa=rot(fa)
        cy,_,_=allatoms(cytok); il,_,_=allatoms(il13)
        dc,_=cKDTree(cy).query(fa,k=1); di,_=cKDTree(il).query(fa,k=1)
        nclash=int(np.sum(dc<2.0)); nclose=int(np.sum(dc<CUT))
        print(f'\n=== Superposition 6WGL receptor onto {name}: {len(common)} common CA, RMSD {np.sqrt(((rot(X)-Y)**2).sum(1).mean()):.2f} A ===')
        print(f'Fab heavy atoms {len(fa)}, cytokine atoms {len(cy)}: min Fab-cytokine distance {dc.min():.2f} A; atom pairs <2A (steric clash) {nclash}; <4.5A {nclose}')
        print(f'min Fab-second-receptor distance {di.min():.2f} A; pairs <2A {int(np.sum(di<2.0))}')
        out[name+'_superposition']={'n_common_ca':len(common),'rmsd':float(np.sqrt(((rot(X)-Y)**2).sum(1).mean())),
             'min_fab_cytokine_A':float(dc.min()),'clash_pairs_lt2A':nclash,'close_pairs_lt4p5A':nclose,
             'min_fab_second_receptor_A':float(di.min())}
    with open('/app/analysis/tables/structure_results.json','w') as f: json.dump(out,f,indent=1,default=str)
    return out

if __name__=='__main__': report()
