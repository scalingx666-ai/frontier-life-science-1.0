import pandas as pd
def res(eid,lig):
 d=pd.read_csv(f'/app/analysis/{eid}_{lig}_contacts.tsv',sep='\t')
 return set(zip(d.resnum,d.resname))
sets={x:res(*x) for x in [('9R90','W1K'),('9R90','ADP'),('6O0H','LBG'),('6O0H','ADP'),('6POE','COA'),('6HXH','COA'),('9T5S','A1JTY')]}
for k,v in sets.items(): print(k,len(v))
w=sets[('9R90','W1K')]
for k,v in sets.items():
 if k!=('9R90','W1K'): print('W1K overlap with',k,len(w&v),'Jaccard',round(len(w&v)/len(w|v),3),'shared',sorted(w&v,key=lambda x:x[0]))
