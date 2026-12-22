import json,re,os,ast,pandas as pd
rows=[]
for f in ['logs/dock.log','logs/dock2.log','logs/dock_controls.log','logs/redock_check.log']:
    for l in open(f):
        if l.startswith('{'):
            try: rows.append(ast.literal_eval(l))
            except: pass
D=pd.DataFrame(rows).drop_duplicates(subset=['pocket','ligand'],keep='last')
D.to_csv('tables/dock_all_results.csv',index=False)
json.dump(rows,open('structure/dock_all_results.json','w'),indent=1)
print('n rows',len(rows),'unique',len(D))
ctrl=[r for r in rows if r['ligand'].endswith('_ctrl')]
main=[r for r in rows if not r['ligand'].endswith('_ctrl')]
for pk in ['catalytic_3VP0','allosteric_5HL1']:
    cr=[r for r in main if r['pocket']==pk and r['ligand']=='crizotinib_conf'][0]
    cc=[r for r in ctrl if r['pocket']==pk]
    if cc:
        vals=[r['vina_kcal'] for r in cc]
        print(pk,'criz',cr['vina_kcal'],'peratom',round(cr['per_heavy_atom'],4),'ctrl n',len(cc),'range',min(vals),max(vals),'mean',round(sum(vals)/len(vals),3),'rank',int(sum(v<cr['vina_kcal'] for v in vals))+1,'of',len(vals)+1)
        print('  ctrl per-atom',[round(r['per_heavy_atom'],3) for r in cc])
