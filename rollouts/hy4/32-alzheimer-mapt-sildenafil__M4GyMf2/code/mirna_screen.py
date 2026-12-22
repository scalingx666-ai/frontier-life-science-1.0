import openpyxl, pandas as pd, numpy as np, re
f='/app/data/ftp/GSE216991_read_count.xlsx'
w=openpyxl.load_workbook(f,read_only=True)
frames=[]
for s in w.sheetnames:
    sh=w[s]
    it=sh.iter_rows(values_only=True); hdr=next(it)
    df=pd.DataFrame(list(it),columns=hdr)
    df['batch']=s; frames.append(df)
D=pd.concat(frames,ignore_index=True)
print('wells',D.shape,'columns',len(D.columns))
titles=D['title'].astype(str)
sel=D[titles.str.contains('sildenafil',case=False,na=False)]
print('sildenafil wells',len(sel),sel[['title','total miR count','batch']].to_string(index=False)[:1500])
ctrl=D[titles.str.contains('DMSO|Forskolin',case=False,na=False)]
print('control wells',len(ctrl))
for mir in ['hsa-miR-132-3p','hsa-miR-132-5p','hsa-miR-212-3p']:
    if mir not in D.columns: print('missing',mir); continue
    cpm=D[mir]/D['total miR count']*1e6
    sil=cpm[sel.index]; ct=cpm[ctrl.index]
    print(mir,'sildenafil n',len(sil),'median CPM',round(sil.median(),1),'values',np.round(sil.values,1).tolist()[:12])
    print('  DMSO/Forskolin median',round(ct.median(),1),'all wells median',round(cpm.median(),1),'sildenafil percentile',round((cpm<sil.median()).mean()*100,1))
