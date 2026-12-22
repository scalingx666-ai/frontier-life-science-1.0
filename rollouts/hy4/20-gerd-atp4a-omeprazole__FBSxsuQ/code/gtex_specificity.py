import json
for gene,id in [('ATP4A','ENSG00000105675.8'),('ATP4B','ENSG00000186009.4')]:
 d=json.load(open(f'/app/data/raw/gtex_{id}_median_v8.json'))['data']
 s=sorted(d,key=lambda x:-x['median'])
 print(gene,'tissues',len(s),'stomach',s[0]['median'],'next',s[1]['tissueSiteDetailId'],s[1]['median'],'fold',round(s[0]['median']/s[1]['median'],2),'median all others',round(s[1]['median'],4),'nonstomach max',s[1]['median'])
 print('nonstomach median',__import__('statistics').median([x['median'] for x in s[1:]]),'zero tissues',sum(x['median']==0 for x in s))
