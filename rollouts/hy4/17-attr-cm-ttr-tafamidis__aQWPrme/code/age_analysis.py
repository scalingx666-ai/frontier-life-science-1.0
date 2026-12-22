import gzip,pandas as pd,numpy as np,collections,json
from scipy.stats import mannwhitneyu, fisher_exact
import statsmodels.formula.api as smf
txt=gzip.open('/app/data/GSE149665_family.soft.gz','rt',errors='ignore').read()
rows=[]
for b in txt.split('^SAMPLE = ')[1:]:
    d={'acc':b.split('\n',1)[0]}
    for l in b.splitlines():
        if l.startswith('!Sample_title = '): d['title']=l.split('= ',1)[1]
        elif l.startswith('!Sample_characteristics_ch1 = '):
            k,v=l.split('= ',1)[1].split(': ',1); d[k]=v
    rows.append(d)
df=pd.DataFrame(rows)
print('=== GSE149665 serum miRNA cohort: raw age and group annotations ===')
print('n',len(df),df.groupby(['disease state','Sex']).size())
for g,sub in df.groupby('disease state'):
    a=sub['age'].astype(int)
    print(g,'n',len(a),'mean age',round(a.mean(),1),'median',a.median(),'range',a.min(),a.max(),'sex M',int((sub.Sex=='M').sum()))
carr=df[df['disease state'].isin(['Sympt_ATTR','Asympt_ATTR'])].copy()
carr['age']=carr.age.astype(int);carr['symp']=(carr['disease state']=='Sympt_ATTR').astype(int)
print('\n=== age dependence within TTR variant carriers ===')
print('symptomatic vs asymptomatic MWU',mannwhitneyu(carr[carr.symp==1].age,carr[carr.symp==0].age,alternative='greater'))
fit=smf.logit('symp ~ age',data=carr).fit(disp=0)
print('logistic age coefficient',round(fit.params['age'],4),'OR/year',round(np.exp(fit.params['age']),3),'p',fit.pvalues['age'])
fit2=smf.logit('symp ~ age + C(Sex)',data=carr).fit(disp=0)
print('adjusted age OR/year',round(np.exp(fit2.params['age']),3),'p',fit2.pvalues['age'])
# exact permutation of symptom labels on age (10000)
rng=np.random.default_rng(0);y=carr.symp.values;a=carr.age.values;obs=a[y==1].mean()-a[y==0].mean()
null=np.array([a[rng.permutation(y)==1].mean()-a[rng.permutation(y)==0].mean() for _ in range(10000)])
print('observed age difference',round(obs,2),'permutation p',round((null>=obs).mean(),5))
# compare symptomatic carriers to healthy controls / disease controls
for g in ['CTRL','CMT']:
    print('symptomatic vs',g,'MWU',mannwhitneyu(carr[carr.symp==1].age,df[df['disease state']==g].age.astype(int),alternative='greater'))
json.dump({'groups':{g:{'n':len(s),'mean_age':float(s.age.astype(int).mean()),'ages':s.age.astype(int).tolist()} for g,s in df.groupby('disease state')},
           'logit_or_per_year':float(np.exp(fit.params['age'])),'logit_p':float(fit.pvalues['age']),'permutation_p':float((null>=obs).mean())},open('/app/data/age_analysis.json','w'),indent=1)
