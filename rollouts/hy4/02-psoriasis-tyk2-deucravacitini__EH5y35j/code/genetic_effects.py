import csv, math, json, numpy as np
from scipy.stats import norm
big=list(csv.DictReader(open('/app/analysis/biggwas_TYK2_1Mb.tsv'),delimiter='\t'))
variants=[('rs34536443','P1104A C (minor protective)',True),('rs12720356','I684S C (minor protective)',False),('rs2304256','F362 A (minor protective)',True)]
# beta is for effect allele; for minor protective allele flip when effect allele is major
out=[]
for rs,label,flip in variants:
 x=next(r for r in big if r['rsid']==rs); b=float(x['beta']); se=float(x['standard_error']); p=float(x['p_value'])
 beta_prot=-b if flip else b
 orv=math.exp(beta_prot); lo=math.exp(beta_prot-1.96*se); hi=math.exp(beta_prot+1.96*se)
 out.append({'source':'GCST90984669','rsid':rs,'label':label,'OR':orv,'CI':[lo,hi],'p':p,'z':beta_prot/se,'EAF_protective':(1-float(x['effect_allele_frequency'])) if flip else float(x['effect_allele_frequency'])})
 print(rs,label,'OR %.4f (%.4f-%.4f)'%(orv,lo,hi),'p %.3g z %.2f'%(p,beta_prot/se))
# exome A928V: G>A at GRCh38 10354167 = rs35018800 A928V; effect allele A directly protective
import gzip
f=gzip.open('/app/data/GCST90077855_buildGRCh38.tsv.gz','rt')
x=next(r for r in csv.DictReader(f,delimiter='\t') if r['Name']=='19:10354167:G:A')
orv=float(x['odds_ratio']); lo=float(x['ci_lower']); hi=float(x['ci_upper']); p=float(x['p_value']); se=float(x['standard_error'])
out.append({'source':'GCST90077855','rsid':'rs35018800','label':'A928V A (minor protective)','OR':orv,'CI':[lo,hi],'p':p,'z':math.log(orv)/se,'EAF_protective':float(x['effect_allele_frequency'])})
print('rs35018800 A928V OR %.4f (%.4f-%.4f) p %.3g z %.2f'%(orv,lo,hi,p,math.log(orv)/se))
print('all 4 pass Bonferroni 0.05/4 = 0.0125:',[r['p']<0.0125 for r in out])
# approximate COJO-style conditional test for top 3 correlated signals; signs inferred from effect allele direction/frequency
z=np.array([.4118/.026,.3164/.0226,-.3448/.0253]); D=np.array([[1,np.sqrt(.832871),-np.sqrt(.804942)],[np.sqrt(.832871),1,-np.sqrt(.776831)],[-np.sqrt(.804942),-np.sqrt(.776831),1]])
inv=np.linalg.inv(D); cond=(inv@z)/np.sqrt(np.diag(inv)); cp=2*norm.sf(np.abs(cond))
print('approx conditional z',cond,'p',cp)
json.dump({'variants':out,'conditional':{'z':cond.tolist(),'p':cp.tolist(),'LD_r2':[[1,.832871,.804942],[.832871,1,.776831],[.804942,.776831,1]]}},open('/app/analysis/genetic_effects.json','w'),indent=1)
