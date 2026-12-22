#!/usr/bin/env python3
import requests,sys,json,re
terms=['nifedipine AND vascular smooth muscle','nifedipine AND artery','CACNA1C AND smooth muscle','Cav1.2 AND smooth muscle','CACNA1C AND knockout','L-type calcium channel AND vascular smooth muscle','nifedipine AND hypertension']
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
for term in terms:
 r=requests.get(base+'esearch.fcgi',params={'db':'gds','term':term,'retmode':'json','retmax':30},timeout=30).json()
 ids=r['esearchresult']['idlist']; count=r['esearchresult']['count']
 print('\n###',term,'count',count)
 if not ids: continue
 s=requests.get(base+'esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=30).json()['result']
 for i in ids:
  d=s[i]; print(i,d.get('accession'),d.get('title','')[:200],'taxon',d.get('taxon'),'n_samples',d.get('n_samples'),'gds',d.get('gdstype'),'ptech',d.get('ptechtype'))
