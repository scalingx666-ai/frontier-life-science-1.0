import gzip, sys, csv, os
def meta(path):
    rows={}
    with gzip.open(path,'rt',errors='replace') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'): break
            if line.startswith('!Sample_'):
                p=line.rstrip('\n').split('\t'); rows.setdefault(p[0],[]).append([x.strip('"') for x in p[1:]])
    return rows
if __name__=='__main__':
    p=sys.argv[1]; r=meta(p)
    gsm=r['!Sample_geo_accession'][0]; titles=r['!Sample_title'][0]
    chars=r.get('!Sample_characteristics_ch1',[])
    print(os.path.basename(p), 'n=',len(gsm))
    fields={}
    for row in chars:
        keys=[x.split(':')[0].strip() for x in row]
        k=max(set(keys),key=keys.count)
        fields.setdefault(k,[]).append(row)
    for k,v in fields.items(): print('FIELD',k,'nrows',len(v),'values',sorted(set(x.split(': ',1)[-1] for x in v[0]))[:20])
    for key in ['!Sample_geo_accession','!Sample_title','!Sample_description']:
        if key in r: print(key, r[key][0][:6])
    for i in range(min(5,len(gsm))):
        print(gsm[i], titles[i], {k: [v[j][i].split(': ',1)[-1] for j in range(len(v))] for k,v in fields.items()})
