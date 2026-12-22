import pysam, json, csv
url='https://storage.googleapis.com/finngen-public-data-r11/summary_stats/finngen_R11_G6_MIGRAINE.gz'
tb=pysam.TabixFile(url)
print('header',list(tb.header))
coords=json.load(open('/app/analysis/results/gene_coords.json'))
for g in ['CALCA','CALCB','CALCRL','RAMP1','RAMP2','RAMP3','LRP1']:
    d=coords[g]; c=str(d['seq_region_name']); lo=int(d['start'])-250000; hi=int(d['end'])+250000
    rows=[r.split('\t') for r in tb.fetch(c,lo,hi)]
    print('===',g,'chr',c,lo,hi,'n',len(rows))
    if rows:
        # p is column index? infer from header
        hdr=[h.lstrip('#') for h in tb.header][0].split('\t') if tb.header else []
        print('cols',hdr)
        pi=hdr.index('pval') if 'pval' in hdr else None
        rows.sort(key=lambda r: float(r[pi]) if pi is not None else 0)
        for r in rows[:5]: print('  ',r[:12])
    with open('/app/analysis/results/finngen_R11_'+g+'.tsv','w',newline='') as o:
        w=csv.writer(o,delimiter='\t');
        if tb.header: w.writerow([h.lstrip('#') for h in tb.header][0].split('\t'))
        w.writerows(rows)
