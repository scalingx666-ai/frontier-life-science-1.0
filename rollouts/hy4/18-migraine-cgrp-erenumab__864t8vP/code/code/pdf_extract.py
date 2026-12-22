import pymupdf, re, sys
doc=pymupdf.open('/app/analysis/data/WO2010075238A1.pdf')
print('pages',len(doc))
txt=[p.get_text() for p in doc]
open('/app/analysis/data/WO2010075238A1.pdf.txt','w').write('\n\f\n'.join(txt))
for i,t in enumerate(txt):
    if re.search(r'Table 11|TABLE 11|cAMP \(nM\)|IC50',t,re.I):
        print('=== page',i+1)
        print(t[:2000])
