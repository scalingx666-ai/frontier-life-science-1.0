import gzip, pandas as pd, openpyxl, re
D='/app/data/ftp/'
def headgz(f,n=60):
    with gzip.open(D+f,'rt',errors='replace') as fh:
        for i,line in enumerate(fh):
            if i>=n: break
            print(f'[{i}]',line.rstrip()[:600])
print('#### GSE131617 GPL5175 matrix'); headgz('GSE131617_GPL5175_matrix.gz',45)
print('#### GSE131617 GPL5188 matrix'); headgz('GSE131617_GPL5188_matrix.gz',30)
