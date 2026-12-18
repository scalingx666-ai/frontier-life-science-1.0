import gzip,time,os
f='raw/GCST90019016.h.tsv.gz'
targets={'rs34536443','rs12720356','rs35251378','rs2304256','rs11085727','rs2304257','rs280497'}
out=open('tables/GCST90019016_TYK2region.tsv','w')
n=0;hit=0
while True:
    try:
        with gzip.open(f,'rt') as fh:
            hdr=fh.readline();out.write('##HEADER## '+hdr)
            for line in fh:
                p=line.split('\t')
                if not (p[2]=='19' and p[3].isdigit() and 10420000<=int(p[3])<=10490000): continue
                out.write(line);hit+=1
                if p[1] in targets: print('TARGET',p[1],p[3],p[4],p[5],p[6],p[18],flush=True)
        break
    except Exception as e:
        print('restart after',type(e).__name__,str(e)[:80],flush=True);time.sleep(20)
        out.seek(0);out.truncate()
out.close();print('done rows',hit,flush=True)
