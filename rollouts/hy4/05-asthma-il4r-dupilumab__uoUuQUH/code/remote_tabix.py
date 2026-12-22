"""Minimal HTTP-range tabix/BGZF reader, used where remote tabix seeks fail."""
import gzip, struct, zlib, requests, time

def reg2bins(beg, end):
    beg -= 1; end -= 1
    out = [0]
    for offset, shift in [(1,26),(9,23),(73,20),(585,17),(4681,14)]:
        out.extend(range(offset + (beg >> shift), offset + (end >> shift) + 1))
    return out

class Tabix:
    def __init__(self, tbi_path):
        d=gzip.open(tbi_path,'rb').read()
        magic,nref,fmt,cseq,cbeg,cend,meta,skip,lnm=struct.unpack('<4s8i',d[:36])
        assert magic==b'TBI\x01'
        self.fmt,self.cseq,self.cbeg,self.cend,self.meta,self.skip=fmt,cseq,cbeg,cend,meta,skip
        names=d[36:36+lnm].split(b'\0')[:-1]
        self.names=[x.decode() for x in names]
        pos=36+lnm; self.refs={}
        for name in self.names:
            nbin,=struct.unpack('<i',d[pos:pos+4]); pos+=4
            bins={}
            for b in range(nbin):
                binid,nchunk=struct.unpack('<Ii',d[pos:pos+8]); pos+=8
                chunks=[struct.unpack('<QQ',d[pos+16*c:pos+16*c+16]) for c in range(nchunk)]
                pos+=16*nchunk
                bins[binid]=chunks
            nintv,=struct.unpack('<i',d[pos:pos+4]); pos+=4
            iv=struct.unpack('<'+'Q'*nintv,d[pos:pos+8*nintv]); pos+=8*nintv
            self.refs[name]=(bins,iv)

    def chunks(self, chrom, beg, end):
        bins,iv=self.refs[chrom]
        # linear index lower bound
        k=(beg-1)//16384 if beg>0 else 0
        minoff=iv[k] if k < len(iv) else 0
        wanted=set(reg2bins(beg,end))
        cs=[]
        for b,ch in bins.items():
            if b in wanted:
                for a,c in ch:
                    if c>minoff: cs.append((max(a,minoff),c))
        cs.sort()
        merged=[]
        for a,c in cs:
            if merged and a<=merged[-1][1]: merged[-1]=(merged[-1][0],max(c,merged[-1][1]))
            else: merged.append((a,c))
        return merged

def get_range(url, start, end, retries=6):
    for i in range(retries):
        try:
            r=requests.get(url,headers={'Range':f'bytes={start}-{end-1}'},timeout=90)
            if r.status_code==206: return r.content
        except Exception as e:
            pass
        time.sleep(2+2*i)
    raise RuntimeError(f'range failed {start}-{end} {r.status_code}')

def decompress_bgzf(buf, start_uoffset=0):
    """buf starts at a BGZF block boundary; returns concatenated decompressed text."""
    out=[]; pos=0
    while pos+18<=len(buf):
        if buf[pos:pos+2]!=b'\x1f\x8b': break
        bsize=struct.unpack('<H',buf[pos+16:pos+18])[0]+1
        if pos+bsize>len(buf): break
        try: out.append(zlib.decompress(buf[pos:pos+bsize],16+15))
        except zlib.error: break
        pos+=bsize
    return b''.join(out)

def fetch(url, tbi_path, chrom, beg, end):
    tb=Tabix(tbi_path)
    lines=[]
    for a,c in tb.chunks(chrom,beg,end):
        cs,us=a>>16,a&0xffff; ce,ue=c>>16,c&0xffff
        buf=get_range(url,cs,ce+(1 if ue else 0))
        txt=decompress_bgzf(buf)
        for line in txt.split(b'\n'):
            if not line or line.startswith(b'#'): continue
            f=line.split(b'\t')
            try: p=int(f[tb.cbeg-1])
            except (ValueError,IndexError): continue
            if f[tb.cseq-1].decode() in (chrom,'chr'+chrom) and beg<=p<=end:
                lines.append(line)
    # dedupe (overlapping bins)
    return list(dict.fromkeys(lines))
