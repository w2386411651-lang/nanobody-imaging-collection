"""Extract previously published numerical summaries only. Stdlib, original files optional."""
from pathlib import Path
import sys, re, csv, hashlib
from fractions import Fraction as Q
from xml.etree import ElementTree as ET
from zipfile import ZipFile
digests={'A':'70841e81aa4fe371c18f3735ebd155ac0a34500898406dabd44ee4a1dd133b05','C':'5c40a508d85e63d266acefae75f2100986b8116aee2e4a57d1ef100a8fc0f01f'}
def read(kind,k):
    base=Path(sys.argv[1])if len(sys.argv)>1 else Path('tmp')
    p=base/('DalMaso_et_al_Fig1'+kind+'.xlsx')
    assert hashlib.sha256(p.read_bytes()).hexdigest()==digests[kind]
    with ZipFile(p)as z:
        shared=[''.join(s.itertext())for s in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        result={}
        for c in ET.fromstring(z.read('xl/worksheets/sheet%d.xml'%k)).findall('.//{*}c'):
            val=c.findtext('{*}v')
            if val is not None:result[c.get('r')]=shared[int(val)].strip() if c.get('t')=='s' else val.strip()
    return result
def parse(x):
    if x in ('NM','NBD'):return x,'','','',''
    a=re.fullmatch(r'(~?)([\d.]+)(?:\s*±\s*([\d.]+))?\s+([µn])M(\*?)',x)
    if not a:raise ValueError(repr(x))
    approx,v,s,u,other=a.groups()
    def fac(z):
        return (1000 if u=='µ'else 1)*Q(z)
    def half(z):
        return Q(fac('1'),2*10**len(z.partition('.')[2]))
    return ('other' if other else 'approx' if approx else 'value',fac(v),fac(s)if s else '',half(v),half(s)if s else '')
def extract():
    p=read('A',1);d=read('C',3);w=read('C',1);z=read('C',2)
    assert d['B16']=='No binding detected' and d['B17']=='Not measured'
    assert 'deglycosylated' in d['B18']
    other={z['A'+str(j)]:z['B'+str(j)]for j in range(4,11)}
    assert len(other)==7
    rows=[];diffs=[]
    for n in range(1,21):
        j=str(17+n);i=str(5+(n-1)%10);h=str(int(i)-1)
        q,c,f=('A','B','C')if n<=10 else ('D','E','F')
        m='A'if n<=10 else 'C';l='B'if n<=10 else 'D'
        assert d[q+i]==p['B'+j]==w[m+h]=='Nb'+str(n)
        assert parse(w[l+h])==parse(d[c+i])
        t=other.get(d[q+i],'NM')
        t=t if t=='NM' else 'NBD'if t=='/'else t+' nM'
        v=parse(d[f+i])
        if parse(t)[:2]!=v[:2]:diffs.append((n,parse(t)[:2],v[:2]))
        for kind,address,vals in [('I',c+i,'CDIJ'),('II',f+i,'EFKL')]:
            rows.append([kind,j,address,*[p[k+j]for k in vals],*parse(d[address])])
    print('conflicts between detail and joint table',len(diffs))
    assert not diffs,diffs
    with Path('source/observations.csv').open('w',encoding='utf8',newline='')as file:
        writer=csv.writer(file,lineterminator='\n')
        writer.writerow('series plate_row table_cell signal background s_signal s_background status kd kd_sd kd_round sd_round'.split())
        writer.writerows(rows)
if __name__=='__main__':extract()
