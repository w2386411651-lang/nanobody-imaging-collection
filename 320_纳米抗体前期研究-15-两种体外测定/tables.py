"""Recheck only published aggregate readouts in a local, unmodified copy of the sources."""
from pathlib import Path
from html import unescape
import re,csv,io,sys,hashlib
from pypdf import PdfReader
root=Path(__file__).resolve().parent
s=Path(sys.argv[1]).read_text('utf8')
def read(n):
 q=s[s.index('TABLE '+str(n)+'</td>'):]
 body=q[:q.index('</tables>')]
 return [[' '.join(unescape(re.sub('<[^>]+>','',c)).split()) for c in re.findall(r'<td\b[^>]*>(.*?)</td>',r,re.S)] for r in re.findall(r'<tr\b[^>]*>(.*?)</tr>',body,re.S)]
def save(name,fields,rows):
    buf=io.StringIO()
    w=csv.writer(buf,lineterminator='\n')
    w.writerow(fields.split())
    w.writerows(rows)
    z=buf.getvalue().encode('utf8')
    if '--save' in sys.argv:(root/name).write_bytes(z)
    assert (root/name).read_bytes().replace(b'\r\n',b'\n')==z
    print(name,len(rows),hashlib.sha256(z).hexdigest())
def pair(a,b):
    return a.rstrip(';')+'|'+b if b else a
out=[]
def put(tab,block,t,row,h,r):
    assert all(re.fullmatch(r'\d+\.\d+',v) for v in (h+'|'+r).split('|'))
    out.append([tab,block,t,row,h,r])
t=read(5)
assert t[3][1:]==[str(a)+' w' for a in (0,1,2,3,4,6,8)]*2
for i,j in enumerate([6,7,8,9,11,12]):
    h=t[j];r=t[14+2*i];z=t[15+2*i]
    assert h[0]==r[0]
    for col,label in enumerate(t[3][1:],1):
        put(5,'A' if col<8 else 'B',int(label[0]),i+1,h[col],pair(r[col],z[col] if col in (8,9) else ''))
t=read(4)
for i,j in enumerate(range(7,19,2)):
    a,b=t[j],t[j+1]
    for block,h,r in [('A',a[1],a[2]),('B',a[5],pair(a[6],b[6]))]:
        assert [5,block,0,i+1,h,r] in out
    put(4,'A',2,i+1,a[3],a[4]);put(4,'B',2,i+1,pair(a[7],b[7]),a[8])
t=read(6)
for i,j in enumerate([8,9,10,12,14,15,16,18]):
    assert t[j][1]==t[8+i%2][1]
    put(6,'A' if i%2==0 else 'B','-',i//2+1,t[j][3],t[j][2])
t=read(9)
for i,r in enumerate(t[5:11],1):put(9,'C','-',i,r[2],r[1].replace('; ','|').rstrip('*'))
t=read(11)
for i in (1,2):put(11,'C','-',i,t[6+i][3],t[6+i][2])
t=read(20)
for a,j in [('A',8),('B',12)]:
    for i in range(1,5):
        if t[j][i]=='/':
            assert a=='B' and i in (2,3) and t[j+1][i]=='/';continue
        put(20,a,'-',i,t[j+1][i],t[j][i])
assert len(out)==118
save('panels.csv','table block time row H R',out)
def dual(n):
    t=read(n)
    x,c,m,p=[[r for r in t if r and r[0]==key] for key in ('Test Method','A278','SEC-HPLC','Potency')]
    assert len(c)==len(m)==len(x)==2 and len(p)==4 and "NBJ0607-04" in t[1][0]
    assert [t[j+1][0].split()[0] for j,r in enumerate(t) if r and r[0]=='Potency']==['(RANKL','(HSA']*2
    def nums(s):return re.findall(r'\d+(?:\.\d+)?',s)
    for k in (0,1):
        for j in range(1,5):
            month=0 if j==1 else int(x[k][j])
            row=[n,month,*nums(c[k][j]),nums(m[k][j])[0],*nums(p[2*k][j]),*nums(p[2*k+1][j])]
            if j==1 and k:
                assert row==ini
                continue
            if not month:ini=row
            yield row
save('dual.csv','table month content pm_content sec_pct R pm_R H pm_H',[v for n in (21,22) for v in dual(n)])
p=Path(sys.argv[2]);assert hashlib.sha256(p.read_bytes()).hexdigest()=='c5b5e2f585fc1bc63de67e4da75a53d73857c97f9b1fe07c6abde324fe51fa69'
z=PdfReader(p).pages[22].extract_text()
r=re.findall(r'(?m)^([1-8]) (P#080408 nr2|B11#140208 nr1) (0\.\d{3}|1\.\d{3}) (\d\.\d{3}) (\d\.\d{3}) (\d+\.\d)\s*$',z)
assert len(r)==16
save('repeat.csv','endpoint day group value low high width',[[('R' if k<8 else 'H'),a,('U' if b[0]=='P' else 'V'),*rest]for k,(a,b,*rest) in enumerate(r)])
