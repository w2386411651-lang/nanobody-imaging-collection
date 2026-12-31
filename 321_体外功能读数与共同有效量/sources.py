"""Re-read only published summary tables from local HTML snapshot files."""
import sys,io,csv,hashlib
from pathlib import Path
from html import unescape
import re
folder=Path(sys.argv[1])
root=Path(__file__).resolve().parent
srcs={k:(folder/(k+".html")).read_text("utf8") for k in ("us","dual")}
def read(k,n):
 s=srcs[k]
 q=s[s.index('TABLE '+str(n)+'</td>'):]
 body=q[:q.index('</tables>')]
 return [[' '.join(unescape(re.sub('<[^>]+>','',c)).split()) for c in re.findall(r'<td\b[^>]*>(.*?)</td>',r,re.S)] for r in re.findall(r'<tr\b[^>]*>(.*?)</tr>',body,re.S)]
def nums(s):
    return re.findall(r'\d+(?:\.\d+)?',s)
def column(rows,idx):return [r for r in rows if r and r[0]==idx]
def new_cap(n):
    t=read("us",n)
    c=column(t,'Content')[0][2:]
    m=t[next(j for j,r in enumerate(t) if r and r[0]=='(monomer)')-1][2:]
    j=next(j for j,r in enumerate(t) if r and r[-1].endswith("U/mg") and '103' in r[-1])
    p=t[j][2:];ci=t[j+1][2:]
    months=[0,9,12,18,24]
    header=column(t,'Test')[0][2:]
    assert header==(['Initial','9141','12M','8','24M'] if n==26 else ['Initial','9M','12M','18M','24M'])
    # Header resolved by text in Example and matching US12662550B2 Table 26.
    assert len(c)==len(m)==len(p)==len(ci)==5 and not ci[0]
    for i,month in enumerate(months):
        assert 'mg/'+('mL' if n<27 else 'vial') in c[i]
        limits=nums(ci[i])
        assert not month or len(limits)==4 and limits[1]==limits[3]=='103'
        yield ['L' if n<27 else 'V',str(n),month,nums(c[i])[0],nums(m[i])[0],nums(p[i])[0],*(limits[::2] if month else ['',''])]
def prior():
    d={}
    for n in (17,18,23):
        for r in read('us',n):
            if len(r)<4:continue
            if r[0]=='Initial':d[n,0,0]=r;continue
            if '°' not in r[1]:continue
            if r[0]:month=int(r[0]);a=0
            a+=1
            assert nums(r[1])[0]==['20','5','25','40'][a-1]
            d[n,month,a]=r
    assert len(d)==59
    for n,m,a in d:
        if n!=17:continue
        c=d[n,m,a][3]
        sec=d[18,m,a][3] if m!=9 else ''
        p=d[23,m,a][2:5]
        yield ['E','E'+str(a),m,c,sec,*p]
def dual(n):
    t=read('dual',n)
    x=column(t,'Test Method');c=column(t,'A278');m=column(t,'SEC-HPLC');p=column(t,'Potency')
    assert len(c)==len(m)==len(x)==2 and len(p)==4 and "NBJ0607-04" in t[1][0]
    assert [t[j+1][0].split()[0] for j,r in enumerate(t) if r and r[0]=='Potency']==['(RANKL','(HSA']*2
    for k in (0,1):
        for j in range(1,5):
            month=0 if j==1 else int(x[k][j])
            row=[n,month,*nums(c[k][j]),nums(m[k][j])[0],*nums(p[2*k][j]),*nums(p[2*k+1][j])]
            if j==1 and k:
                assert row==ini;continue
            if not month:ini=row
            yield row
def out(name,header,rows):
    a=io.StringIO()
    writer=csv.writer(a,lineterminator='\n');writer.writerow(header.split());writer.writerows(rows)
    s=a.getvalue();dest=root/name
    if '--save' in sys.argv:dest.write_bytes(s.encode('utf8'))
    else:assert s==dest.read_text('utf8')
    print(name,len(s.splitlines())-1,hashlib.sha256(s.encode()).hexdigest())
out('cap.csv','block table month content sec_pct potency lower upper',[v for n in range(25,30) for v in new_cap(n)]+list(prior()))
out('dual.csv','table month content pm_content sec_pct R pm_R H pm_H',[v for n in (21,22) for v in dual(n)])
