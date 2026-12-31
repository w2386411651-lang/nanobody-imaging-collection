"""Anonymous numerical score comparisons. Standard library."""
from pathlib import Path
from collections import defaultdict,Counter
from itertools import combinations,permutations
from statistics import fmean as avg
from math import fsum,sqrt
import csv
root=Path(__file__).resolve().parent
def read(name):
    with (root/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def fmt(x):return ('0' if abs(x)<1e-10 else format(x,'.12g')) if isinstance(x,float) else str(x)
def write(name,head,vals):
    with (root/(name+'.csv')).open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(head.split())
        for r in vals:
            assert len(head.split())==len(r),r
            w.writerow(map(fmt,r))

from fractions import Fraction as F
from math import lcm,factorial,ceil
from itertools import product
def out(name,rows):
    z=list(rows)
    assert all(list(r)==list(z[0])for r in z)
    write(name,' '.join(z[0]),[r.values()for r in z])
def ints(r,k):
    v=[F(t[k])*100 for t in r];assert all(x.denominator==1 for x in v)
    return list(map(int,v))
E=read('source/scores')
def scope(name='archive'):
    y=[]
    for r in E:
        d=dict(r)
        if name!='archive'and r['paper']=='D04':
            if name=='omit_paper' or ('unique' in name and r['repeat']=='1'):continue
            if r['compat']=='either' and 'drop' in name:continue
            if r['compat']=='CD' or (r['compat']=='either'and 'cd' in name):d['label']='CD'
        y.append(d)
    return y
SCENES=['archive','cd','dye','drop','cd_unique','dye_unique','drop_unique','omit_paper']
def ranks(a):
    blocks=defaultdict(list)
    for i,x in enumerate(a):blocks[x].append(i)
    for order in product(*(tuple(permutations(blocks[x]))for x in sorted(blocks))):yield sum(order,())
def indexed(v):
    codes={x:i for i,x in enumerate(sorted(set(v)))}
    return [codes[x] for x in v]
def part(rows):
    a,b=[ints(rows,k)for k in ['early','final']]
    p=[r['paper']for r in rows];m=[r['label']for r in rows]
    w=Counter(p);L=lcm(*w.values());z=[L//w[k]for k in p]
    return dict(n=len(rows),paper=p,method=m,Y=ints(rows,'observed'),v=(sorted(a),sorted(b)),r=list(product(ranks(a),ranks(b))),w=z,den=(100*len(p),100*sum(z)))
def graph(rows):
    nodes={v for r in rows for v in (r['paper'],r['label'])}
    c={v:v for v in nodes}
    for r in rows:
        a,b=c[r['paper']],c[r['label']]
        c={v:(a if s==b else s)for v,s in c.items()}
    ps=set(r['paper']for r in rows);ms=set(r['label']for r in rows)
    return (len(ps),len(ms),len(set((r['paper'],r['label'])for r in rows)),len(set(c.values())),len(ms)-len(set(c.values())))
def codes(d,first):
    p,m=d['paper'],d['method']
    return indexed(m if first=='M'else p),indexed(list(zip(p,m)))
def gain(d):
    return [sum((abs(x-y)-abs(z-y))*w for x,y,z,w in zip(ints_x(d,0),d['Y'],ints_x(d,1),ws))for ws in ([1]*d['n'],d['w'])]
def ints_x(d,b):
    dest=[0]*d['n']
    for i,j in enumerate(d['r'][0][b]):dest[j]=d['v'][b][i]
    return dest
def score(d,h,cell,orders):
    # global positions -> outer groups -> cell queues -> observed line
    m=max(h)+1;k=max(cell)+1
    stage=[];w=d['w'];Y=d['Y']
    for o in orders:
        outer=[[]for i in range(m)];mid=[[]for i in range(m)];local=[[]for i in range(k)]
        for rank,i in enumerate(o):
            outer[h[i]].append(rank);mid[h[i]].append(cell[i]);local[cell[i]].append(i)
        stage.append((outer,mid,local))
    vals=[]
    for mask in range(16):
        v=d['v'][mask&1];positions=stage[(mask>>1)&1][0];blocks=stage[(mask>>2)&1][1];idx=stage[mask>>3][2]
        it=[iter(g) for g in idx];a=b=0
        for hs,cs in zip(positions,blocks):
            for j,g in zip(hs,cs):
                i=next(it[g]);e=abs(Y[i]-v[j]);a+=e;b+=w[i]*e
        vals.append((a,b))
    return vals
def effects(loss):
    for seq in permutations(range(4)):
        i=0;v=[0]*4
        for j in seq:
            k=i+(1<<j);v[j]=loss[i]-loss[k];i=k
        assert sum(v)==loss[0]-loss[-1]
        yield seq,v
def decomp(rows,first,detail=None,tag=''):
    d=part(rows);h,c=codes(d,first);ps=graph(rows)
    sig='VMPR' if first=='M'else 'VPMR';stats=defaultdict(list)
    for tie,o in enumerate(d['r']):
        v=score(d,h,c,o)
        for j,loss in enumerate(zip(*v)):
            unit=d['den'][j];wt=['rows','papers'][j]
            if detail!=None:detail.append([tag,first,wt,tie,*[x/unit for x in loss]])
            for seq,z in effects(loss):
                effect=tuple(z[sig.index(k)]for k in 'VMPR')
                stats[j,'free'].append(effect)
                if abs(seq.index(1)-seq.index(2))==1:stats[j,'joint'].append(effect)
    for (j,mode),vs in stats.items():
        f=d['den'][j]
        q=dict(sample=tag,first=first,weight=['rows','papers'][j],mode=mode,n=d['n'],papers=ps[0],methods=ps[1],cells=ps[2],connected=ps[3],method_df=ps[4],ties=len(d['r']),gain=sum(vs[0])/f)
        for k,z in zip('VMPR',zip(*vs)):
            q[k]=avg(z)/f;q[k+'min']=min(z)/f;q[k+'max']=max(z)/f
        yield q
def run():
    allrows=[];raw=[]
    for name in SCENES:
        for first in 'MP':
            allrows.extend(decomp(scope(name),first,raw,name))
    out('hierarchy',allrows)
    write('states','sample first weight tie '+' '.join(format(i,'04b')[::-1]for i in range(16)),raw)
if __name__=='__main__':run()
