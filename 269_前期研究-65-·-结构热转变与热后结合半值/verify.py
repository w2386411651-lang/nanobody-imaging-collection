"""Independent feasibility checks. No imports from the main calculation."""
from pathlib import Path
import hashlib,csv,itertools,math,collections
inf=math.inf
def rows(s):
    with open(s+'.csv',newline='',encoding="utf-8-sig") as f:return list(csv.DictReader(f))
def close(a,b):
    assert math.isclose(float(a),float(b),abs_tol=2e-7),(a,b)
data=collections.defaultdict(list)
for a in rows('source/points'):data[a['id']].append(a)
def calibrate():
    for a in rows("source/axes"):
        i=a['id'];r=data[i][int(a['pos'])-1]
        if a['status']=='missing':
            assert r['note']=='omitted';continue
        zero,step,pad={'J':(574.5,100/510.7,2),'C':(1234.414,3.5/1165.962,2)}.get(i[0],(4656.5,150/1039.5,4))
        low=(zero-float(a['pixel_bottom'])-pad)*step
        high=(zero-float(a['pixel_top'])+pad)*step
        if i[0] in 'HF':
            corners=[150*(z-y)/(z-t) for z in [4654.5,4658.5] for t in [3615,3619] for y in (float(a['pixel_bottom'])+2,float(a['pixel_top'])-2)]
            low,high=min(corners),max(corners)
        close(low,r['lo']);close(high,r['hi'])
        wide={'J':20*step,'C':0}.get(i[0],8)
        low-=wide;high+=wide
        if a['cap_bottom']:low=min(low,(zero-float(a['cap_bottom'])-pad)*step)
        if a['cap_top']:high=max(high,(zero-float(a['cap_top'])+pad)*step)
        close(low,r['wide_lo']);close(high,r['wide_hi'])
def infer(i,v):
    pct=int(v[1:]) if v.startswith('q') else 50
    extra=float(v.split('_')[0][2:]) if v.startswith('pp') else 0
    tag='wide_' if v.startswith('wide') else ''
    raw=[(int(r['temp']),float(r[tag+'lo']),float(r[tag+'hi'])) for r in data[i] if r['note']!='omitted' and not(i[0]=='J' and 'omit_'+r['temp']+'J'==v)]
    ref=i[0]=='C' or 'first' in v and i[0] in 'JHF'
    lo,hi=raw[0][1:] if ref else (100,100)
    walls={lo,hi}
    for _,a,b in raw:
        for x in (100*a/(pct+extra),100*b/(pct-extra)):
            if lo<x<hi:walls.add(x)
    walls=sorted(walls)
    den=walls+[(a+b)/2 for a,b in zip(walls,walls[1:])]
    opts=set()
    for z in den:
        choices=[]
        for k,(_,a,b) in enumerate(raw):
            if not k and ref:choices.append([1]);continue
            choices.append(([1] if b*100/z>pct-extra+1e-9 else [])+([0] if a*100/z<=pct+extra+1e-9 else []))
        opts.update(itertools.product(*choices))
    spans=set();reb=0
    t=[a[0] for a in raw]
    for mode in opts:
        seq='1'+''.join(map(str,mode))
        j=(seq.rfind('10') if v=='last' else seq.find('10'))
        if '01' in seq:reb+=1
        spans.add((t[-1],inf) if j<0 else (t[j-1] if j else -inf,t[j]))
    return '|'.join(f'{a}..{b}' for a,b in sorted(spans)),len(opts),reb
def gridcheck():
    cache={}
    for a in rows('ranges'):
        key=a['id'],a['variant'].partition('_tm')[0]
        if key not in cache:cache[key]=infer(*key)
        assert cache[key]==(a['choices'],int(a['patterns']),int(a['can_recover'])),(a,cache[key])
    print('Axis and sign checks:',len(cache))
def graph(r,d,e):
    # Explicit variables for f_i and p_s = -shift_s. Shortest path closure.
    n=len(r);papers=sorted(set(a['paper'] for a in r))
    N=n+len(papers)
    M=[[0 if i==j else inf for j in range(N)] for i in range(N)]
    for i,a in enumerate(r):
        k=n+papers.index(a['paper'])
        M[k][i]=float(a['hi'])+e
        M[i][k]=e-float(a['lo'])
        for j,b in enumerate(r):
            if float(a['tm_hi'])<=float(b['tm_lo']):M[j][i]=0
    for i in range(n,N):
        for j in range(n,N):
            if i!=j:M[i][j]=d
    for k in range(N):
        for i in range(N):
            if M[i][k]==inf:continue
            for j in range(N):
                if M[i][k]+M[k][j]<M[i][j]:M[i][j]=M[i][k]+M[k][j]
            if M[i][i]<-1e-8:return False
    return True
def validate():
    scores={a['sample']:a for a in rows('scores')}
    for label,nums in [('base',(43.5,22.1175,22.5,20,2.5,30)),('addY',(43.5,22.1175,25,20,2.5,35)),('grid3',(23.5,12.1175,10,10,0,10))]:
        for k,b in zip('direct additive constant monotone free_offset D_at_5'.split(),nums):close(scores[label][k],b)
    q=collections.defaultdict(list);w=collections.defaultdict(dict)
    for a in rows('records'):q[a['sample']].append(a)
    for k in ('JY','JCY','five_no_J'):
        q[k]=[a for a in q['five'] if a['paper'] in ('CHYT' if k=='five_no_J' else k)]
    for a in rows('solutions'):w[a['sample'],a['D']][a['id']]=a
    for f in rows('frontier'):
        k=f['sample'];r=q[k];d=float(f['D']);e=float(f['error']);g=w[k,f['D']]
        assert graph(r,d,e) and (e==0 or not graph(r,d,e-.00001))
        shifts=collections.defaultdict(set)
        for a in r:
            row=g[a['id']]
            t=float(row['allowed_point']);fit=float(row['fitted'])
            assert any(float(l)<=t<=float(h) for l,h in [s.split('..')for s in a['choices'].split('|')])
            assert abs(t-fit)<=e+1e-8
            close(fit,float(row['shift'])+float(row['f']))
            shifts[a['paper']].add(float(row['shift']))
            for b in r:
                if float(a['tm_hi'])<=float(b['tm_lo']):assert float(row['f'])<=float(g[b['id']]['f'])+1e-8
        assert all(len(v)==1 for v in shifts.values())
        b=[next(iter(v)) for v in shifts.values()]
        close(max(b)-min(b),f['min_D'])
        assert max(b)-min(b)<=d+1e-8
        if max(b)>min(b):assert not graph(r,max(b)-min(b)-.00001,e)
    print('Explicit variable graphs and fitted intervals:',len(w))
    for a in rows('transfer'):
        r=q[a['sample']];s=a['held']
        for training in [True,False]:
            subset=[i for i in r if (i['paper']!=s)==training]
            def ok(e):
                l=max(float(i['lo'])-float(i['tm_hi'])-e for i in subset)
                h=min(float(i['hi'])-float(i['tm_lo'])+e for i in subset)
                if not training:
                    l=max(l,float(a['shift_lo']));h=min(h,float(a['shift_hi']))
                return l<=h+1e-8
            e=float(a['train_error' if training else 'test_best'])
            assert ok(e) and (e==0 or not ok(e-1e-5))
if __name__=='__main__':
    calibrate()
    gridcheck()
    validate()
    for line in Path('source/frozen.md').read_text(encoding='utf8').splitlines():
        if line.startswith('    '):
            key,name=line.strip().split('  ',1)
            assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==key,name
    print('PASS. Frozen inputs and result tables match.')
