"""Independent state reconstruction, brute enumeration, and archive checks."""
from assignment import *
from limits import match,cycles,profile
from cube import ranks
from partition import calc,den,tags
from itertools import product
from hashlib import sha256
def eq(a,b):
    assert abs(float(a)-float(b))<5e-8,(a,b)
def states_check():
    rows=sum(G.values(),[])
    A,B,Y=[cents(rows,k)for k in ['old','new','target']]
    group=[r['group']for r in rows];method=[r['method']for r in rows]
    gsize=Counter(group)
    saved={(int(r['tie']),r['weight']):r for r in read('nested_states')if r['sample']=='main'}
    for t,(s,q) in enumerate(product(ranks(A),ranks(B)),1):
        for a,b,c,d in product(range(2),repeat=4):
            main=[s,q][b];mid=[s,q][c];local=[s,q][d]
            loss=0;paper=F()
            for i in range(len(rows)):
                r=[j for j in local if group[j]==group[i]].index(i)
                j=[u for u in mid if group[u]==group[i]][r]
                z=[j for j in mid if method[j]==method[i]].index(j)
                u=[k for k in main if method[k]==method[i]][z]
                k=main.index(u)
                cost=abs(Y[i]-sorted([A,B][a])[k])
                loss+=cost;paper+=F(cost,gsize[group[i]])
            key=f'{a}{b}{c}{d}'
            eq(saved[t,'rows'][key],loss/6500);eq(saved[t,'papers'][key],paper/900)
    for m in read('nested'):
        if m['style']=='MP_block' and not m['sample'].startswith('without'):
            s=next(r for r in read('attribution')if r['before']=='old'and m['sample']==r['sample']and m['weight']==r['weight'])
            eq(s['G'],float(m['M'])+float(m['P']));eq(s['V'],m['V']);eq(s['R'],m['R'])
    for row in read('attribution'):
        if row['sample']=='main'and row['weight']=='rows'and row['before']=='old':
            for k,x in zip('VGR',calc(tags)):eq(row[k],x/den)
    for name,cols in [('nested','VMPR'),('attribution','VGR')]:
        for row in read(name):eq(row['gain'],sum(float(row[k])for k in cols))
def check_hist():
    h=defaultdict(dict)
    for r in read('histogram'):h[r['group']][int(r['gain_sum_centiC'])]=int(r['count'])
    for key,rows in G.items():
        n=len(rows);d,y=matrix(rows)
        for rule in ['free','identity','value']:
            dp={0:(0,0)}
            for i,row in enumerate(d):
                table={}
                for mask,(a,b)in dp.items():
                    for j,v in enumerate(row):
                        if mask>>j&1 or (rule=='identity'and i==j)or (rule=='value'and y[i]==y[j]):continue
                        k=mask|(1<<j);l,r=table.get(k,(INF,-INF))
                        table[k]=min(l,a+v),max(r,b+v)
                dp=table
            assert list(dp[(1<<n)-1])==bounds(d,y,rule)
        if n<=8:
            counts=Counter(sum(d[i][j]for i,j in enumerate(p))for p in permutations(range(n)))
            assert counts==h[key]
        x=cents(rows,'old')
        for k,v in enumerate(match(x,y)):
            cost=[[abs(a-b)for b in y]+[0]*k for a in x]+[[0]*n+[INF]*k for _ in range(k)]
            assert hungarian(cost)[0]==v
    for wt in ['rows','papers']:
        r=next(z for z in read('reference')if z['weight']==wt and z['rule']=='free')
        terms=[(h[k],len(g)if wt=='papers'else 1)for k,g in G.items()]
        x,u=combine([t for t in terms if t[1] in (11,3,1)])
        b,w=combine([t for t in terms if t[1] not in (11,3,1)])
        obs=sum(F(sum(d[i][i]for i in range(len(g))),j)for g,(_,j)in zip(G.values(),terms)for d in [matrix(g)[0]])
        keys=sorted(w);suffix=[0]*(len(keys)+1)
        for i in range(len(keys)-1,-1,-1):suffix[i]=suffix[i+1]+w[keys[i]]
        ge=sum(count*suffix[bisect_left(keys,(obs-F(k,x))*b)]for k,count in u.items())
        assert ge==int(r['ge'])
        assert cycles(wt)[2]>profile(wt)[1]>=cycles(wt)[3]
def controls():
    src=read('source/internal');assert len(src)==619
    for r in read('repeats'):
        t,k=r['repeat'],r['k']
        g=grouping([z for z in src if r['scope']=='all619' or z['group']!='M3'],floor=1,unknown=r['scope']!='doi')
        rows=[z for a in g.values()for z in a if sum(x['f'+t]==z['f'+t]for x in a)>1]
        assert len(rows)==int(r['n'])
        for tag,key in [('a','old'),('b','new')]:eq(r[key],mae(vec(rows,'target'),vec(rows,tag+t+'_'+k)))
        eq(r['gain'],sum(float(r[j])for j in 'VGR'))
    assert sorted(vec(E,'named'))==sorted(vec(E,'printed'))
    assert len(read('control'))==24
if __name__=='__main__':
    states_check();check_hist();controls()
    print('Independent reconstruction, assignment, convolution, internal checks passed.')
    checks=[line.strip().split('  ')for line in (root/'source/frozen.md').read_text(encoding='utf8').splitlines()if line.startswith('    ')]
    assert len(checks)>=25
    for digest,name in checks:assert sha256((root/name).read_bytes()).hexdigest()==digest,name
    print(len(checks),'files match the frozen checksums.')
