from analysis import *
from hashlib import sha256
def checks():
    D={}
    for r in read('source/retention'):
        g=r['sample'];t=int(r['day'])
        if g!='X':assert F(r['M'])==M[g][t]and F(r['C'])==C[g][t]
    for name in ['axes','ink','independent','content','dual','retention']:
        assert read('source/'+name)
    assert len(axes)==24 and len(data)==24*23*5
    for (s,k),r in axes.items():
        y=list(map(F,r['ticksY'].split()));x=list(map(F,r['ticksX'].split()))
        assert len(y)==8 and len(x)==10
        assert max(abs(F(r['zero'])-F(r['uy'])*(130-20*j)-v)for j,v in enumerate(y))<F('0.8')*s
        assert max(abs(F(r['xt'])+F(r['sx'])*(50*j-50)-v)for j,v in enumerate(x))<F('1.6')*s
    selected=[r for r in read('runs')if r['time']=='early']
    idx={(r['padding'],r['anchors'],r['shape'],r['dates']):r['status']for r in selected}
    lp=read('source/independent');assert len(lp)==80
    for r in lp:
        assert (idx[r['padding'],r['mode'],r['shape'],r['dates']]=='fits')==(r['feasible']=='1')
    for td in ('03','07','37','037'):
        assert (idx['1','more','mono',td]=='fits')==(td!='037')
        assert idx['4','more','mono',td]=='fits'
    assert all(v['can_tie']=='0'for v in read('orders'))
    W=read('witness')
    assert len(W)==1071
    gains={};groups=defaultdict(list)
    for r in W:
        c=r['case'];d=int(r['off']);k=r['channel'];t=int(r['day']);n=r['label']
        x,l,h,g,y,v=map(F,[r[a]for a in ['input','low','high','gain','response','fitted']])
        assert (l,h)==hull(d,4 if c in ['main','added']else 1)[n]
        assert g>0 and l<=v<=h and v==g*y
        assert gains.setdefault((c,k,t),g)==g
        base={'U':200,'J':100,'D':13}.get(n,F('6.3')if n.endswith('L')else 13 if n.endswith('D')else 200 if c=='third_omitted'and n=='A3b'else 400)
        assert x==base*F(M[k[0]][t],C[k[0]][t])
        groups[c,k,d].append((x,y))
    for v in groups.values():
        assert all(a>b or u<=w for (a,u),(b,w)in permutations(v,2))
    for c,k,t in gains:
        assert gains[c,'Aa',t]*gains[c,'Bb',t]==gains[c,'Ab',t]*gains[c,'Ba',t]
    cert=read('certificate')
    assert len(cert)==5 and F('1.0954')<prod(F(r['exact'])for r in cert)<F('1.09541')
    assert len(read('rank'))==768 and all((r['status']=='fits')==('A3b'in r['half_labels'])for r in read('rank')if r['padding']=='1')
    print('Verified all 1071 witness entries, 80 LP results and five-factor contradiction')
if __name__=='__main__':
    checks()
    f=root/'source/frozen.md'
    if f.exists():
        items=[line.strip().split('  ')for line in f.read_text(encoding='utf8').splitlines()if line.startswith('    ')]
        assert len(items)>=25
        for code,path in items:assert sha256((root/path).read_bytes()).hexdigest()==code,path
        print(len(items),'files match the stored hashes.')
