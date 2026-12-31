from joint import *
from itertools import combinations
TD=[[0,3],[0,7],[3,7],days]
def subset(mat,td):
    return {k:{(i,j):mat[k][i,j]for i,j in product(td,repeat=2)}for k in keys}
def name(td):return ''.join(map(str,td))
def setup(zz,qm,p,mode,missing=(),xmode='label'):
    return graph(zz,qm,p,mode,missing,xmode)
def test(mat,td):
    z,b,v,g=solve(subset(mat,td),td)
    return [z,b,'' if v is None else float(v)]
def style(p):return 'mono'if p is None else 'limited'
def rows():
    for e,sub,mode,p in product(range(9),['one','early','all'],['core','more','tops'],[None,1]):
        zz=win(e,{'one':[0],'early':offs[:9],'all':offs}[sub])
        mat,w=setup(zz,qdict(),p,mode)
        for td in TD:
            yield [e,sub,mode,style(p),name(td),*test(mat,td)]
def scenario():
    for e,mode,p in [(1,'more',None),(4,'more',None),(4,'core',None),(4,'core',1)]:
        def comp(zz,key,inp,Q):
            m,w=setup(zz,Q,p,mode)
            for td in TD:yield [e,mode,style(p),key,inp,name(td),*test(m,td)]
        for key in ['ratio','peak','conc','unit']:
            yield from comp(win(e),'denominator',key,qdict(key))
        for choice in product([-1,1],repeat=4):
            yield from comp(win(e),'corners',''.join('H'if x>0 else 'L'for x in choice),qdict('ratio',choice))
        for c,r,src in product([195,220,235],[1,2,3],[0,1,2]):
            if (c,r)not in [(220,1),(220,2),(220,3),(195,2),(235,2)]:continue
            yield from comp(win(e,cut=c,r=r,src=src),'vision',f'v{c}_{r}_{src}',qdict())
        for d in offs[:9]:
            yield from comp(win(e,[d]),'one',d,qdict())
            yield from comp(win(e,[t for t in offs[:9]if t!=d]),'drop',d,qdict())
        for block in [offs[:3],offs[3:9],offs[:9]]:
            z=win(e,block)
            wide={k:(min(r[k][0]for r in z.values()),max(r[k][1]for r in z.values()))for k in set.intersection(*[set(u)for u in z.values()])}
            yield from comp({0:wide},'independent_time',str(block[0])+'to'+str(block[-1]),qdict())
def certificates(e,p,mode,td,zz=None,qv=None,missing=(),xmode='label'):
    if zz is None:zz=win(e)
    if qv is None:qv=qdict()
    mat,w=setup(zz,qv,p,mode,missing,xmode)
    z,b,v,g=solve(subset(mat,td),td)
    assert z!='individual'
    for k in keys:
        c,f=close(subset(mat,td)[k],td,w[k])
        for i,j in permutations(td,2):
            yield [e,mode,style(p),name(td),k,i,j,float(c[i,j]),str(c[i,j]),'/'.join(f'{d}:{a}:{b}'for d,a,b in f.get((i,j),[]))]
def witness(code,e,p,mode,td,miss=(),qm=None,xmode='label'):
    zz=win(e);qv=qdict() if qm is None else qm
    mat,w=setup(zz,qv,p,mode,miss,xmode)
    z,b,v,G=solve(subset(mat,td),td)
    assert G is not None,(z,b,e,td)
    for d,r in zz.items():
        for k in keys:
            P=[(t,x*qv[k[0]][t],l,h,n)for t in td for x,l,h,n in records(r,k,t,mode,miss,xmode)]
            for t,x,l,h,n in P:
                val=max(a/G[k][s]*factor(y,x,p) for s,y,a,_,_ in P)
                y=val*G[k][t]
                assert l<=y<=h
                yield [code,d,k,t,n,str(x),str(l),str(h),str(G[k][t]),str(val),str(y),float(y)]
def output():
    write('runs','padding time anchors shape dates status direction limit',rows())
    write('sensitivity','padding anchors shape test setting dates status direction limit',scenario())
    hed='padding anchors shape dates channel earlier later lower exact links'
    cases=[(4,None,'core'),(4,1,'core'),(4,None,'more'),(1,None,'more')]
    write('constraints',hed,(r for case,td in product(cases,TD)for r in certificates(*case,td)))
    write('witness','case off channel day label input low high gain response fitted numeric',
        (r for setting in [('main',4,None,'core',days),('added',4,None,'more',days),('third_omitted',1,None,'more',days,['A3b']),('pair03',1,None,'more',TD[0]),('pair07',1,None,'more',TD[1]),('pair37',1,None,'more',TD[2])]
         for r in witness(*setting)))
    write('intervals','padding off time label low high',
        ([e,d,100+d*2.05,k,float(l),float(h)]for e in [0,1,2,4,6,8]for d,r in win(e,offs).items()for k,(l,h)in r.items()if k!='D'))
    write('ratio','padding off day lower upper',([e,d,t,*map(float,ratios(r,t))]for e in range(9)for d,r in win(e,offs).items()for t in days))
if __name__=='__main__':output()
