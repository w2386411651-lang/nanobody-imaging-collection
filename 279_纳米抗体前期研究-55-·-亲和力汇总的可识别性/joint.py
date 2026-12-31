"""Can P and R hold for precisely the SAME six summaries?"""
from study import *
def run():
    frames={(r['table'],r['row']):list(map(F,r['directions'].split())) for r in inp('frame')}
    out=[];proof=[]
    for tab,sd in [('reported',0),('external',1)]:
        for width in (F(1,2),F(1)):
            for r in inp('source/'+tab):
                n=int(r['n']);t=n if sd else 1;j=n-1
                B=box(r,width);(a,A),(b,D),(c,C),(u,U),(v,V),(w,W)=B
                pp=prop(B)[1];rr=decide(tab,r,n,sd,width,bank())[0]
                assert rr!='unknown'
                code='neither' if not pp and rr=='no' else 'P_only' if rr=='no' else 'R_only' if not pp else 'both'
                gap=''
                if code=='both':
                    # h=0. Divide 2*(c*u)^2 <= 2*v*R+R^2 by 2*(c*u)^2.
                    K=root(F(j*(n-2),2*t))[1]*W if n>2 else F(0)
                    gain=(2*V*K/u+K*K)/(2*c*c)
                    gap=str((10**6*gain).__ceil__())+'/1000000'
                    if gain<1:code='distinct'
                    else:
                        q=frames[tab,r['row']]
                        BB=box(r,F(1) if sd else F(1,2))
                        z=pcheck.search(BB,True);x,y,g,i,o,k=z
                        assert y==x*g and (x*k)**2==o**2+(g*i)**2
                        assert all(l<m<h for m,(l,h)in zip(z,B))
                        m=arc(dict(zip('XYZuvw',z)),n,sd,q)
                        assert m
                        code='identical'
                        proof.append((tab,r['row'],str(width),*map(str,z),m))
                out.append((tab,r['block'],r['row'],str(width),code,gap))
    put('joint','table block row width status ratio_upper',out)
    put('coincidence','table row width X Y Z u v w arc_denominator',proof)
    for k in ['1/2','1']:
        for group in ['AB','CD','E','ABCD']:
            print(k,group,Counter(r[4]for r in out if r[1]in group and r[3]==k))
if __name__=='__main__':run()
