"""Classify summaries under two competing interpretations, never by optimizer failure."""
from core import *
from four import root,projection
from positive3 import angle,residual
from centers import arc
import pcheck

def amgm(B,n,sd):
    # Normalize x,z by their means. Lower bound the std error of their sum.
    (a,A),(b,D),(c,C),(u,U),(v,V),(w,W)=B
    t=n if sd else 1;j=n-1
    H=b/(A*C);M=V/(A*C*root(F(t))[0])
    if H<j*M:return False
    L=(u*u/A**2+w*w/C**2)/t+2*(H-1)/j
    if L<=0:return False
    return root(L)[0]>2-(4*root(H-j*M)[0]+(2*n-4)*root(H+M)[0])/n

def tri(B,sd):
    (a,A),(b,D),(c,C),(u,U),(v,V),(w,W)=B
    t=3 if sd else 1
    rt=root(F(t))[0]
    # F >= (Z*u)^2+(X*w)^2+t*XZ*(Y-XZ)-(v+u*w/rt)^2
    # Separate concavity in X and Z and increasing partials in u,w
    if a*a*t<=U**2 or c*c*t<=W**2:return False
    if u*(c*c-W**2/rt**2)<=W*V/rt or w*(a*a-U**2/rt**2)<=U*V/rt:return False
    return all((x*w)**2+(z*u)**2+t*x*z*(b-x*z)>(V+u*w/rt)**2 for x,z in product((a,A),(c,C)))

def sample_ok(r,n,sd,B,q):
    assert len(q)==2*n
    x=[F(r['X'])*a for a in q[:n]];z=[F(r['Z'])*b for b in q[n:]];y=[a*b for a,b in zip(x,z)]
    return min(x+z)>0 and all(lo<sum(k)/n<hi and ll**2<sum((v-sum(k)/n)**2 for v in k)/((n-1)*(1 if sd else n))<hh**2 for k,(lo,hi),(ll,hh)in zip([x,y,z],B[:3],B[3:]))
def bank():
    return [(e.get('table',tab),e['row'],int(e.get('n',0)),int(e['sd']),list(map(F,e['normalized'].split()))) for tab,name in [('reported','witness'),('external','external_witness'),('extra','extra')] for e in inp(name)]
def decide(tab,r,n,sd,width,bank):
    i=int(r['row']);B=box(r,width)
    assert min(l for l,h in B)>0
    test=realtest(B,n,sd)
    if test=='open' and n>=3 and amgm(B,n,sd):test='sum'
    if test=='open' and n==3 and tri(B,sd):test='triangle'
    if test=='open' and n==3 and not sd and tab=='reported' and i==7 and angle(B)>0:test='phase'
    if test=='open' and n==4 and not sd and (i==18 and width==F(1,2)or i==15 and width==1) and projection(B,i):test='projection'
    if test=='open' and n==3 and not sd and tab=='external' and i==7 and residual(B)>0:test='triangle'
    if test=='open' and width==0:
        for idx,(a,b,c,d,q)in enumerate(bank,1):
            if (a,b,c or n,d)==(tab,r['row'],n,sd) and arc(r,n,sd,q):
                return 'yes','arc',idx
    hits=[idx for idx,(a,b,c,d,q)in enumerate(bank,1) if (a,b,c or n,d)==(tab,r['row'],n,sd) and sample_ok(r,n,sd,B,q)]
    assert test=='open'or not hits
    state='yes'if hits else 'unknown' if test=='open' else 'no'
    return (state,'sample' if hits else test,hits[0]if hits else '')
def study():
    q=bank()
    put('certificates','id table row n sd normalized',[[k,a,b,c or next(r['n']for r in inp('source/reported')if b==r['row']),d,' '.join(map(str,e))]for k,(a,b,c,d,e) in enumerate(q,1)])
    out=[]
    for tab,sd,n0 in [('reported',0,None),('external',1,3),('reported',1,None),('external',1,2),('external',0,3)]:
        for w in (F(0),F(1,2),F(1)):
            g=[]
            for r in inp('source/'+tab):
                n=n0 or int(r['n']);B=box(r,w)
                z=prop(B)
                if tab=='reported':assert tuple(z)==pcheck.certify(B)[0]
                label,why,key=decide(tab,r,n,sd,w,q)
                g.append((tab,r['block'],int(r['row']),n,'SD' if sd else 'SEM',str(w),*z,label,why,key))
            out+=g
            print(tab[0],sd,n0,w,[sum(v[j]for v in g)for j in (6,7,8)],Counter(x[9]for x in g),'unknown',[x[2]for x in g if x[9]=='unknown'])
    put('classification','table block row n error width mean P P_free R reason certificate',out)
if __name__=='__main__':study()
