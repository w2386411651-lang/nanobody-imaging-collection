from orders import *
from band import bound,rep
def confirm():
 rows=[]
 for p,k,ix,iy in [('G',6,0,-1),('H',2,0,-1),('G',7,1,-1)]:
  raw=bounds(p,k);top,low=raw[ix],raw[iy]
  for e in (2,5,10,20):
   g=top[0]-e,top[1]+e,low[0]-e,low[1]+e
   for q in (2,3):
    rs=[rep(g,Y[p]+x,3617+y,K[p],q)for x,y in corners(e)]
    rows.append((p,k,e,q,*g,*bound(p,g,e)[:2],min(t[0]for t in rs),min(t[1]for t in rs)if p=='G'else ''))
 emit('band_pair','panel pos px divisor higher_top higher_bottom lower_top lower_bottom gap half_gap replicate_gap weaker_gap',rows)
def clique():
 out=[];wits=[]
 for e in (2,5,10,20):
  C=precalc(e)
  for name in ['all','clear','no_cross','strict']:
   block=names[name];D=conflict(C,block)
   sets=[{i for i,v in enumerate(D)if v[j]==0}for j in range(len(block))]
   # For the main margin, explicitly use a clique of readable, nonduplicated positions.
   subset=[('G',3),('G',4),('H',2),('H',6),('I',4),('I',5)]
   if e==2:
    assert set(subset)<=set(block)
    for x,y in combinations(subset,2):
     assert not sets[block.index(x)]&sets[block.index(y)]
     d,a,b=max((min(C[x][a,b],C[y][b,a]),a,b)for a,b in itertools.permutations(blue,2))
     assert d>0
     if name=='strict':wits.append((*x,*y,a,b,float(C[x][a,b]),float(C[y][b,a])))
   for a,b in pairs:
    l,t=max((C[t][a,b],t)for t in block);r,s=max((C[t][b,a],t)for t in block)
    out.append((name,e,a,b,*t,float(l),*s,float(r),float(max(0,min(l,r))/2)))
 emit('two_sides','selection px X Y panel1 pos1 guaranteed_X_minus_Y panel2 pos2 guaranteed_Y_minus_X either_error',out)
 emit('clique','panel1 pos1 panel2 pos2 X Y X_minus_Y_first Y_minus_X_second',wits)
if __name__=='__main__':confirm();clique()
