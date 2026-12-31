"""First possible tie and infimum of reversals in a common pixel box.
Analytic expression checked against fitted centers from paired.max_diff."""
from paired import *
from rank_bounds import formula,thresholds,parts as raw_parts
def parts(b,o,v):return raw_parts({u:D[u]for u in b},o,v)
def run():
 z=[];w=[]
 for name in ('F','F_clear','F_strict','J','J_no10','J_no11','J_clear','J_complete_below','J_tail_no10'):
  b=cases[name];p=b[0][0];a=roles(p);ref=a[0][1];zero,top,l,h=axis(p)
  for ty,o in a[1:]:
   if ty=='onset':continue
   for crit,v in [('Tm',ref),('reverse',ref[::-1])]:
    m,edges=parts(b,o,v)
    eq,flip=thresholds([D[u]for u in b],o,v)
    assert flip is not None and 2*(flip+1)<zero-top
    assert 0<=eq<=flip
    upper=lambda r:formula(m,edges,r)
    assert upper(eq)>=0 and (not eq or upper(eq-Q('0.001'))<0)
    assert upper(flip+Q('0.001'))>0 and (not flip or upper(flip)==0)
    for r in {eq,flip,flip+1,Q(2),Q(5)}:
     d,ys=max_diff(b,o,v,r)
     assert d==upper(r)*(h-l)/(zero-top+(-2 if d>0 else 2)*r)/2
     if r in (eq,flip,flip+1)and name in ('J','F')and (crit=='reverse')==(p=='J'):
      for (_,i),row in zip(b,ys):
       for k,y in row.items():w.append((name,ty,crit,str(r),i,k,str(y)))
    unit=(h-l)/(zero-top)
    z.append((name,ty,crit,dec(eq),dec(flip),dec(eq*unit),dec(flip*unit),dec(max(Q(0),eq-2)*unit),dec(max(Q(0),flip-2)*unit),str(eq),str(flip)))
 put('radius.csv','case model reference tie_px worse_inf_px tie_pp worse_inf_pp more_to_tie more_to_worse tie_exact worse_exact',z)
 put('radius_witness.csv','case model reference px pos series y',w)
if __name__=='__main__':run()
