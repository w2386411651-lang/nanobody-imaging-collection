"""Exploratory reverse direction as a stronger comparator."""
from paired import *
def run():
 rows=[]
 for name in ('F','F_clear','J','J_no10','J_clear','J_complete_below','J_tail_no10'):
  b=cases[name];a=roles(name[0]);r=a[0][1][::-1]
  for e in (2,5):
   m=losses(b,e);v=max(m[r])
   for ty,o in a[1:]:
    if ty=='onset':continue
    for extra in ((0,Q(1,2),1,2,5)if e==2 else (0,)):
     hi=max_diff(b,o,r,e,extra)[0];lo=-max_diff(b,r,o,e,extra)[0]
     rows.append((name,e,ty,dec(extra),dec(v),dec(max(m[o])),*inv(b,r,e)[:2],dec(lo),dec(hi)))
 put('reverse.csv','case px model extra_pp_for_delta reversed_Tm_base_loss model_base_loss reversed_wrong resolved lo hi',rows)
if __name__=='__main__':run()
