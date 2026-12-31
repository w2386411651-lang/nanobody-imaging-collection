"""Supplementary exact counts, including the unidentifiable original permutations."""
from cert import *
from focus import dy
from math import factorial
plans=[('T32','main',1,[34,33,37]),('T42','second',2,[46,44,48]),('U2','main',1,[8,9]),('U2','free',1,[8,9])]
def tally(P):
 out={}
 for k,style,h,chosen in plans:
  p=P[k];ident=(0,1,2);L=list(permutations(ident));records=[]
  good=0
  for perms in product(L,repeat=len(chosen)-1):
   orders=dict(zip(chosen,[ident,*perms]))
   def rule(i,j,u,v):
    if i in orders and j in orders:
     return [(u[l],v[r])for l,r in zip(orders[i],orders[j])]
    if conservative:return [(max(u),min(v))]
    return zip(sorted(u),sorted(v))
   conservative=True
   strong=Model(p,style,'all',rule)
   feasible=strong.box(F(h),F(h))
   if feasible:
    good+=1;excluded=None
   else:
    conservative=False
    weak=Model(p,style,'rank',rule)
    try:excluded=cover(weak)
    except AssertionError as err:
     print(k,style,orders,err,flush=True);raise
   records.append(dict(order=[''.join(str(i+1)for i in w)for w in perms],witness=feasible,excluded=excluded))
  total=6**(strong.n-1);yes=good*6**(strong.n-len(chosen))
  out[k+' '+style]=dict(rows=chosen,at=h,yes=yes,total=total,records=records)
  print(k,style,yes,total,flush=True)
 # Explicit counter-order above the PD-L1 upper threshold using a single column
 m=Model(P['P3_9'],'free','all',lambda i,j,u,v:[(max(u),min(v))]if i in (2,5)and j in (4,9)else [])
 out['P3_9 four rows']=cover(m,dy('1.6380546'),TWO)
 print(out['P3_9 four rows'])
 dump('permutations',out)
if __name__=='__main__':tally(get('panels'))
