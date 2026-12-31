"""Computed endpoints for the report. Never assign undocumented memberships."""
from shared import *
def run():
 results=[];by=[]
 for a,b in pairs:
  for mode in ['lab','separate','new','attach','method','method_label']:
   if mode in ['method','method_label']:v=[t for t in read('method')if t['rule']==mode]
   elif mode=='attach':v=read('attachment')
   else:v=[t for t in read('partitions')if t['assumption']==mode]
   w=[t for t in v if t['left']==a and t['right']==b]
   def span(w):
    x=min(F(t['low'])for t in w);y=max(F(t['high'])for t in w)
    return x,y,x-F(1,100),y+F(1,100)
   results.append((a,b,mode,*span(w)))
   if 'members_attached'in w[0]:
    for j in range(14):by.append((a,b,mode,j,*span([t for t in w if int(t['members_attached'])==j])))
 assert all(loss(r,m)>1 for r in data for m in models)
 out('ranges','left right rule low high low_round high_round',results)
 out('by_attachment','left right rule attached low high low_round high_round',by)
 def delta(g):return average([average([F(difference(r,'final','jan'),100)for r in q])for q in g])
 m=delta(M.values());s=delta([v for v in D.values()if len(v)==1])
 out('weight','multi_diff single_diff threshold empirical_weight',[(m,s,m/(m-s),F(5,14))])
if __name__=='__main__':run()
