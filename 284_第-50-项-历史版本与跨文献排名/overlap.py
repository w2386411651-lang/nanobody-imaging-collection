"""Sensitivity to previously recorded 83-to-118 index links."""
from shared import *
from study import metric
def run():
 flags=read('source/links83')
 assert [r['row']for r in data]==[v['row']for v in flags]
 mask={v['row']for v in flags if int(v['has_link'])}
 assert len(mask)==46
 records=[];aggs=[]
 for name,pred in [('linked',lambda r:r['row']in mask),('unlinked',lambda r:r['row']not in mask),('clean_groups',lambda r:not any(t['row']in mask for t in G[r['group']]))]:
  sel=[r for r in data if pred(r)]
  g=defaultdict(list)
  for r in sel:
   if r['group']in D:g[r['group']].append(r)
  for code,groups in [('row',[sel]),('doi_row',[sum(g.values(),[])]),('doi_group',list(g.values()))]:
   if not groups or not groups[0]:continue
   err=[average([metric(x,m)[0]for x in groups])for m in models]
   aggs.append((name,code,sum(map(len,groups)),len(g)if code!='row'else '',*err,err[0]-err[1],err[1]-err[3]))
  for label,v in g.items():
   records.append((name,label,len(v),*[metric(v,m)[0]for m in models]))
 out('overlap','subset weight rows DOI first final printed jan july early_minus_final final_minus_jan',aggs)
 out('overlap_groups','subset group rows first final printed jan july',records)
if __name__=='__main__':run()
