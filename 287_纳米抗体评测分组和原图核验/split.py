from common import *
def generate():
 sets={'key16':K,'core45':C,'both51':{int(t['row118'])for t in P.values()if t['row118']and t['row83']},'trace59':T,'panel57':set(),'agree57':A}
 groups={k:{int(R[j]['catalog'])for j in v}for k,v in sets.items()}
 groups['panel57']={i for i,r in P.items()if r['row83']}
 def pair(r):return D(r['actual']),D(r['archived'])
 u=[pair(r)for r in H];v={i:pair(r)for i,r in P.items()}
 full=[(tag,len(s),*map(f,stats(*zip(*s))))for tag,s in [('held',u),('entire',list(v.values()))]]
 save('archive','group n r mae rmse r2',full)
 edges=[];candidates=[];base={}
 for mode in ['actual','actual_archived']:
  for tol in ['0','0.00001','0.0001','0.005','0.05','0.5']:
   e=D(tol)
   g={j:[i for i,(t,z)in v.items()if abs(y-t)<=e and(mode=='actual'or abs(x-z)<=e)]for j,(y,x)in enumerate(u,1)}
   n=len(matching(g,set(P)))
   if mode!='actual'and tol=='0.00001':
    assert n==len(u) and all(len(t)==1 for t in g.values())
    base={j:w[0]for j,w in g.items()}
   r=[mode,tol,n]
   candidates.append([mode,tol,*[sum(min(2,len(h))==k for h in g.values())for k in range(3)]])
   for h in groups.values():
    if n!=len(u):r+=['',''];continue
    r+=[n-len(matching(g,set(P)-h)),len(matching(g,h))]
   edges.append(r)
 save('split','mode tolerance max_match '+' '.join(k+'_'+m for k in groups for m in ['min','max']),edges)
 save('local','mode tolerance none unique multiple',candidates)
 save('mapping','ordinal id',[*base.items()])
 print(full);print(*edges,sep='\n')
 print('Candidate degrees',candidates)
 return base
def panel(mapping):
 V={int(P[i]['row118'])for i in mapping.values()if P[i]['row118']}
 L=U-T
 b=[]
 for name,s in [('full',U),('outside',L),('trace',T),('held',V),('held_agree',V&A),('restored',V|L),('restored_agree',(V&A)|L),('remainder',T-V),('core_held',C&V),('core_nonheld',C-V),('core_keep',U-(C-V)),('only16',U-(K-V))]:
  for kind,allowed in [('original',set()),('core',C),('catalog',T)]:
   sw={i:R[i]['other']for i in s&allowed}
   for k,v in zip(models,eval_scores(s,sw)):
    b.append([name,kind,k,len(s),len(sw),*[f(t)for t in v]])
 save('scores','group reference model n switches r mae rmse r2',b)
 save('strata','row118 trace agree core key16 held exact_NBsTem',[[i,*[int(i in a)for a in (T,A,C,K)],int(i in V)if i in T else '',int(D(R[i]['NBsTem'])==D(R[i]['actual']))]for i in sorted(U)])
 print('Held intersections',len(V),len(V&A),len(V&C),len(V&K))
 for r in b:
  if r[0]in ('restored','held','held_agree','restored_agree','remainder')and r[2]!='DeepSTABp':print(r[:8])
if __name__=='__main__':panel(generate())
