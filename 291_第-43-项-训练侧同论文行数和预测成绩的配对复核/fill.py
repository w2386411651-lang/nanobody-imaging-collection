"""Fill 235 rows with no DOI map. Require their signatures not to mimic any mapped source."""
from polish import *
from guard import rules,allowed
def make(r,name):
 Z=load0(r,name)
 codes=list(product(B,repeat=r));known={i:Z[src[i]]for i in I}
 busy=set((F[i]if r==3 else (),known[i]) for i in I)
 pool=defaultdict(list)
 for i in U:
  if i not in known:pool[(G[i],F[i]if r==3 else ())].append(i)
 masks=rules(Z)
 sel=[(key,code)for key in pool for code in codes if (key[1],code)not in busy and (name!='strong' or allowed(key[1],masks[code]))]
 print(len(sel),'variables',flush=True)
 S=list(product(sorted(set(k for k,p in pool)),range(r),B));d=len(sel)+len(S)
 aa=[];bb=[];vv=[];lo=[];hi=[]
 def add(ix,l,h):
  aa.extend([len(lo)]*len(ix));bb.extend(ix);vv.extend(ix.values());lo.append(l);hi.append(h)
 for k,v in pool.items():add({i:1 for i,(j,c)in enumerate(sel)if j==k},len(v),len(v))
 for t,a in product(range(r),B):
  nt=213+int(a==0)-sum(c[t]==a for c in known.values())
  add({i:1 for i,(j,c)in enumerate(sel)if c[t]==a},nt,nt)
 for u,(k,t,a)in enumerate(S):
  e=cap[k][a]-sum(G[i]==k and z[t]==a for i,z in known.items())
  add({i:1 for i,(j,c)in enumerate(sel)if j[0]==k and c[t]==a}|{len(sel)+u:-1},-640,e)
 mat=coo_matrix((vv,(aa,bb)),shape=(len(lo),d)).tocsr()
 res=milp([0]*len(sel)+[1]*len(S),integrality=np.ones(d),bounds=Bounds(0,640),constraints=LinearConstraint(mat,lo,hi),options={'time_limit':25,'mip_rel_gap':0})
 print(res.message,res.fun,flush=True)
 if res.x is None:return
 w=known.copy()
 for (k,c),x in zip(sel,res.x):
  for u in range(round(x)):w[pool[k].pop()]=c
 assert sorted(w)==list(U)
 print('total cost',sum(max(0,sum(G[i]==k and w[i][t]==a for i in U)-cap[k][a])for k,t,a in product(cap,range(r),B)))
 for t in range(r):
  assert Counter(w[i][t]for i in U)=={0:214,1:213,2:213}
 assert all(w[i]!=w[j]for i in I for j in U if src.get(j)!=src[i]and (r==4 or F[i]==F[j]))
 out('strong3'if name=='strong'else 'design%d'%r,'row '+' '.join('s%d'%(t+1)for t in range(r)),[(i,*w[i])for i in U])
if __name__=='__main__':make(int(sys.argv[1]),sys.argv[2])
