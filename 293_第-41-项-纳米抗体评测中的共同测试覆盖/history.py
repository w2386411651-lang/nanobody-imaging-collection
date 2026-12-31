"""Only original folds have predictions. Directional scoring, 12 integer ticks per pair."""
from cover import *
from protect import papers
import hashlib,gzip,json,numpy as np
from decimal import Decimal as D
from fractions import Fraction as Q
from statistics import mean
def load_inputs():
 ar=Path('source/numbers.json.gz').read_bytes()
 assert hashlib.sha256(ar).hexdigest()=='e58f51bcadfa46733c1c5c7db07cfc12afc076317cd945494880bf872719ed1c'
 z=json.loads(gzip.decompress(ar),parse_float=D)
 assert z['F']==list(map(list,zip(*load()[0])))
 assert z['groups']==load()[1]
 assert len(z['Y'])==640
 return z
def run():
 z=load_inputs();P=z['P'][:56];N=z['names'][:56];Y=z['Y'];F=z['F']
 person={int(x['row'])-1:(x['doi'],x['method'])for x in read('source/papers')}
 assert len(person)==403
 i0,j0=[],[]
 org={k:h+1 for h,(k,_)in enumerate(papers())}
 group=[];controls=set();info={}
 for i,j in combinations(person,2):
  if Y[i]==Y[j]:continue
  if Y[i]<Y[j]:i,j=j,i
  i0.append(i);j0.append(j)
  b=org[person[i]]if person[i]==person[j]else 0
  group.append(b)
  if person[i][1]==person[j][1]:
   stratum=(person[i][1],sum(Y[i]-Y[j]>=k for k in [2,5,10]))
   if b:info[len(group)-1]=stratum
   else:controls.add(stratum)
 names=list(range(56));x,y=np.array(i0),np.array(j0)
 grp=np.array(group);same=np.array(F)[:,x]==np.array(F)[:,y]
 mask=grp>0;cov=same.any(0);paired=mask&cov
 matched=np.zeros_like(mask);matched[[i for i,k in info.items()if k in controls]]=True
 assert int(mask.sum())==len(info)
 print('Different values',len(x),'by hits',np.bincount(same.sum(0)))
 print('Within',mask.sum(),'by hits',np.bincount(same.sum(0)[mask]),'matched',matched.sum(),(matched&cov).sum())
 B=sorted(set(grp[mask]));A=sorted(set(grp[paired]));key={u:k[0]for k,u in org.items()}
 print('Blocks',len(B),len(A),'DOIs',len(set(key[v]for v in A)),'losses',[v for v in B if v not in A])
 countrows=[]
 for u in sorted(org.values()):
  a=grp==u
  countrows.append([u,int(a.sum()),*np.bincount(same.sum(0)[a],minlength=4),int((a&cov).sum()),*same[:,a].sum(1)])
 write('observed','block different zero one two three covered r1 r2 r3',countrows)
 def score(q,m):return Q(int(q[m].sum()),int(m.sum())*12)
 def blocks(q,m):
  return {u:score(q,m&(grp==u))for u in set(grp[m])}
 raw=read('source/model_settings')
 assert len(raw)==224
 baseline={(r['setting'],r['repeat']):r for r in raw}
 result=[];byblock=[]
 metrics='pooled_avg old_matched full_block full_pair covered_avg_block covered_all_block common_block common_pair matched_common all403_common r1_block r2_block r3_block'.split()
 for k in names:
  d=P[k];p=np.array(d,float)
  votes=np.sign(p[:,x]-p[:,y]).astype(int)+1
  avg=6*(np.sign(p.mean(0)[x]-p.mean(0)[y]).astype(int)+1)
  for v,q in zip(['average','r1','r2','r3'],[avg,*[6*b for b in votes]]):
   b=baseline[N[k],v]
   assert abs(float(b['pooled'])-q.mean()/12)<1e-10
   assert abs(float(b['within'])-float(mean(blocks(q,matched).values())))<1e-10
   assert abs(float(b['pair_within'])-float(score(q,matched)))<1e-10
  def macro(q,m):return mean(blocks(q,m).values())
  each=votes.sum(0)*2
  joint=(votes*same).sum(0)*6//np.maximum(1,same.sum(0))
  byblock.append(blocks(joint,paired))
  values=[score(avg,np.ones_like(mask)),macro(avg,matched),macro(avg,mask),score(avg,mask),macro(avg,paired),macro(each,paired),macro(joint,paired),score(joint,paired),macro(joint,matched&cov),score(joint,cov),*[macro(6*v,m&mask)for v,m in zip(votes,same)]]
  result.append(values)
 def ranked(col):return [1+sum(w>v for w in col)for v in col]
 ranks=list(map(ranked,zip(*result)))
 base=['SVR/esm1b','GPR/esm1b','SVR/esm2_t30','GPR/vhse','GPR/esm2_t30']
 r0=[N.index(b)for b in base]
 rev=[]
 for u,a in enumerate(metrics):
  top=[N[k]for k in sorted(names,key=ranks[u].__getitem__)if ranks[u][k]<=5]
  print(a,len(set(top)&set(base)),top,[ranks[u][k]for k in r0])
  for v,b in enumerate(metrics):
   flip=sum((ranks[u][i]-ranks[u][j])*(ranks[v][i]-ranks[v][j])<0 for i,j in combinations(names,2))
   tie=sum(ranks[u][i]==ranks[u][j]or ranks[v][i]==ranks[v][j]for i,j in combinations(names,2))
   rev.append([a,b,flip,tie])
 write('reversals','from to reversals either_tied',rev)
 leave=[];rr=[]
 for doc in sorted(set(key[v]for v in A)):
  val=[mean(t[v]for v in A if key[v]!=doc)for t in byblock];rank=ranked(val);rr.append(rank)
  leave.append([doc,*rank])
 write('omissions','doi '+' '.join(N),leave)
 cols='model prior5 '+' '.join(metrics)+' '+' '.join('rank_'+k for k in metrics)+' loo_min loo_max loo_top5'
 write('history',cols,[[N[i],int(i in r0),*map(float,result[i]),*[r[i] for r in ranks],min(r[i]for r in rr),max(r[i]for r in rr),sum(r[i]<=5 for r in rr)]for i in names])
 write('within','block '+' '.join(N),[[int(k),*[float(b[k]) for b in byblock]] for k in A])
 print('omissions',len(rr),'top5 count',min(sum(i<=5 for i in r) for r in rr),max(sum(i<=5 for i in r)for r in rr))
 print('repeats',[((mask&w).sum(),len(set(grp[mask&w])))for w in same])
if __name__=='__main__':run()
