"""Set membership under a common reference. See shortlist_plan.md and shared_plan.md."""
from prepare import *
from check_witness import scorer
import subprocess
def bounds(K,info,mode):
 V,U=(info[0],9*S) if mode=='rho'else (info[2],info[3])
 primary=1 if mode=='rho'else -1
 R=sorted(range(M),key=lambda i:-primary*V[i][()])
 assert len(set(c[()]for c in V))==M
 cut={}
 for r in csv.DictReader(open('source/limits%d.csv'%K,encoding='utf-8-sig')):
  if r['metric']!=mode:continue
  i,j=int(r['i']),int(r['j'])
  x,y=sorted([R.index(i),R.index(j)])
  sign=sgn(int(r['start']))
  val=sign*int(r['approx_min'if sign==1 else 'approx_max'])
  err=int(r['error']);assert abs(val)>err
  assert (val<0)==(r['status']=='both')
  cut[x,y]=(val-err,val+err)
 assert len(cut)==1540
 return R,cut,U

def construct(K):
 info=make(K)
 data={m:bounds(K,info,m)for m in ('rho','mae')}
 for size in range(1,M):
  same=set(data['rho'][0][:size])==set(data['mae'][0][:size])
  row=[K,size,int(same)]
  both=same
  for mode,(R,cut,U)in data.items():
   gap=min((lo,hi,x,y) for (x,y),(lo,hi)in cut.items()if x<size<=y)
   fixed=gap[0]>0;both=both and fixed
   row.extend([int(fixed),str(D(gap[0])/U),str(D(min(v[1]for (x,y),v in cut.items()if x<size<=y))/U),N[R[gap[2]]],N[R[gap[3]]]])
   if size not in [1,3,5,10]:continue
   cross=[(i,j) for (i,j),v in cut.items()if i<size<=j and v[1]<0]
   cases[K,mode,size]=[R,cross,[]]
   X=sorted(set(i for i,j in cross));Y0=sorted(set(j for i,j in cross))
   pmap={frozenset([i,j]):(i,j,h)for i,j,h in build(K,mode,info)}
   for n in range(1,min(len(X),len(Y0))+1):
    for out in itertools.combinations(X,n):
     for enter in itertools.combinations(Y0,n):
      if not all((i,j)in cross for i in out for j in enter):continue
      pairs=[pmap[frozenset([R[i],R[j]])] for i in out for j in enter]
      pairs=[(i,j,{k:v+int(not k)for k,v in h.items()})for i,j,h in pairs]
      name='set'+str(len(jobs))+'_'
      write_tables(K,name,pairs)
      jobs.append(name+str(K))
      cases[K,mode,size][-1].append((jobs[-1],n,out,enter))
  row.extend([int(both),*[','.join(N[i]for i in q[0][:size])for q in data.values()]])
  hits.append(row)
def write(path,header,body):
 with open(path+'.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(header.split());w.writerows(body)
def collect():
 direct=scorer()
 results=[];detail=[]
 for (K,mode,size),(R,cross,sub)in cases.items():
  def actual(mask):
   rank={i:t for t,i in enumerate(R)}
   for i,j,*_ in direct(mask,mode):
    x,y=sorted([i,j],key=R.index)
    rank[x]+=1;rank[y]-=1
   assert set(rank.values())==set(range(M))
   top=[N[i]for i in sorted(rank,key=rank.get)[:size]]
   return len(set(top)-{N[i]for i in R[:size]}),top
  possible={0:(0,0)}
  for name,n,out,enter in sub:
   found=None
   for line in Path('tmp',name+'.txt').read_text().splitlines():
    budget,z,mask=map(int,line.split(','))
    if z==n*n:
     assert mask.bit_count()==budget
     v,top=actual(mask)
     assert v>=n
     flipped={frozenset((i,j)) for i,j,*_ in direct(mask,mode)}
     assert all(frozenset((R[x],R[y]))in flipped for x in out for y in enter)
     if n not in possible or budget<possible[n][0]:possible[n]=budget,mask
     found=budget,mask;break
   detail.append([K,mode,size,n,','.join(N[R[i]]for i in out),','.join(N[R[j]]for j in enter),*(found if found else ['unreachable',''])])
  for budget in [0,1,5,10,K,'all']:
   if budget=='all':mask=2**K-1;v,top=actual(mask)
   else:
    v=max(t for t,(b,_)in possible.items()if b<=budget)
    mask=possible[v][1];count,top=actual(mask);assert count==v
   results.append([K,mode,size,budget,len(cross),v,possible.get(1,[''])[0],possible.get(2,[''])[0],mask,','.join(top)])
   if budget==K:print(K,mode,size,len(cross),possible)
 write('shortlist','K mode size budget cross_pairs replacements min_for_one min_for_two mask top',results)
 write('crossings','K mode size count old_group new_group upper_first_budget example_mask',detail)
if __name__=='__main__':
 audit()
 hits=[];cases={};jobs=[]
 for K in [47,53]:construct(K)
 write('cuts','K size same_at_origin rho_fixed rho_min_low rho_min_high rho_inside rho_outside mae_fixed mae_min_low mae_min_high mae_inside mae_outside shared_list rho_start mae_start',hits)
 subprocess.run(['java','-Xmx1g','-cp','tmp','Joint','solve','6',*jobs],check=True,stdout=subprocess.DEVNULL)
 collect()
 print('shared:',[(r[0],r[1])for r in hits if r[-3]])
