"""Check the numerical test entries in supplementary tables S3 and S4."""
from audit import *
from collections import Counter
def main():
 t,u=json.loads(Path('source/supplement.json').read_bytes())
 raw=score(Y);three=smallfmt(raw).reshape(102,3,3,4).mean(2);pooled=score(Y,pool())
 dec=lambda x,n:abs(x-n[0])<=.5000001*10**(-n[1])
 rows=[];pos=[];q=[];pairs=[]
 for r in t[1:]:
  emb={'ESM-2':'esm2_t30','NanobodyBuilder2':'nanobuilder'}.get(r[3],r[3].lower().replace('-',''))
  name={'Huber':'huber','Ridge':'ridge','Elastic-Net':'elasticnet'}.get(r[4],r[4])+'/'+emb
  i=N.index(name);pos.append(i)
  for k,z,d in zip([2,0,1,3],r[5:], [3,3,2,2]):
   x,y=[float(a.strip())for a in z.split('±')]
   e=R[i,k];f=R[i,k+4];g=three[i,:,k].std();h=pooled[i,:,k].std()
   rows.append([name,keys[k],x,y,e,f,g,h,int(dec(e,(x,d))),int(dec(f,(y,d))),int(dec(g,(y,d))),int(dec(h,(y,d)))])
  pairs.append([int(r[0]),name,R[i,0],raw[i,:,0].mean(),three[i,:,0].std(),R[i,4]])
 assert set(pos)==set(range(56))
 output('supp3','model metric paper_mean paper_sd archived_mean archived_sd repeats_sd pooled_sd mean_ok archive_sd_ok repeats_sd_ok pooled_sd_ok',rows)
 for k in keys:
  z=[r for r in rows if r[1]==k]
  print(k,np.sum([r[-4:]for r in z],0),[(r[0],r[2:6])for r in z if not r[-4]or not r[-3]][:3])
 print('rank contradictions',sum(R[i,0]<R[j,0] for i,j in itertools.combinations(pos,2)))
 for r in u[2:]:
  if r[0]:series={'a':'true_top','b':'div_emb','c':'div_reg'}[r[0][0]]
  i=N.index('stack/'+series+'/'+r[1])
  for k,c,d in [(2,3,3),(0,5,3),(1,7,1)]:
   x=float(r[c]);q.append([N[i],keys[k],x,R[i,k],int(dec(R[i,k],(x,d)))])
 output('supp4','model metric paper_test archive_test agrees',q)
 print(len(q),'S4 mismatches',[r for r in q if not r[-1]])
 output('supp_order','paper_rank model archive_rho full_precision sd_over_repeats sd_archive',pairs)
if __name__=='__main__':main()
