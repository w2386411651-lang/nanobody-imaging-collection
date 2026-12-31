from graph import *
from collections import Counter
pool={int(r['row118'])for r in read('strata')if r['held']=='1'}
L=U-T
def diff(ids,sw,a):
 A=eval_scores(ids,sw)
 return [(u-v)*(-1 if i else 1)for i,(u,v)in enumerate(zip(A[0][:3],A[a][:3]))]
def contrast(ids,x):
 u={j:D(R[j][x]) for j in ids}
 avg=sum(u.values())/len(u)
 norm=sum((t-avg)**2 for t in u.values()).sqrt()
 return {j:(t-avg)/norm for j,t in u.items()}
def coefs(ids,k):
 x=contrast(ids,models[0]);z=contrast(ids,models[k])
 return {j:x[j]-z[j]for j in ids}
def extremal(ids,sw,g,a,tag,metric):
 c=coefs(ids,a) if metric==0 else {i:D(R[i]['NBsTem'])-D(R[i][models[a]])for i in ids}
 out=[]
 for h in [1,-1]:
  sy=sw.copy()
  for i,(l,u)in g.items():
   sy[i]=l if c[i]*h>=0 else u
  d=diff(ids,sy,a)
  out.append(d[metric])
 assert not(out[0]>0 and out[1]<0)
 return [*map(f,out),int(out[0]<0<out[1])]
def impact():
 main=[];test=[]
 cases={'full':U,'restored':pool|L,'restored_agree':(pool&A)|L,'held':pool,'held_agree':pool&A}
 for scenario,ids in cases.items():
  for method,h in [('original',set()),('core',C),('catalog',T)]:
   sw={i:R[i]['other']for i in ids&h}
   for j in [1,2]:
    base=diff(ids,sw,j)
    z=coefs(ids,j)
    norm=sum(abs(z[i])for i in ids)
    radius=sum(z[i]*D(sw.get(i,R[i]['actual']))for i in ids)/norm
    places={i:D(5).scaleb(D(sw.get(i,R[i]['actual'])).as_tuple().exponent-1)for i in ids}
    # Scores shown as 2-decimal numbers in Tm-118, irrespective of trailing zeroes.
    roundoff=sum(abs(z[i])*(places[i]if i in sw else D('0.005'))for i in ids)/norm
    main.append([scenario,method,models[j],len(ids),len(sw),*map(f,base),f(radius),f(roundoff),int(abs(radius)<roundoff)])
  for tag,other in [('only16',set()),('core_others',C-K),('catalog_others',T-K)]:
   sw={i:R[i]['other']for i in ids&other}
   for panels,mode in product(['BD','CD'],['ink','wide','hybrid']):
    rr=group(panels)
    g={i:iv(rr[i],'ink'if mode=='hybrid'else mode)for i in ids&K}
    if mode=='hybrid':
     g={i:iv(rr[i],'center')or t for i,t in g.items()}
    for a in [1,2]:
     for col,m in enumerate(['r','mae','rmse']):
      test.append([scenario,tag,panels,mode,models[a],m,len(ids),len(g),*extremal(ids,sw,g,a,tag,col)])
 save('breaks','group reference opponent n changed r_gap mae_gap rmse_gap signed_radius weighted_halfunit flip_possible',main)
 save('figure_effect','group others panels band opponent metric n from_plot adverse favorable both_signs',test)
 print(*[z for z in main if z[2]=='TEMPRO'],sep='\n')
 print(*[z for z in test if z[0]in ('full','restored')and z[2]=='BD'and z[3]in ('ink','wide')and z[4]=='TEMPRO'and z[5]=='r'],sep='\n')
def rosters(e):
 candidates=[]
 for r in H:
  candidates.append([i for i,t in P.items()if max(abs(D(r[c])-D(t[c]))for c in ('actual','archived'))<=D(e)])
 assignment=Counter()
 for t in product(*candidates):
  if len(set(t))<len(H):continue
  v=tuple(sorted(int(P[i]['row118'])for i in t if P[i]['row118']))
  assignment[v]+=1
 return assignment
def options():
 out=[]
 for e in ['0.00001','0.0001','0.005','0.05']:
  opt=rosters(e)
  for i,(v,num)in enumerate(sorted(opt.items()),1):
   for kind,o in [('restored',set(v)|L),('held',set(v)),('restored_agree',(set(v)&A)|L)]:
    for k,changed in [('original',set()),('core',C),('catalog',T)]:
     sw={j:R[j]['other']for j in o&changed}
     out.append([e,i,num,seq(v),kind,k,len(o),len(sw),*map(f,diff(o,sw,1))])
  print(e,len(opt),sum(opt.values()))
  for tag in ['original','core','catalog']:
   w=[D(v[8])for v in out if v[0]==e and v[4]=='restored'and v[5]==tag]
   print(tag,len(w),min(w),max(w),sum(t<0 for t in w))
 save('alternatives','tolerance roster assignments recognized_rows group reference n changed r_gap mae_gap rmse_gap',out)
def omit():
 out=[]
 m={int(r['row118']):r['doi']for r in read('source/doi')}
 for kind,s in [('full',U),('restored',L|pool),('held',pool)]:
  for tag,t in [('original',set()),('core',C),('catalog',T)]:
   for k in sorted({m[j]for j in s&T}):
    v={i for i in s if m.get(i)!=k}
    sw={i:R[i]['other']for i in v&t}
    out.append([kind,tag,k,len(s-v),len(v),*map(f,diff(v,sw,1))])
 save('leave','group reference removed_doi removed_n kept_n r_gap mae_gap rmse_gap',out)
def intersects():
 out=[]
 for name,ids in [('restored',pool|L),('restored_agree',(pool&A)|L),('held',pool)]:
  sw={j:R[j]['other']for j in (C-K)&ids}
  for mode,rule in product(['ink','hybrid','wide'],['0.5','digit']):
   g={}
   for i in K&ids:
    row=group('BD')[i]
    a,b=(iv(row,'center')or iv(row,'ink'))if mode=='hybrid'else iv(row,mode)
    t=D(R[i]['other']);p=D('.5')if rule=='0.5'else D(5).scaleb(t.as_tuple().exponent-1)
    g[i]=max(a,t-p),min(b,t+p)
    assert g[i][0]<=g[i][1]
   for m,k in enumerate(['r','mae','rmse']):
    out.append([name,mode,rule,k,*extremal(ids,sw,g,1,'',m)])
 save('intersection','group figure rounding metric adverse favorable both_signs',out)

if __name__=='__main__':impact();options();omit();intersects()
