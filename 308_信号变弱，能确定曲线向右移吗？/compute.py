from shift import *
def interval(a,b,r,d):
 lo,hi=bounds(a,b,r)
 L,R=Z,O
 for c,m,_ in lines(a,b,lo,hi):
  if m>0:R=min(R,(d-c)/m)
  elif m<0:L=max(L,(d-c)/m)
  elif c>d:return
 if L>R or L==O or R==Z:return
 f=lambda t:a.span*t/(b.span*(1-t))
 return f(L),None if R==1 else f(R)
def req(v):
 if v is None:return
 l,u=v
 return max(O,l,O/u if u else Z)
def witness(a,b,r,d,m):
 lo,hi=bounds(a,b,r)
 if m in ('raw','offset'):beta=O
 else:
  L,U=interval(a,b,r,d)
  beta=L if L>1 else U if U is not None and U<1 else O
  if m=='bounded':assert O/2<=beta<=2
 assert beta>0
 alpha=Z if m=='raw'else (max(a.low[i]-d*a.span-beta*(b.high[j]+d*b.span)for i,j in lo)+min(a.high[i]+d*a.span-beta*(b.low[j]-d*b.span)for i,j in hi))/2
 points=[]
 for c,scale,shift,f,side in ((a,O,Z,O,'B'),(b,beta,alpha,r,'C')):
  points.extend((x/f,scale*(l-d*c.span)+shift,scale*(u+d*c.span)+shift,side,row)for x,l,u,row in zip(c.x,c.low,c.high,c.row))
 seq=[]
 for x,l,u,side,row in sorted(points):
  g=max(v for z,v,*_ in points if z<=x)
  assert l<=g<=u
  seq.append([str(x),side,row,str(g),str(g if side=='B'else (g-alpha)/beta)])
 return {'beta':str(beta),'alpha':str(alpha),'points':seq}
def save(name,rows):
 with open(name,'w',encoding='utf-8-sig',newline='')as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def near(p,d,r):
 vals=[req(interval(a,b,r,d))for a,b in p]
 return max(vals) if None not in vals else None
def overlap(p,r):
 return all(b.x[1]<=r*a.x[-1]and r*a.x[1]<=b.x[-1]for a,b in p)
def packet(p,d,r,m):
 return dict(r=str(r),d=str(d),mode=m,blocks=[witness(a,b,r,d,m)for a,b in p])
def main():
 assert __debug__
 data,meta=load()
 dump('source/cftr.json',data);dump('source/cells.json',meta);dump('reuse.json',overlaps(data))
 alt=json.loads(Path('alt.json').read_bytes())
 exact={};overview=[];docs={};gain=[];total=0;errors=[];mis=[];individual=[];comparisons=0
 diffs=[]
 for k in ORDER:
  p=blocks(data,k);rows=profile(p);total+=len(rows)
  s={m:summary(rows,m,p)for m in MODES}
  docs[k]={}
  exact[k]={'summary':s,'cells':[[str(l),str(u)if u else None,str(r),[[[str(v[m][0]),v[m][1]]for v in vs]for m in MODES]]for l,u,r,vs in rows]}
  altk=alt[k];assert [str(r)for l,u,r,_ in rows if l==u]==altk['breaks']
  for n,(l,u,r,(d,flag))in enumerate(group(rows,'affine')):
   err=abs(float(d)-altk['infimum'][n]);errors.append(err)
   if flag==altk['positive_at_infimum'][n]:mis.append([k,n])
   for tol in GRID:
    if ((d,flag)<=(tol,0))!=(altk['infimum'][n]<float(tol)-1e-9 or (abs(altk['infimum'][n]-float(tol))<=1e-9 and altk['positive_at_infimum'][n])):
     assert (d,flag)<=(tol,0) and 0<tol-d<F(1,10**12)
     docs[k]['edge_'+str(n)]=packet(p,tol,r,'affine')
     diffs.append([k,n,str(tol),str(tol-d)])
    comparisons+=1
  for mode,res in s.items():
   g=group(rows,mode)
   best=min(t for *_,t in g)
   r0=next(r for _,_,r,t in g if t==best)
   if not best[1]:docs[k][mode+'_best']=packet(p,best[0],r0,mode)
   if not res['null'][1]:docs[k][mode+'_null']=packet(p,F(res['null'][0]),O,mode)
   partial=min(t for l,u,r,t in g if overlap(p,r))
   overview.append(dict(group=k,model=mode,floor_pct=percent(F(res['floor'])),**{j+'_pct':percent(F(res[j][0]))for j in ('free','joint','null')},overlap_pct=percent(partial[0]),overlap_attained=int(not partial[1]),attained=int(not best[1]),at_best=show(res['best']),**{'d'+j:show(v)for j,v in res['grid'].items()}))
   for j,(a,b)in enumerate(p):
    sub=group(rows,mode,[j]);best=min(t for *_,t in sub)
    individual.append(dict(group=k,block=j+1,n=len(a.x),min_positive_M=float(a.x[1]),max_M=float(a.x[-1]),B_span=float(a.span),C_span=float(b.span),model=mode,floor_pct=percent(max(a.floor,b.floor)),joint_pct=percent(best[0]),null_pct=percent(next(t[0]for _,_,r,t in sub if r==1)),at_best=show(ranges(sub,(best[0],0))),at5=show(ranges(sub,(F(1,20),0)))))
  d=F(1,20)
  ok=[(near(p,d,r),r)for l,u,r,t in group(rows,'affine')if t<=(d,0)]
  for cond in (False,True):
   line=dict(group=k,overlap_required=int(cond))
   for label,sign in [('left',-1),('same',0),('right',1)]:
    pairs=[(h,r)for h,r in ok if (r>1)-(r<1)==sign and (not cond or overlap(p,r))]
    if pairs:
     h,r=min(pairs);line[label]=float(h);line[label+'_exact']=str(h);line[label+'_example']=str(r)
     docs[k][label+str(int(cond))]=packet(p,d,r,'affine')
    else:line.update({label:None,label+'_exact':None,label+'_example':None})
   gain.append(line)
  if k=='A_G3a':
   for r in (F(99,100),F(101,100),F(1,2),F(2),F(6),F(5)):
    docs[k]['r'+str(r)]=packet(p,d,r,'affine')
  print(k,len(rows),overview[-1]['overlap_pct'],[gain[-1][s]for s in ('left','same','right')],flush=True)
 dump('exact.json',exact);dump('witness.json',docs)
 save('overview.csv',overview);save('blocks.csv',individual);save('scale.csv',gain)
 ch=dict(grid_differences=diffs,cells=total,max_error=max(errors),attainment_disagreements=mis,grid_checks=comparisons,witness_packets=sum(map(len,docs.values())))
 dump('check.json',ch);print(str(ch)[:500])
 assert max(errors)<1e-8
if __name__=='__main__':main()
