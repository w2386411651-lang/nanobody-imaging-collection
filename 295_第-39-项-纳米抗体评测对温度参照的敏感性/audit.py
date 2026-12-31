"""Archived metrics and sensitivity comparisons, always matching the scoring unit."""
from scores import *
keys='rho mae pearson sdr'.split()
def smallfmt(z):return np.array([float(format(t,'.3g'))for t in z.ravel()]).reshape(z.shape)
def archive(a,b):
 ra=arch(a);rb=arch(b);v=[]
 for j,name in enumerate(N):
  if j<56:z='9fold';u=ra[j].round(3)
  elif name.startswith('ave/'):
   z='3pool_MAE_last';u=rb[j].copy();u[1]=smallfmt(b[j])[2,1];u[5]=0.
  elif 'div_reg'in name:
   z='3x3mean';t=smallfmt(a[j]).reshape(3,3,4).mean(1).round(3);u=np.r_[t.mean(0),t.std(0)]
  else:z='9fold';u=ra[j]
  for k,field in enumerate(keys+['sd_'+t for t in keys]):
   v.append([name,field,z,R[j,k],u[k],abs(u[k]-R[j,k]),ra[j,k],rb[j,k]])
 assert max(r[5]for r in v)<1e-12
 output('reproduction','name metric unit saved calculated difference fold9 pool3',v)
 print('checks',len(v),max(r[5]for r in v))
def ranks(z):return (z[None,:]>z[:,None]).sum(1)+1
def pairset(u):
 i,j=np.triu_indices(56,k=1)
 return u[i]-u[j]
def show():
 v={};out=[];models=[];contrasts=[];extra=[]
 for field,g in [('fold',bins),('pool',pool()),('only47',pool(47)),('only53',pool(53))]:
  for n in ([0,47]if field=='only47'else [0,53] if field=='only53'else[0,47,53]):
   a=score(lab(n),g);v[field,n]=a
   for j,k in enumerate(keys):
    u=a[:,:,j];m=u.mean(1);sd=u.std(1)
    pos=ranks(m[:56]*(-1 if k=='mae'else 1))
    for i,name in enumerate(N):
     models.append([field,n,k,name,m[i],sd[i],pos[i]if i<56 and k!='sdr' else '',*u[i]])
   if n==0:continue
   b=v[field,0];before=b.mean(1);after=a.mean(1)
   for j,k in enumerate(keys[:3]):
    o=-1 if k=='mae'else 1
    x=before[:56,j]*o;y=after[:56,j]*o;xx=pairset(x);yy=pairset(y)
    t=(xx*yy<0);x3=pairset(x.round(3));y3=pairset(y.round(3))
    rx=ranks(x);ry=ranks(y)
    rv=lambda m:np.array([pairset(q)for q in m[:56,:,j].reshape(56,3,-1).mean(-1).T])*o
    r0=rv(b);r1=rv(a)
    stable=(((r0*xx)>0)&((r1*yy)>0)).all(0)&t
    bothlarge=(abs(xx)>=.001)&(abs(yy)>=.001)&t
    out.append([field,n,k,N[x.argmax()],N[y.argmax()],int(t.sum()),sum(t&(x3*y3<0)),sum(x3==0),sum(y3==0),sum(stable),sum(bothlarge),sum(stable&bothlarge),sum(rx!=ry),max(abs(rx-ry)),np.median(abs(x-y)),max(abs(x-y))])
    if field=='fold':
     for ix,(i,jj)in enumerate(itertools.combinations(range(56),2)):
      if t[ix]:contrasts.append([n,k,N[i],N[jj],xx[ix],yy[ix],int(x3[ix]*y3[ix]<0),int(stable[ix]),int(bothlarge[ix]),*r0[:,ix],*r1[:,ix]])
     if k=='rho':
      for e in sorted(set(l.split('/')[1]for l in N[:56])):
       z=[i for i,l in enumerate(N[:56])if l.split('/')[1]==e]
       ii=max(z,key=x.__getitem__);jj=max(z,key=y.__getitem__)
       extra.append([n,e,N[ii],N[jj],x[ii],y[jj],rx[ii],ry[jj]])
 output('standings','unit changed metric model mean sd rank '+ ' '.join('val'+str(i+1)for i in range(9)),[r+['']*(16-len(r))for r in models])
 output('effects','unit changed metric best_before best_after flips after_rounding tie_before tie_after all_repeats endpoints_strong both_strict moved max_move median_score_shift max_score_shift',out)
 output('flips','changed metric A B before after rounded all_repeats endpoints_strong x1 x2 x3 y1 y2 y3',contrasts)
 output('representatives','changed group before after best0 best1 rank0 rank1',extra)
 archive(v['fold',0],v['pool',0])
 return v
def units(v):
 out=[]
 for i,name in enumerate(N):
  if not name.startswith('ave/'):continue
  j=N.index(name.replace('ave/','stack/'))
  a=v['fold',0];b=v['pool',0]
  x=smallfmt(b[i])[:,1]
  for m,k in enumerate(keys):
   out.append([name.split('/')[1],name.split('/')[-1],k,R[i,m],R[j,m],R[i,m+4],R[j,m+4],*a[[i,j],:,m].mean(1),*a[[i,j],:,m].std(1),*b[[i,j],:,m].mean(1),*b[[i,j],:,m].std(1),*b[i,:,m],arch(b)[i,m],arch(b)[i,m+4],*v['fold',47][[i,j],:,m].mean(1),*v['fold',53][[i,j],:,m].mean(1)])
 output('ensembles','series count metric saved_avg saved_stack sd_avg sd_stack nine_avg nine_stack nine_sd_avg nine_sd_stack pooled_avg pooled_stack pooled_sd_avg pooled_sd_stack avg_run1 avg_run2 avg_run3 pooled_3g_avg pooled_3g_sd switched47_avg switched47_stack switched53_avg switched53_stack',out)
def leave(v):
 out=[];mx=[]
 for K in [47,53]:
  for mode in ['one','allbut']:
   for j in range(K):
    t=lab(K if mode=='allbut'else 0);t[I[j]]=Y[I[j]]if mode=='allbut'else T[j]
    z=score(t).mean(1)
    for h in [0,1,2]:
     x=pairset(v['fold',0][:56,:,h].mean(1));y=pairset(z[:56,h]);a=N.index('SVR/esm1b');b=N.index('GPR/esm1b')
     q=z[:56,h]*(-1 if h==1 else 1)
     out.append([K,mode,j+1,keys[h],(x*y<0).sum(),N[q.argmax()],q[a]-q[b]])
 output('omit','K mode anonymous_index metric flips best gap',out)
def main():
 v=show();units(v);leave(v)
if __name__=='__main__':main()
