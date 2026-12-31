"""Match by exact label in extract.py. Here numbers only, with archive order preserved."""
from repeat import *
def run():
 p=Path('source/paired_fits.csv');assert sha256(p.read_bytes()).hexdigest()=='73cb183fda909dd1b7627ffd02bb6ae1a9cba9989af916ea9a6bdf977da2c826'
 records=load()
 G=rows(p);assert len(G)==70
 table=[];delta=[];ratio=[];diff=[];bad=[];tm=[];single=[];selected=[]
 for r,s in zip(G[::2],G[1::2]):
  assert r['row']==s['row']and r['position']=='1'and s['position']=='2'
  row=int(r['row']);q=records[row-1];Z=[];modes=[]
  for w in (r,s):
   j=w['position'];a,b,t=[float(w[k])for k in ['a','b','f0']]
   if 'a'+j in q:
    mode='both';err=max(abs(float(q[k+j])-x)for x,k in zip((a,b),'ab'));delta.append(err)
   elif 'ratio'+j in q:
    mode='ratio';err=abs(float(q['ratio'+j])-t);ratio.append(err)
   else:mode='unused';err=None
   table.append([row,j,w['archive_index'],mode,err if err is not None else '',float(w['midpoint_residual']),t-(a+b)/2])
   modes.append(mode);Z.append([a,b,t])
  if modes==['both','both']:
   a,b,t=arr(Z).T
   diff.append(t-(a+b)/2);single.append(b-a);tm.append([*a,*b,*t])
   alt=max(abs(float(q[k+str(j+1)])-Z[1-j][i])for i,k in enumerate('ab')for j in (0,1))
   bad.append(alt)
  if modes==['ratio','ratio']:
   a,b,t=arr(Z).T;selected.append(t-(a+b)/2)
 assert (len(delta),len(ratio),len(diff),len(selected))==(59,10,29,5)
 write('fit_match','row run archive_index choice max_difference midpoint_residual ratio_minus_center',table)
 def extra(u):
  x,y=arr(u).T
  a=moments(x,y);a.update(dict(mean_abs_pair=float(np.mean(np.abs(u))),disagreement=float(np.mean(abs(x-y))),both_half=int(((x*y>0)&(np.minimum(abs(x),abs(y))>.5)).sum()),
    both_one=int(((x*y>0)&(np.minimum(abs(x),abs(y))>1)).sum()),range_delete1=[min(cor(np.delete(x,j),np.delete(y,j))for j in range(len(x))),max(cor(np.delete(x,j),np.delete(y,j))for j in range(len(x)))]))
  return a
 d=dict(checked=70,paired=29,alt_run_min=min(bad),max_channel_delta=max(delta),max_ratio_delta=max(ratio),max_midpoint=max(float(a['midpoint_residual'])for a in G),
  ratio_gap=extra(diff),channel_gap=extra(single),ratio_main_n=len(selected))
 print(d);dump('pairs',d)
if __name__=='__main__':run()
