from cert import *
def dy(a,N=25):return F(int(F(a)*2**N),2**N)
def focus(P):
 out={}
 for k,style,md,a,b,x,y in [
 ('T32','main','rank','1.0078084','1.00780865','115.031','117.882'),
 ('P3_9','free','all','1.6380543','1.6380546','18.257','103.712'),
 ('P3_9','free','rank','2',None,'9.413','116.016')]:
  m=Model(P[k],style,md);key=k+' '+md
  u=dy(a);v=dy(b)if b else None
  rec=dict(h_inside=u,h_outside=v,outer_K=[x,y],link='file' if md=='rank'and k=='P3_9' else md)
  for job,lo,hi in [('reject',v,TWO),('accept',ONE,u),('bound',ONE,TWO)]:
   if lo is None:continue
   solver=Model(P[k],style,rec['link'])if job=='accept'else m
   result=cover(solver,lo,hi,job,(F(x),F(y)))
   print(k,md,job,result,flush=True);rec[job]=result
  # A check from within on K edges, and a shared interval at h=1.
  w=Model(P[k],style,rec['link']).box(ONE,ONE)
  assert w and not w[2]and not w[3]
  rec['exact_at_one']=[1/w[1],1/w[0]]
  if k=='T32':
   s=m.box(u,u,True);assert s and s[1]>s[0]
   t=(s[0]+s[1])/2
   assert t>power(1/F('115.032'),u)[1]
   rec['upper_for_inf_K']='115.032';rec['s_at_inside_h']=t
  out[key]=rec
 dump('focus',out)
if __name__=='__main__':focus(get('panels'))
