"""Order-only cross-readout certificates from band edges, not affinity fits."""
from compare import rows,save,ratio,test
import math
axes={p['id']:p for p in rows('axes')}
bands={(p['panel']+p['trace'],int(p['offset']),int(p['cut']),int(p['radius'])):p for p in rows('bands')}
base={r['sample']+r['day']:r for r in rows('retention')if r['sample']!='X'}
def amounts(id,extra=0):
 r=base[id]
 w=0 if id[1]=='0'else .5+extra
 c,m=[((float(r[k])-w)/100,(float(r[k])+w)/100)for k in ['C','M']]
 return {'C':c,'M':m,'M/C':ratio(m,c),'one':(1.,1.)}
def read(key,d=0,e=4,cut=220,radius=2):
 b=bands.get((key,d,cut,radius))
 if not b:return None
 axis=axes[key[:-1]]
 y0=float(axis['zero']);u=float(axis['scale'])
 # 1.5 pixel common allowance for outer pixel boundary and axis fit residual.
 return (y0-float(b['bottom'])-1.5-e)/u,(y0-float(b['top'])+1.5+e)/u
def margins(id,d=0,e=4,cut=220,radius=2):
 lab=id[0]+'0'
 L,D,post,U,J,E,up=[read(key,d,e,cut,radius)for key in
   [lab+'aL',lab+'aD',id+'aD',lab+'bU',lab+'bJ',lab+'bE',id+'bE']]
 if not all((L,D,post,U,E,up)):return {}
 a=post[0]/L[1];b=up[1]/U[0]
 # At q<=1, g>=post_D_lo / reference_D_hi; at q>=1/2, g<=post_E_hi / reference_U_lo.
 low=post[0]/D[1]; top=up[1]/E[0]
 out=dict(alpha=post[0]-L[1],beta=U[0]-up[1],beta_J=(J[0]-up[1]if J else None),
         alpha_same=low,beta_half=b,beta_same=top,alpha_cross=a,
         lower_if_sublinear=6.3/13*a if a>1 else 0,
         upper_if_sublinear=top if top<1 else None,
         gain_gap=low-b,top_q_lt_1=E[0]>up[1])
 return out
def threshold(id,k):
 lo=0;hi=16
 def ok(e):
  f=margins(id,0,e);return f[k]is not None and f[k]>0
 if not ok(0):return None
 for _ in range(45):
  mid=(lo+hi)/2
  if ok(mid):lo=mid
  else:hi=mid
 return lo
def scan(id):
 r={}
 for title,ds in [('around_80_90',range(-10,-4)),('around_120_180',range(10,40))]:
  r[title]={}
  for k in ('alpha','beta','gain_gap','beta_J'):
   vals=[margins(id,d).get(k)for d in ds]
   good=[v for v in vals if v is not None]
   r[title][k]=dict(total=len(vals),readable=len(good),support=sum(v>0 for v in good))
 return r
def status(id,q):
 f=margins(id);lo,hi=q
 return dict(too_small=f['alpha']>0 and hi<=6.3/13,too_large_if_max_shown=f['beta']>0 and lo>=.5,
    too_large_even_if_rank7=f['beta_J']is not None and f['beta_J']>0 and lo>=.5,
    shared_gain_excluded_if_max_shown=f['gain_gap']>0 and hi<=1 and lo>=.5)
def full():
 output={'axes_ink':{},'checks':{},'fixed_label':{},'extra':{}}
 for group in ('A','B'):
  for day in ('0','3','7'):
   id=group+day
   output['axes_ink'][id]={k:read(id+k)for k in ('aL','aD','aE','bU','bJ','bE')}
   if day=='0':continue
   output['checks'][id]=dict(amounts=amounts(id),
    evaluate={n:status(id,q)for n,q in amounts(id).items()},
    width={str(e):margins(id,0,e)for e in [0,2,4,6,8]},
    other={f'{c}_{w}':margins(id,0,4,c,w) for c,w in [(195,2),(235,2),(220,1),(220,3)]},
    reference=scan(id),limit={k:threshold(id,k)for k in ('alpha','beta','beta_J','gain_gap')})
   r=base[id];M=float(r['M']);C=float(r['C'])
   output['extra'][id]={'pp_until_q_half_if_above':max(0,(M-.5-.5*(C+.5))/1.5),
    'pp_until_q_6.3/13_if_below':max(0,((C-.5)*6.3/13-M-.5)/(1+6.3/13)),
    'if_1pp':amounts(id,1)['M/C'],'if_2pp':amounts(id,2)['M/C']}
  for k in ('M','C','M/C'):
   for readout in ('aD','aL','bE'):
    # same-level signal; bE explicitly conditional on always seeing the top label
    xy=[(amounts(group+day)[k],read(group+day+readout))for day in '037']
    assert all(y[0]>0 for x,y in xy)
    output['fixed_label'][group+'_'+k+'_'+readout]=test(xy)
  output['fixed_label'][group+'_alpha_beta_if_highest']=test([(read(group+t+'aD'),read(group+t+'bE'))for t in '037'])
 return output
if __name__=='__main__':save('response',full())
