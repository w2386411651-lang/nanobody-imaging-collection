"""Cross-check against frozen endpoint results, exact examples, and a numerical implementation."""
from cert import *
def check():
 s=get('proofs');d=get('previous')['codes'];aa=get('alt_profile')
 q={(v['key'],v['style']):v for v in aa['profiles']}
 assert len(q)==len(s['cases'])==117 and len(d)==234
 comparisons=0;bits=0;delta=0;num_inf=[];err=0
 for key,v in s['cases'].items():
  k,style=key.split();H=STYLES[style][0];f=q[k,style]
  for h in [1,2]:
   assert d[f'{k} {H} {h}']==v['code'][h-1]
   bits+=3
   for md in MODES:
    w=v[md]['s_at_'+str(h)];n=f[md]['endpoints'][h-1]
    assert bool(w)==bool(n)
    if not w:continue
    for val,b in zip(w[:2][::-1],n):
     if F(val)==0:assert b=='+inf';continue
     z=float(F(val))**(-1/h)
     err=max(err,abs(z-b)/max(1,z,b));comparisons+=1
  assert ''.join(str(int(bool(f[m]['sampled_runs'])))for m in MODES)==v['code'][2]
  for md in MODES:
   if any(r['Kmax']['value']=='+inf'for r in f[md]['sampled_runs']):num_inf.append([k,style,md])
 assert sorted(num_inf)==sorted(s['infinite']) and len(num_inf)==31
 assert err<1e-7
 g=get('grid');points=0
 for k,st,md in [('P3_9','free','all'),('P3_9','free','file')]:
  for i,n in enumerate(q[k,st][md]['LP_at_1_plus_k_over_16']):
   w=g[k][md][4*i];assert bool(w)==bool(n)
   if w:
    for a,b in zip(w,n):delta=max(delta,abs(a/1e5-b));points+=1
 assert delta<1.01e-5
 print(bits,comparisons,err,points,delta)
 counts=get('permutations')
 assert [v['yes']for k,v in counts.items()if 'four'not in k]==[432,15552,432,432]
 assert [v['order']for v in counts['T32 main']['records']if v['witness']]==[['213','132'],['213','231']]
 for st in ['main','free']:assert [v['order']for v in counts['U2 '+st]['records']if v['witness']]==[['123'],['213']]
 dump('checks',dict(endpoint_bits=bits,continuous_against_scan=len(q)*3,finite_endpoint_values=comparisons,max_scaled_error=err,LP_at_PD_grid=points,max_absolute_PD_error=delta,infinite=len(num_inf),LP_checks=aa['LP_checks'],LP_err=aa['LP_max_error_scaled']))
if __name__=='__main__':check()
