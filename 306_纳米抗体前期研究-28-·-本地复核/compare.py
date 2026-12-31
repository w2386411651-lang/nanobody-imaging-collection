"""Match the numerical audit to the rational proof for every shift cell."""
from read_cftr import F,Path,dump,json
assert __debug__
def get(n):return json.loads(Path(n+'.json').read_text())
A=get('alt');B=get('alt_overlap');C=get('alt_threshold')
E=get('evidence');D=get('audit');P=get('threshold')
assert A['2.5']['total']==30 and A['2.0']['total']==29
err=[]
for s,name in [('2.5','basic_2_5'),('2.0','basic_1_2')]:
 for k,v in A[s]['groups'].items():
  assert v['selected']==E['cases'][name]['groups'][k]['controls']
  err.append(v['max_violation'])
checked=0
for p,q,ref,name in zip(C,P['settings'],B,['peak','near_peak']):
 assert F(str(p['H']))==F(q['H']) and F(str(p['d']))==F(q['d'])
 err.append(p['max_checked_constraint_error'])
 rise=float(F(D[name]['Q']))
 for trial in [ref,ref['alternate_r1100']]:
  assert abs(trial['maximum']['W'][1]-rise)<1.e-9
  err.extend(trial[role]['max_error'] for role in ['minimum','maximum'])
 assert abs(ref['alternate_r1100']['minimum']['W'][1])<1e-9
 assert len(p['sweep'])==len(P['cuts'])-1==63
 for i,item in enumerate(p['sweep']):
  assert [item['left'],item['right']]==P['cuts'][i:i+2]
  for j,x in enumerate(['open_interval','at_right']):
   a=q['feasible']['mask'][i*2+j]=='1';b=q['zero_W2']['mask'][i*2+j]=='1'
   assert item[x]==('flat' if b else 'positive' if a else 'infeasible')
   checked+=1
assert checked==252 and max(err)<1e-9
print('shift classifications',checked,'max recorded violation',max(err))
dump('compare.json',dict(cells_and_endpoints=checked,maximum_recorded_violation=max(err),counts=[30,29]))
