"""Post hoc. Changing the gray threshold, with and without one particular pixel."""
from masks import a,extract
from certify import *
assert list(a[159:167,2025])==[255,255,151,13,228,255,255,255]
def read(c):
 x,y=map(list,zip(*extract('ben_C',c,8)))
 return dict(decade=150,e=2,x=x,y=y)
def solve(d):
 p=Profile(d)
 k,v=p.decide(2)
 if k=='no':v=p.shrink(v)
 if k=='unknown':raise ArithmeticError()
 return {k:v}
src={str(c):read(c)for c in range(150,236)}
results={k:solve(d)for k,d in src.items()}
print('excluded',[k for k,v in results.items()if 'no'in v])
s=src['151'];t=src['152']
assert s['x']==t['x'] and len(s['x'])==311
print('all changed',[(x+1523.75,r,q)for x,r,q in zip(s['x'],s['y'],t['y'])if r!=q])
for c,b,val in [(151,152,150),(152,151,152)]:
 # Only a local in-memory copy of the decoded pixel. Original source is unchanged.
 a[161,2025]=val
 d=read(c)
 a[161,2025]=151
 assert d['x']==s['x'] and d['y'][:-1]==src[str(c)]['y'][:-1]
 print('new ordinate',d['y'][-1])
 assert d['y'][-1]==(round(324.25+105/347,8) if c==151 else 324.25)
 src[f'{c}_pixel']=d
 results[f'{c}_pixel']=solve(d)
 print('one pixel',c,val,list(results[f'{c}_pixel']))
dump('source/edge.json',src);dump('edge_bounds.json',results)
