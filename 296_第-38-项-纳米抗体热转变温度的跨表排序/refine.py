from cost import *
def paths():
 alt=Path('permutations.csv')
 for q in csv.DictReader(alt.open(encoding='utf-8-sig')):
  if q['status']!='na':continue
  for i,j in enumerate(q['perm']):
   j=int(j)-1
   if i!=j:
    n=next(a for a,row in enumerate(records)if row['id']==i+1 and row['w']==q['window'])
    for h in (i,j):yield n,raw[h][q['table']],3e-6
if __name__=='__main__':
 todo=list(dict.fromkeys(paths()))
 print('refine',len(todo),flush=True)
 with ProcessPoolExecutor(max_workers=6)as p:
  for i,z in enumerate(p.map(make,todo)):
   if z and (i%10==0 or z[0]!='ok'):print(i,z,flush=True)
