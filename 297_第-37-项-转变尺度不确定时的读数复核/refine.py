from cover import *
def refine(arg):
 i,kind,goal=arg
 root=Path('final');c=Case(i,kind=='fixed')
 path=root/(kind+str(i)+'.json')
 orig=json.loads((path if path.exists()else Path('proofs')/path.name).read_text())
 pair=orig['sides'];M='full' if kind=='fixed'else kind
 pool=mix(c,[v['inner']for v in pair]) if M=='full'else set(getattr(c,M).tolist())
 for j,(v,s)in enumerate(zip(pair,[-1,1])):
  if abs(v['inner']['m']-v['outer'])<=goal:continue
  t=testside(c,M,v['inner'],s,pool,goal,200)
  if t['fail']:print('Keep earlier',kind,i,s,len(t['fail']),flush=True)
  else:pair[j]=t
 path.write_text(json.dumps(orig,separators=(',',':'),allow_nan=False),encoding='utf8')
 return i,kind
def conflicts(i):
 path=Path('final')/('fixed'+str(i)+'.json')
 c=Case(i,True);pool=mix(c,G[i-1]['full'])
 # Two cutoffs cover all temperatures.
 sides=[]
 for s in [-1,1]:
  stack=[(.5,2.,0)];cert=[];cut=(c.l+c.r)/2
  while stack:
   a,b,l=stack.pop()
   ix=c.rows(np.array(sorted(pool)))
   v=certify(c,ix,s,cut,a,b)
   if v:cert.append([cut,*v]);continue
   k=(a+b)/2
   if l>=2:
    alt=augment(c,pool,k,s,cut)
    if alt:
     other=c.point(c.full,k,-s)
     if other:
      print('additional inner',i,k,flush=True)
      order=[alt,other] if s<0 else [other,alt]
      pair=[testside(c,'full',z,d,pool,.01,400)for z,d in zip(order,(-1,1))]
      path.write_text(json.dumps(dict(id=i,kind='fixed',sides=pair),separators=(',',':')))
      return
    v=certify(c,c.rows(np.array(sorted(pool))),s,cut,a,b)
    if v:cert.append([cut,*v]);continue
   if l>=13:
    print('unresolved',i,l,a,b,flush=True);return
   stack.extend([(k,b,l+1),(a,k,l+1)])
  sides.append(dict(parts=cert,outer=cut))
 path.write_text(json.dumps(dict(id=i,kind='fixed',sides=sides,empty=True),separators=(',',':')))
def main():
 root=Path('final');root.mkdir(exist_ok=True)
 with ProcessPoolExecutor(max_workers=6)as pool:
  if len(sys.argv)>1:
   todo=json.loads(sys.argv[1]);print(list(pool.map(refine,todo)));return
  args=[(i,k,.01) for k in ['full','sel','nine','fixed']for i in range(1,95)if (Path('proofs')/(k+str(i)+'.json')).exists() and not (root/(k+str(i)+'.json')).exists()]
  for j,x in enumerate(pool.map(refine,args)):
   if j%40==0:print(j,x,flush=True)
  todo=[i for i in range(1,95)if not (root/('fixed'+str(i)+'.json')).exists()]
  print('remaining',len(todo),flush=True)
  list(pool.map(conflicts,todo))
if __name__=='__main__':main()
