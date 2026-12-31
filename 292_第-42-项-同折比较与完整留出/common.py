"""Metadata only. All working row numbers are one based."""
import csv,hashlib,random,itertools,math
from pathlib import Path
from collections import Counter,defaultdict
from itertools import combinations,product
if not __debug__:raise RuntimeError('Enable assertions')
def read(name):
 with open(name+'.csv',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def save(name,head,rows):
 with open(name+'.csv','w',encoding='utf-8-sig',newline='')as f:
  w=csv.writer(f,lineterminator='\n');w.writerow(head.split());w.writerows(rows)
for k,h in [('strata','91a487bb7085f1172e10a2332ecafee5dbf7f24bd97f3f1eaf2228499b583d3f'),('papers','bbcf5668bda77969bdd69809998a595eb3a15c93eac5c07edfb146f10f03172b')]:
 assert hashlib.sha256(Path('source/'+k+'.csv').read_bytes()).hexdigest()==h
S=read('source/strata');G={int(r['row']):int(r['stratum'])for r in S}
orig={int(r['row']):tuple(int(r[k])for k in 'abc')for r in S}
rows=list(G);idx={k:[i for i in G if G[i]==k]for k in sorted(set(G.values()))}
D=range(3)
caps={k:tuple(sum(orig[i][0]==a for i in v)for a in D)for k,v in idx.items()}
pub=defaultdict(list)
for r in read('source/papers'):pub[r['doi'],r['method']].append(int(r['row']))
groups={n+1:a for n,a in enumerate(v for v in pub.values()if len(v)>=2)}
owner={i:k for k,v in groups.items()for i in v}
def share(x,y):return any(a==b for a,b in zip(x,y))
pairs=[(i,j)for v in groups.values()for i,j in combinations(v,2)]
miss=[(i,j)for i,j in pairs if not share(orig[i],orig[j])]
def possible(i,j):return any(x and y>int(G[i]==G[j]) for x,y in zip(caps[G[i]],caps[G[j]]))
need=[(i,j)for i,j in miss if possible(i,j)]
locked=sorted(set(miss)-set(need))
def graph(edges):
 nb={i:set()for i in rows}
 for i,j in edges:nb[i].add(j);nb[j].add(i)
 return nb
if __name__=='__main__':
 print(len(pairs),len(miss),len(need))
 print('locked',[(owner[i],i,j,G[i],G[j],caps[G[i]],caps[G[j]]) for i,j in locked])
 adj=graph(need)
 for k,v in groups.items():
  if len(v)<10:continue
  print(k,len(v),Counter(G[i]for i in v),sum(len(adj[i])for i in v)//2,max(len(adj[i])for i in v),max(len([j for j in adj[i]if G[i]==G[j]])for i in v))
