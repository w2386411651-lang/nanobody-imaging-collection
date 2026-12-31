"""Requiring every contributing DOI to retain at least one comparable pair."""
from joint import *
def eligible(tab):
 return [{d:{s:r for s,r in h.items()if s[0]==next(iter(q[0]))[0]}for d,h in q.items()} for q in tab]
def run(n,z,limit):
 t=eligible([dict(enumerate(local(v,limit)))for v in table(z).values()])
 a=frontier(t,limit,len(z),n+'_')
 output(n+'_minimax','keep max_exact max_pp papers_exact papers_pp pairs_exact pairs_pp dropped',a)
 print(n,[r for r in a if int(r[0])in [len(z)-7,len(z)-9]],next((r for r in a if Fr(r[1])<0),None),flush=True)
if __name__=='__main__':
 run('retain64',s64,10)
 run('retain83',U,20)
