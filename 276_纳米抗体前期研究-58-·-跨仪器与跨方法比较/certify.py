from bank import *
def color_bound(t,k=F(2)):
    # Pairwise exclusion groups, computed without the calibration solver.
    bad={i:set()for i in t}
    for i,j in combinations(t,2):
        for l,m in permutations('ABCD',2):
            if t[i][l][0]*t[j][m][0] > k*k*t[i][m][1]*t[j][l][1]:
                bad[i].add(j);bad[j].add(i);break
    left=set(t);groups=[]
    while left:
        ok=left.copy();g=[]
        while ok:
            j=min(ok,key=lambda v:(-len(bad[v]&ok),-len(bad[v]&left),v))
            ok.intersection_update(bad[j]);left.remove(j);g.append(j)
        groups.append(g)
    return groups,bad
def allmax(t):
    groups,bad=color_bound(t)
    best=[];solutions=[]
    def explore(pos,col):
        nonlocal best,solutions
        if len(pos)+len(col)<len(best):return
        i=max(pos,key=lambda v:(len(bad[v]&pos),v))if pos else None
        if i is None or not bad[i]&pos:
            current=sorted(pos|set(col))
            if len(current)>len(best):best=current;solutions=[]
            solutions.append(current);return
        explore(pos-{i},col)
        explore(pos-{i}-bad[i],col+[i])
    explore(set(t),[])
    return best,solutions

tri=['N18','N31','N11']
# Pick disjoint incompatible pairs and if needed an additional incompatible triple.
dup=[];score=[]
def proof(use,e):
    t=tab(use,e)
    g,solutions=allmax(t)
    remainder=set(t)-set(g)
    assert len(g)==(29 if e else 27)
    used=set()
    if e:
        assert len(solutions)==1
        used.update(tri)
        assert used<=set(g)
        arcs=list(zip(tri,'ACD','CDA'))
        assert prod(t[i][p][0]for i,p,q in arcs)>8*prod(t[i][q][1]for i,p,q in arcs)
        for i,p,q in arcs:dup.append([use,e,'loop',i,p,q,t[i][p][0],t[i][q][1]])
    bad=color_bound(t)[1]
    def pair(z,seen):
        if not z:return []
        u=min(z,key=lambda i:(len(bad[i]&set(g)-seen),i))
        for r in sorted((bad[u]&set(g))-seen):
            res=pair(z-{u},seen|{r})
            if res is not None:return [(u,r)]+res
    couples=pair(remainder,used)
    assert couples is not None
    for m,(u,v)in enumerate(couples,1):
        i,j=next((a,b)for a,b in permutations('ABCD',2)if t[u][a][0]*t[v][b][0]>4*t[u][b][1]*t[v][a][1])
        for r,p,q in [(u,i,j),(v,j,i)]:dup.append([use,e,'pair'+str(m),r,p,q,t[r][p][0],t[r][q][1]])
    score.append([use,e,len(g),len(solutions),len(couples),int(bool(e)),39-len(couples)-int(bool(e)),'|'.join(g)])
for use in ['raster','vector']:
 for e in [0,1,2]:proof(use,e)
write('obstructions','read width group id from to lower upper',dup)
write('independent','read width pair_only number_of_best disjoint_pairs extra_loop upper_bound example',score)
print('Disjoint witnesses checked')
