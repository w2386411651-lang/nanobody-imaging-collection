"""Split negative examples by whether both positions could be linked across acquisitions."""
from analysis import *
from bisect import bisect_left,bisect_right
def auc(P,Q):
    if not Q or not P:return ''
    W=sorted(Q)
    return sum(bisect_left(W,p)+bisect_right(W,p)for p in P)/(2*len(P)*len(Q))
def main():
    XY=defaultdict(dict);D=defaultdict(dict)
    for r in read('resi/coordinates'):
        XY[int(r['member']),int(r['group_input'])][int(r['row0'])]=complex(float(r['x_px']),float(r['y_px']))*130
    for r in read('resi/pairs'):
        D[int(r['member']),int(r['group_input'])][tuple(sorted((int(r['i']),int(r['j']))))]=[float(r[k+'_nm'])for k in ['gate_radius','simple','exact']]
    Z=[]
    for r in read('resi/cross_summary'):
        if r['stratum']!='all':continue
        h,k,t,m=[int(r[x])for x in ('centered','shift','match_gate_nm','source')]
        L=defaultdict(list);n=0
        for i in range(1218):
            j=(i+k)%1218;a=(m,i) if m==87 else (m,j);b=(90,j)if m==87 else (87,i)
            g,y=XY[a],XY[b];off=sum(g.values())/len(g)-sum(y.values())/len(y) if h else 0j
            U={p:sorted((abs(v-w-off),q)for q,w in y.items())for p,v in g.items()}
            V={q:sorted((abs(v-w-off),p)for p,v in g.items())for q,w in y.items()}
            H={}
            for p,O in U.items():
                d,q=O[0]
                if d<t and (len(O)==1 or d<O[1][0]) and V[q][0][1]==p and (len(V[q])==1 or d<V[q][1][0]):H[p]=q
            n+=len(H)
            for (p,q),s in D[a].items():
                if p not in H or q not in H:L['absent'].append(s)
                elif tuple(sorted((H[p],H[q])))in D[b]:L['repeat'].append(s)
                else:L['split'].append(s)
        p,u,v=map(len,(L['repeat'],L['split'],L['absent']))
        assert (n,p,p+u,p+u+v)==tuple(int(r[x])for x in ['point_links','repeated','both_linked','source_pairs'])
        for score,index in zip(['length','simple','exact'],range(3)):
            A,B,C=([s[index]for s in L[j]]for j in ('repeat','split','absent'))
            x,y,z=auc(A,B),auc(A,C),auc(A,B+C)
            if p*u*v:assert abs((x*u+y*v)/(u+v)-z)<1e-12
            Z.append((h,k,t,m,score,p,u,v,x,y,z))
    write('decomposition','center shift gate source score repeat linked_negative unlinked_negative linked_auc unlinked_auc all_auc',Z)
if __name__=='__main__':main()
