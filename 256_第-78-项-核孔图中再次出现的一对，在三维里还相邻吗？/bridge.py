"""Link the previous within-readout sensitivity decision to axial outcomes."""
from analysis import *
def main():
    L={(int(r['member']),int(r['i']),int(r['j'])):float(r['exact_nm'])for r in read('source/local_bounds')}
    assert len(L)==6152
    W=[];U=[]
    for r in read('axial_pairs'):
        if r['gate']!='10' or r['scheme']!='zero':continue
        g,a,b,u,v=map(int,[r[k]for k in ('group','a','b','u','v')])
        x=L[87,a,b];y=L[90,*sorted([u,v])]
        w=int(x>2 and y>2)
        U.append([g,a,b,u,v,x,y,w,int(r['sign']),int(min(abs(float(r[k]))for k in ('alpha','beta'))>=25),int(r['pass3'])])
    for s in [0,1]:
        V=[v for v in U if v[7]==s]
        W.append([s,len(V)]+[sum(v[j]==1 for v in V)for j in (8,9,10)])
    assert W[1][1]==173
    write('previous','both_stable n same_direction large_pass both_3d',W)
    write('old_keys','group a b u v radius_R radius_D both_stable direction large_pass both_3d',U)
if __name__=='__main__':main()
