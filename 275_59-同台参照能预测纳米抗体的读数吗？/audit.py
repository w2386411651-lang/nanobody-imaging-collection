"""Record checks, alternate ID assignment and the two-object sensitivity study."""
from curve import *
def labels():
    out=[];s=[]
    for fig,j in [('12','A'),('12','B'),('5','B')]:
        def vals(i):return (R[i,j],S[i,j]) if fig=='12'else (R[i,'A'],R[i,'B'])
        pool=[i for i in ids if (i!='N14'or fig=='5')]
        def ratio(t,i):
            x,y,a,b=t;((r,c),(z,e))=vals(i);return max(abs(x-r)/(a+c),abs(y-z)/(b+e))
        data=[(i,v)for (q,l,i),v in C.items()if (q,l)==(fig,j)]
        for i,v in data:
            w=[k for k in pool if ratio(v,k)<=1]
            assert i in w
            out.append([fig,j,i,f(ratio(v,i)),'|'.join(w)])
            if fig=='12':assert w==([i]if i!='N25'or j!='B'else ['N25','N30'])
    for j in 'AB':
        d=samples(j,'restore')
        x=[v[0]for v in d.values()]
        s.append([j,len(d),f(mean(x)),f(st.pstdev(x)),f(st.stdev(x)),f(max(abs(v[0]-R[i,j][0])for i,v in d.items())),f(max(abs(v[1]-S[i,j][0])for i,v in d.items()if i!='N14'))])
    write('match','figure col path_id scaled_distance candidates',out)
    write('summaries','series n X_mean X_SD_pop X_SD_sample X_max_diff Y_max_diff',s)
    alt=[]
    for i in ['N25','N30']:
        for source in ['main','fig5','fig4','same','drop']:
            d=samples('B');t=d['N25'];w=d['N30']
            if i=='N25':d['N30']=t
            u,ey=R[i,'B'] if source=='fig4'else (t[0],t[2])if source=='same'else (w[0],w[2])if source=='main'else C['5','B',i][1::2]
            d[i]=u,t[1],ey,t[3]
            if source=='drop':del d[i]
            if i=='N25'and source=='main':continue
            v=spread(point(d))
            alt.append([i,source,len(d),f(delta(d)),f(v[5]-v[4])])
    write('overlap','unlabelled_X replacement n delta pair_change',alt)
def other():
    vals={(w['row']):(float(w['value']),float(w['error']))for w in read('source/direct')if w['study']=='B'and w['col']=='S'}
    (x,dx),(y,dy)=vals['1'],vals['3']
    a,b=read('source/extra')
    assert [a['panel'],b['panel']]==['4A','4C'] and (x,dx,y,dy)==(19,5,5,4)
    out=[]
    for tag in ['print','quotient']:
        def alt(t):
            if tag=='print':return float(t['value']),float(t['pm'])
            return 1.e9*float(t['numerator'])/float(t['denominator']),0.
        (u,du),(v,dv)=alt(a),alt(b)
        for m in [0,1]:
            p=(v-m*dv)/(y+m*dy);q=(u+m*du)/(x-m*dx)
            assert p>q and x-m*dx>y+m*dy and u+m*du<v-m*dv
            out.append([tag,m,*map(f,[x-m*dx,y+m*dy,u+m*du,v-m*dv,q,p,p/q,sqrt(p/q)])])
    write('other','reading one_error early1 early3 laterA laterC ratio1 ratio3 heldout minimax',out)
    for r in out:print(*r)
def audit():labels();other()
if __name__=='__main__':audit()
