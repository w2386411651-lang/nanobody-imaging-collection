"""Small, exhaustive reference checks. Run python -B test_apn.py [path-to-supplement]."""
from itertools import permutations,product,combinations
from collections import Counter
from pathlib import Path
import json
import unittest
import sys
from fractions import Fraction as Q
import source as s
import allocation as al
import study as st

PATH=None
D=json.loads(st.CHECK.read_text(encoding="utf-8"))


def grades(counts):
    return set(permutations(t for t,k in enumerate(counts) for _ in range(k)))


def u2(pos,neg):
    return sum(2*(a>b)+(a==b) for a in pos for b in neg)


def toy_brute(hist,p,n,free=False,band=None):
    # Exhaustive grade labels and every small ordinal score vector,
    # including possible changes inside each plotted level.
    pos=[j for j,(a,b) in enumerate(hist) for _ in range(a)]
    neg=[j for j,(a,b) in enumerate(hist) for _ in range(b)]
    refinements=[]
    for i,(a,b) in enumerate(hist):
        options=range(a+b) if free else [0]
        refinements.append(list(product(options,repeat=a+b)))
    found=set()
    for z in product(*refinements):
        x=[(i,g) for i,values in enumerate(z) for g in values[:hist[i][0]]]
        y=[(i,g) for i,values in enumerate(z) for g in values[hist[i][0]:]]
        internal=sum(2*(r<t)+(r==t) for i,r in x for j,t in y if i==j)
        if band and not band[0]<=internal<=band[1]:continue
        for a,b in product(grades(p),grades(n)):
            d=[0,0,0]
            for i,j in product(range(len(x)),range(len(y))):
                if a[i]==b[j]:
                    d[a[i]]+=2*(x[i]<y[j])+(x[i]==y[j])
            found.add(tuple(d))
    return found


class DirectChecks(unittest.TestCase):
    def test_ordinal_support(self):
        for h,p,n in [([(1,1),(1,1),(1,1)],(1,1,1),(1,1,1)),
                      ([(0,1),(2,1),(1,1)],(2,1,0),(1,1,1)),
                      ([(1,1),(1,2),(1,0)],(1,0,2),(0,2,1))]:
            for free,band in [(False,None),(True,None),(True,(2,3))]:
                self.assertEqual(al.support(h,p,n,free,band),toy_brute(h,p,n,free,band))

    def test_large_tied_block(self):
        # A separate brute-force census of all weak orderings in the
        # largest mixed bar level. Outcome sign and grade are unordered.
        target=al.blocks(3,2,True)
        paths=set()
        for scores in product(range(5),repeat=5):
            paths.add(tuple(2*(a<b)+(a==b) for a,b in product(scores[:3],scores[3:])))
        check=set()
        for g in product(range(3),repeat=5):
            counts=tuple(g[:3].count(j) for j in range(3))+tuple(g[3:].count(j) for j in range(3))
            for losses in paths:
                vals=[0]*3
                for i,j in product(range(3),range(2)):
                    if g[i]==g[j+3]:
                        vals[g[i]]+=losses[2*i+j]
                check.add((counts,sum(losses),tuple(vals)))
        self.assertEqual(set(target),check)

    def test_grade_bounds(self):
        self.assertEqual(st.tissue(),(239,306))
        self.assertEqual(sum(a*b for a,b in zip(s.P,s.N)),134)
        self.assertEqual(s.MIS,(3,3,3))
        self.assertEqual(s.MIS,tuple(x+y-a-b for x,y,a,b in zip((5,6,3),(4,16,16),s.P,s.N)))
        self.assertEqual(D['within']['hidden_ties_and_abstract']['all_U'][0],'87')

    def test_auc_rounding(self):
        for x in [68,88]:
            possible=[Q(k,2) for k in range(757) if round(k/756,2)==x/100]
            self.assertEqual(st.area_range(x),(min(possible),max(possible)))
        self.assertEqual(al.tie_band(s.levels()),(9,16))

    def test_witnesses(self):
        h=s.levels()
        pts=al.support(h,free=True,band=al.tie_band(h))
        self.assertEqual(len(pts),21213)
        for t in [(8,31,48),(1,78,20),(8,58,36),(6,62,37),(0,78,26)]:
            self.assertIn(tuple(2*(m-v) for m,v in zip((8,78,48),t)),pts)
        # Reverse the outcome roles and the image scale. The comparison
        # for each pair, including each tied subgroup, remains unchanged.
        for h,p,n in [([(2,1),(1,2),(1,1)],(1,2,1),(2,1,1))]:
            rev=[(b,a) for a,b in reversed(h)]
            for free in (False,True):
                self.assertEqual(al.support(h,p,n,free),al.support(rev,n,p,free))

    def test_all_deletions_small(self):
        p,n=(1,1,1),(1,1,1)
        h=[(1,1),(1,0),(1,1),(0,1)]
        rr,nn=[0,1,2],[0,2,3]
        for r,b,m,minu,deltamid,deltamax in st.deletion(h,p,n):
            ds=[]
            for ii,jj in product(combinations(range(3),3-r),combinations(range(3),3-b)):
                u=u2([rr[i] for i in ii],[nn[j] for j in jj])
                for a,z in product(grades(p),grades(n)):
                    t=[a[i] for i in ii]
                    v=[z[j] for j in jj]
                    ds.append((u,u-u2(t,v),u-u2(t,v)-sum(x==y for x in t for y in v)))
            self.assertEqual(tuple(Q(min(q),2) for q in zip(*ds)),tuple(map(Q,[minu,deltamid,deltamax])))

    def test_quota_identity(self):
        for index in (1,2):
            areas=sum(Q(row[index][2]) for row in D['quotas'])
            self.assertEqual(areas-27*26//2,[None,Q(665,2),239][index])
        ks=[k for k,a,b,*_ in D['quotas'] if a[0]>b[1]]
        self.assertEqual(ks,list(range(13,24))+list(range(32,37)))
        self.assertTrue(all(Q(row[1][2])<=row[3][1] for row in D['quotas']))

    def test_quota_constructive_fdg(self):
        for k,a,b,f,*_ in D['quotas']:
            for h in f[:2]:
                remaining=27-h
                target=max(256,h*(14-k+h))
                diff=target-h*(14-k+h)
                def order(p,n):
                    nonlocal diff
                    seq=[0]*n
                    for prior in range(p):
                        win=min(diff,n)
                        seq.insert(prior+n-win,1)
                        diff-=win
                    return seq
                seq=order(h,k-h)+order(remaining,14-k+h)
                self.assertEqual(diff,0)
                self.assertEqual(sum(seq[:k]),h)
                self.assertEqual(sum(1 for i in range(41) for j in range(i+1,41) if seq[i]>seq[j]),target)
                self.assertEqual(round(target/378,2),.68)

    def test_joint_and_deletion(self):
        self.assertEqual(D['selection']['extra_U_to_tie'],['58','331/2'])
        self.assertEqual(D['selection']['fdg_extra_credit_to_tie'],['74','77'])
        self.assertEqual(min(i+j for i,j,_,_,_,x in D['delete'] if Q(x)<=0),2)
        self.assertEqual(min(i+j for i,j,_,x in D['delete_summary_only'] if Q(x)<=0),3)
        self.assertEqual(D['stress'][9][1],'619/2')
        self.assertEqual(D['stress'][10][1],'301')

    def test_two_algorithms(self):
        import check_strata as alt
        if PATH is None:
            alt.toy()
            _,bounds=alt.solve(s.P,s.N,s.levels())
            self.assertEqual(bounds[7],(178,268))
            return
        s.check(PATH)
        result=alt.analyze(PATH)
        for label,k in [('midrank','figure'),('all_equal_height_lose','low4'),('all_equal_height_win','high4')]:
            x=result['modes'][label]
            y=D['within'][k]
            self.assertEqual(x['within_U'],y['grade_U']+[y['all_U']])
            self.assertEqual(x['joint']['minimum_of_best_auc'],y['max_grade_auc'][0])
            self.assertEqual(x['joint']['min_best_of_low_high'],y['max_positive_grade_auc'][0])
        self.assertEqual(result['modes']['midrank']['after_deletion_minus_best_tissue']['non_MPR'][0],'23/702')


if __name__=='__main__':
    if len(sys.argv)>1:PATH=Path(sys.argv.pop(1))
    unittest.main(verbosity=2)
