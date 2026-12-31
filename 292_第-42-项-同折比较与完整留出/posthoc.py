"""Post hoc two-round witness, for unequal pairs only. Reuse the blinded construction outside stratum 33."""
from common import *
import two,local_two
tie={tuple(map(int,a.values()))for a in read('source/equal')}
local_two.miss=two.miss=[e for e in miss if e not in tie or G[e[0]]!=33 or G[e[1]]!=33]
def separate(name,head,data):
 assert name in ('two','twotrials')
 save(name+'_posthoc',head,data)
two.save=separate
if __name__=='__main__':two.run()
