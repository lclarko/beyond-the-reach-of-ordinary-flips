"""Supplementary arithmetic checks using the printed pair and the small local graphs."""
from itertools import combinations
from pathlib import Path
from functools import reduce
from operator import or_
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from crossing.verify import source,OLD,NEW,masks
from local_graphs import describe,BH,tensor,outer,span
from moves import CHILD,RECEIVER,project

def check_field_data():
    R,D=source('receiver'),source('donor')
    A={3,4,6,13,15}
    B={10,14}
    C=list(R)
    for a,b in zip(OLD,NEW,strict=True):C[a-1]=D[b-1]
    # Disjointly supported generators for superspaces of the parts in each role.
    # For such generators every nonzero combination has support a union of blocks.
    def unions(words):
        assert sum(words)==reduce(or_,words)
        return {sum(t) for k in range(1,len(words)+1) for t in combinations(words,k)}
    r=masks(R)
    for k,(left,right) in enumerate([((8,32,64,256),(2,)), ((64,128,256,7),(8,37)),
                                      ((64,128,256,56),(1,4))]):
        a,b=unions(left),unions(right)
        singles={r[i-1][k] for i in range(1,24) if i not in A|B}
        assert {r[i-1][k] for i in A}<=a and {r[i-1][k] for i in B}<=b
        assert not a&b and len(singles)==16 and not singles&(a|b)
    def plus(*args):return tuple(map(sum,zip(*args,strict=True)))
    u,v,w=([None,*col] for col in zip(*C))
    assert u[4]==u[13] and v[13]==v[15] and u[10]==u[14]
    assert plus(w[4],w[13],w[15])==w[6] and plus(u[6],u[15])==u[3]
    assert R[5][1][:3]==(1,1,1) and R[12][2][3:6]==(1,1,-1)
    assert v[9][5]==1 and v[10][5]==-1
    for m in v[14],w[14]:assert m[0]*m[5]-m[2]*m[3]==1
    print('All-field data. Disjoint support unions, signed forcing equations, both unit minors. PASS.')

def check_local():
    small={15:((1,1,1),(2,2,2),(3,3,3),(4,4,4)),17:((3,1,1),(3,2,2),(1,4,4),(2,5,5))}
    for n,x in small.items():
        assert describe(tensor(x))==describe(sum(1<<j for j in BH[n]))
    def pair_space(t,k):
        return span([outer(a[(k+1)%3],a[(k+2)%3]) for a in t])
    for k in range(3):
        x,y=pair_space(RECEIVER,k),pair_space(CHILD,k)
        assert len(x)==len(y)==16 and len(x&y)==8
    m=tensor(project(RECEIVER))
    assert m&511==273 and ((m>>9)^(m&511))==134
    print('Rows 15 and 17, three paired-space intersections and projected slices. PASS.')

def check_planes():
    """The article's 27-choose-3 calculation, without a change of bases."""
    from itertools import product
    from local_graphs import distances, flips
    atoms = tuple(product(range(1, 4), repeat=3))
    shorter = {tensor(x) for n in range(3) for x in combinations(atoms,n)}
    groups = {}
    triples = 0
    for terms in combinations(atoms,3):
        triples += 1
        total = tensor(terms)
        if total not in shorter:
            groups.setdefault(total,set()).add(terms)
    assert triples == 2925
    kinds = set()
    for total,vertices in groups.items():
        sizes = set()
        for v in vertices:
            ds = distances(v,flips)
            assert ds.keys() <= vertices
            sizes.add((len(ds),max(ds.values())))
        if len(vertices)==3:
            assert sizes=={(1,0)}
            assert all(all(set(role)=={1,2,3} for role in zip(*v)) for v in vertices)
        else:
            assert len(vertices)==10 and all(n==10 for n,_ in sizes)
            assert max(d for _,d in sizes)==3
        kinds.add(len(vertices))
    assert kinds=={3,10}
    def expression(words):
        return tuple(sorted(tuple('abc'.index(x)+1 for x in w) for w in words.split()))
    core = [expression(s) for s in ('aab aba baa','aac aca baa','aac aba caa','aab aca caa')]
    component = groups[tensor(core[0])]
    assert set(core) <= component and all(y in set(flips(x)) for x,y in combinations(core,2))
    p,q = core[:2]
    assert set(flips(p)) & set(flips(q)) - set(core) == {expression('baa abc acb')}
    print('Binary planes. All 2925 triples grouped and shorter sums removed. '
          'Three isolated or ten connected, diameter three. Four displayed vertices and PQ split. PASS.')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    check_field_data()
    check_local()
    check_planes()
