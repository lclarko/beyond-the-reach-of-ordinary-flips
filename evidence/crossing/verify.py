"""Verify the crossing from two original Perminov v1.0 JSON files.

Standard Python only. All positions in the output are one-based. W is an
ordinary output matrix. The original file's w is its transpose. No program
or classification from the discovery calculation is imported.
"""
from collections import Counter, deque
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PINS = {
    "receiver": "d843b9f416864cd799e64debff347112eba535d4195b0d3f0f0d38401e2b4476",
    "donor": "c64f7abc7a3d0e29bbe1d3ad71fd600a4f0c5e4b4824bc359389b49a8e1a0763",
}
OLD = (10, 14, 22, 23)
NEW = (12, 15, 22, 23)
MOVES = ((4, 14, "W"), (11, 4, "U"), (4, 13, "V"))

def require(ok, what):
    if not ok:
        raise ValueError(what)

def source(which):
    raw = (ROOT / "inputs" / (which + ".json")).read_bytes()
    require(sha256(raw).hexdigest() == PINS[which], "source bytes")
    obj = json.loads(raw)
    require(obj["dimension"] == [3, 3, 3] and obj["rank"] == 23, "format")
    result = []
    for u, v, z in zip(obj["u"], obj["v"], obj["w"], strict=True):
        for vector in (u, v, z):
            require(len(vector)==9 and any(vector)
                    and all(type(x) is int and abs(x)<=1 for x in vector), "coefficient")
        w = tuple(z[3*j+i] for i in range(3) for j in range(3))
        result.append((tuple(u), tuple(v), w))
    require(len(result)==23, "term count")
    return tuple(result)

def tensor(block):
    return tuple(sum(u[i]*v[j]*w[k] for u, v, w in block)
                 for i, j, k in product(range(9), repeat=3))

def masks(terms):
    return tuple(tuple(sum(1<<i for i, x in enumerate(v) if x) for v in t)
                 for t in terms)

def space(words):
    s = {0}
    for x in words:
        s |= {x^y for y in s}
    return s

def partition(state):
    # Any two parts with intersecting nonzero spans must be together
    # in every allowed coarsening. Repeat until all intersections vanish.
    groups = [{i} for i in range(1,24)]
    while True:
        spans = [[space(state[i-1][a] for i in g)-{0} for a in range(3)]
                 for g in groups]
        for i, j in combinations(range(len(groups)),2):
            if any(spans[i][a] & spans[j][a] for a in range(3)):
                groups[i].update(groups.pop(j))
                break
        else:
            return sorted(tuple(sorted(g)) for g in groups if len(g)>1)

def matrix_rank(x):
    return len(space((x&7, (x>>3)&7, x>>6))).bit_length()-1

def types(state):
    return Counter(tuple(sorted(map(matrix_rank, t))) for t in state)

def flip(state, i, j, a):
    u, v = list(state[i]), list(state[j])
    if u[a]!=v[a]:
        return None
    b, c = (a+1)%3, (a+2)%3
    u[b] ^= v[b]
    v[c] ^= u[c]
    p, q = tuple(u), tuple(v)
    if not all(p+q) or p==q or p in state or q in state:
        return None
    out = list(state)
    out[i], out[j] = p, q
    return tuple(out)

def paired_rank(state,a):
    # Encode each outer product as one integer and row-reduce exactly.
    pivots = {}
    for t in state:
        x = sum(t[(a+2)%3]<<(9*i) for i in range(9) if t[(a+1)%3]>>i & 1)
        while x:
            lead = x.bit_length()
            if lead not in pivots:
                pivots[lead] = x
                break
            x ^= pivots[lead]
    return len(pivots)

def triples(state):
    require(all(paired_rank(state,a)==23 for a in range(3)), "paired rank")
    bins = [0,0,0,0]
    for triple in combinations(state,3):
        count = sum(x!=y and y!=z and z!=x and (x^y^z)!=0
                    for x,y,z in zip(*triple, strict=True))
        bins[count] += 1
    require(bins[0]==0 and sum(bins)==1771, "triple condition")
    return bins

def reachable(start):
    # Only merge equal literal states, up to reordering.
    first = tuple(sorted(start))
    todo, seen = deque([first]), {first:0}
    ordered = 0
    while todo:
        t = todo.popleft()
        for i,j in permutations(range(23),2):
            for a in range(3):
                if t[i][a]!=t[j][a]:
                    continue
                u = flip(t,i,j,a)
                if u is None:
                    continue
                ordered += 1
                v = tuple(sorted(u))
                if v not in seen:
                    seen[v] = seen[t]+1
                    todo.append(v)
    return seen, ordered

def structural_test(state):
    """Check only original masks. No edge, path or component data are used."""
    i=(3,4,6,13,15)
    j=(10,14)
    groups=[i,j]+[(n,) for n in range(1,24) if n not in i+j]
    spaces=[[space(state[n-1][r] for n in g) for r in range(3)] for g in groups]
    require(all((x[r]&y[r])=={0} for x,y in combinations(spaces,2) for r in range(3)),
            "pairwise separation")
    def direct(parts,a):
        X,Y,Z=(p[a] for p in parts)
        return not any((x^y) in Z for x in X-{0} for y in Y-{0})
    hist=Counter(sum(direct(t,r) for r in range(3)) for t in combinations(spaces,3))
    require(hist=={1:2,2:49,3:765},"three-part separation")
    # Independent short projection certificate. Singles and J have only 19 pairs.
    outside=[(u,w) for x,_,z in spaces[1:] for u in x-{0} for w in z-{0}]
    require(len(outside)==19 and len({(u&151,w&7) for u,w in outside})==19,
            "distinct projected pairs")
    require(all((u&151,w&7)==(0,0) for u in spaces[0][0] for w in spaces[0][2]),
            "projection of I")
    require(all(((u&150).bit_count()+(w&288).bit_count())%2==1 for u,w in outside),
            "odd functional")
    require([len(e) for e in spaces[1]]==[2,4,4],"two-term rank")
    def normalized(factors):
        coordinates={0:0}
        for f in factors:
            if f not in coordinates:
                coordinates.update({x^f:y|len(coordinates) for x,y in coordinates.items()})
        return [coordinates[x] for x in factors]
    block=list(zip(*(normalized(f) for f in zip(*(state[n-1] for n in i))),strict=True))
    require(block==[(1,1,1),(2,2,2),(4,4,4),(2,8,8),(5,8,14)],"normalized table")
    ranks=[]
    for mask in range(1,8):
        rows=[0]*4
        for u,v,w in block:
            if (mask&u).bit_count()%2:
                for k in range(4):
                    if v>>k&1:
                        rows[k]^=w
        ranks.append(len(space(rows)).bit_length()-1)
    require(ranks==[2,2,3,2,2,2,4] and sum(ranks)==17,"contractions on first support")
    return dict(part_triples=dict(hist), outside_pairs=len(outside), first_slice_ranks=ranks)

def radius_one_counts(state):
    # Count rank-one pair sums with multiplicity, in all three roles.
    ball={tuple(sorted(state))}
    for i,j in permutations(range(23),2):
        for a in range(3):
            y=flip(state,i,j,a)
            if y is not None:
                ball.add(tuple(sorted(y)))
    return sorted(sum(matrix_rank(x^y)==1 for t,v in combinations(u,2)
                      for x,y in zip(t,v,strict=True)) for u in ball)

def run():
    r, d = source("receiver"), source("donor")
    c = list(r)
    for i,j in zip(OLD, NEW, strict=True):
        c[i-1] = d[j-1]
    c = tuple(c)
    lhs = tensor([r[i-1] for i in OLD])
    require(any(lhs) and lhs==tensor([d[i-1] for i in NEW]), "partial identity")
    target = tuple(int(i%3==j//3 and k==3*(i//3)+j%3)
                   for i,j,k in product(range(9),repeat=3))
    require(tensor(r)==tensor(d)==tensor(c)==target,"integer tensor")
    signed = [{tensor([term]) for term in block} for block in (r,d,c)]
    require([len(a&b) for a,b in combinations(signed,2)]==[11,19,15],"signed overlaps")
    R, D, C = map(masks,(r,d,c))
    for x in (R,D,C):
        require(len(set(x))==23 and all(all(t) for t in x),"binary terms")
    require(len(set(R)&set(C))==len(set(D)&set(C))==19,"overlaps")
    require(len(set(R)&set(D))==15,"parent overlap")
    require(partition(R)==[(3,4,6,13,15),(10,14)],"receiver partition")
    require(partition(C)==[(3,4,6,13,15),(9,10,12,14)],"child partition")
    require((types(D)[1,1,2],types(C)[1,1,2])==(5,4),"different donor class")
    v = D
    for i,j,a in MOVES:
        v = flip(v,i-1,j-1,"UVW".index(a))
        require(v is not None,"donor flip")
    require(set(v)==set(C),"donor endpoint")
    left,right=radius_one_counts(D),radius_one_counts(C)
    require(len(left)==len(right)==9 and max(right)==222 and min(left)==225,
            "exclusion at distance two")
    structure=structural_test(R)
    states, ordered = reachable(R)
    layers = dict(sorted(Counter(states.values()).items()))
    require(layers==dict(enumerate([1,6,11,12,18,16,8])), "literal breadth-first layers")
    jvalues = Counter(types(s)[1,1,1] for s in states)
    require(len(states)==72 and ordered==396 and jvalues=={12:22,13:37,14:13},
            "complete literal component")
    require(types(C)[1,1,1]==11,"rank count of child")
    hypotheses = [sum(row) for row in zip(*(triples(s) for s in states),strict=True)]
    require(sum(hypotheses)==72*1771,"triple coverage")
    return dict(structure=structure, source_digests=PINS, integer_checks_per_formula=729,
                receiver_positions=OLD, donor_positions=NEW,
                receiver_nonsingletons=partition(R), child_nonsingletons=partition(C),
                donor_path=MOVES, donor_radius_one=left, child_radius_one=right,
                receiver_literal_component=len(states),
                receiver_ordered_moves=ordered, receiver_layers=layers, receiver_J=dict(jvalues),
                child_J=11, triples_by_independent_roles=hypotheses, status="PASS")

if __name__=="__main__":
    print(json.dumps(run(),ensure_ascii=True,sort_keys=True,indent=2))
