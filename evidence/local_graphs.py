"""Exact local graphs for unordered, minimal, three-factor binary decompositions.

No background terms or changes of basis on vertices. Changes of local bases
and roles serve only to select problems. No input files or external imports.
Mask bit i is coordinate i, starting at zero. Python standard library.
"""
from collections import Counter, defaultdict, deque
from functools import cache, reduce
from itertools import combinations, permutations, product
from operator import xor
import json

def require(fact, msg):
    if not fact:
        raise ValueError(msg)

def span(columns):
    out = {0}
    for x in columns:
        out |= {x ^ y for y in out}
    return out

def independent(columns):
    return len(span(columns)) == 1 << len(columns)

def add(columns, mask):
    return reduce(xor, (x for i, x in enumerate(columns) if mask >> i & 1), 0)

def words(k, values=(), next_basis=1):
    """Independent first occurrences have masks 1,2,4,... in order."""
    if not k:
        yield values
        return
    for x in range(1, next_basis+1):
        new = next_basis * 2 if x == next_basis else next_basis
        yield from words(k-1, values+(x,), new)

def outer(a, b):
    # Four bits per row for the paired-matrix test.
    return sum(b << (4*i) for i in range(4) if a >> i & 1)

def paired(b, c):
    return tuple(outer(x, y) for x, y in zip(b, c, strict=True))

def rank_one(matrix):
    return len({(matrix >> (4*i)) & 15 for i in range(4)} - {0}) == 1

def distances(start, adjacent):
    dist = {start:0}
    queue = deque([start])
    while queue:
        u = queue.popleft()
        for v in adjacent(u):
            if v not in dist:
                dist[v] = dist[u]+1
                queue.append(v)
    return dist

def full(k):
    """All starting paired frames with full product rank in a k-term expression."""
    outcomes = Counter()
    common = Counter()
    structures = {}
    counts = 0
    e = tuple(1 << i for i in range(k))
    frames = list(words(k))
    for b, c in product(frames, repeat=2):
        pair = paired(b, c)
        if not independent(pair):
            continue
        pts = frozenset(i for i in range(1,1<<k) if rank_one(add(pair,i)))
        if pts not in structures:
            bases = {v for v in combinations(sorted(pts),k) if independent(v)}
            def edges(u):
                for a, b0 in permutations(u,2):
                    if a ^ b0 in pts:
                        yield tuple(sorted((set(u)-{a}) | {a ^ b0}))
            d = distances(e,edges)
            require(set(d)==bases, "missed basis")
            structures[pts] = d
        d = structures[pts]
        ecc = max(d.values())
        counts += len(d)
        outcomes[ecc] += 1
        if len(set(b))==1 or len(set(c))==1:
            common[ecc] += 1
        else:
            require(ecc <= (5 if k==4 else 3), "noncommon bound")
        if k==4 and ecc==6:
            require(len(d)==840 and d[(7,11,13,14)]==6,"four-wire witness")
    return dict(ordered_lists=len(frames), valid=sum(outcomes.values()),
                mask_sets=len(structures), total_bases=counts,
                eccentricities=dict(outcomes), common_factor=dict(common))

@cache
def kernel(row):
    return tuple(m for m in range(1,1<<len(row)) if add(row,m)==0)

@cache
def reorders(row):
    return tuple(kernel(t) for t in permutations(row))

def pattern(terms):
    # Same slot permutation for all roles, then forget role order.
    return min(tuple(sorted(a)) for a in zip(*(reorders(r) for r in zip(*terms)),strict=True))

def flips(u):
    for i,j in permutations(range(len(u)),2):
        for a in range(3):
            v,w = list(u[i]),list(u[j])
            if v[a]!=w[a]:
                continue
            b,c = (a+1)%3, (a+2)%3
            v[b] ^= w[b]
            w[c] ^= v[c]
            result = list(u)
            result[i],result[j] = tuple(v),tuple(w)
            require(all(v+w) and len(set(result))==len(u),"nonminimal input")
            yield tuple(sorted(result))

def atom(t):
    """For dimensions at most 3, use bit 9*i + 3*j + k."""
    a,b,c = t
    return sum(c << (9*i+3*j) for i,j in product(range(3), repeat=2)
               if a >> i & 1 and b >> j & 1)

def tensor(terms):
    return reduce(xor,map(atom,terms),0)

@cache
def catalogue():
    # Include every nonzero elementary product of three 3-spaces.
    single = {atom(t):t for t in product(range(1,8),repeat=3)}
    pairs = defaultdict(list)
    for a,b in combinations(single,2):
        pairs[a^b].append((single[a],single[b]))
    require(len(single)==343 and sum(map(len,pairs.values()))==58653,"paired catalogue")
    return single,pairs

@cache
def expressions(target,k=4):
    """Return empty set for shorter rank. Otherwise enumerate unordered expressions."""
    single,pairs = catalogue()
    if not target or target in single or target in pairs:
        return frozenset()
    if k==3:
        return frozenset(tuple(sorted((a,)+b)) for x,a in single.items()
                         for b in pairs.get(target ^ x,()))
    require(k==4,"unsupported length")
    if any(target ^ x in pairs for x in single):
        return frozenset()
    return frozenset(tuple(sorted(p+q)) for x,ps in pairs.items() if x ^ target in pairs
                     for p in ps for q in pairs[x ^ target])

def describe(target,k=4):
    vertices = expressions(target,k)
    unseen = set(vertices)
    sizes = []
    while unseen:
        start = min(unseen)
        d = distances(start,flips)
        require(d.keys() <= unseen, "component check")
        diam = 0
        for u in d:
            require(len(set(u))==k and tensor(u)==target,"expression")
            paths = distances(u,flips)
            require(paths.keys()==d.keys(),"undirected graph")
            diam = max(diam,max(paths.values()))
        sizes.append((len(d),diam))
        unseen -= d.keys()
    return frozenset(map(pattern,vertices)),tuple(sorted(sizes))

def label(p):
    return "/".join(",".join(map(str,r)) for r in p)

def intrinsic(k):
    frames = [t for t in words(k) if not independent(t)]
    legal = {(a,b) for a,b in product(frames,repeat=2) if independent(paired(a,b))}
    reps = {}
    for a,b,c in product(frames,repeat=3):
        if (a,b) in legal and (b,c) in legal and (c,a) in legal:
            terms = tuple(sorted(zip(a,b,c)))
            reps.setdefault(pattern(terms),terms)
    families = {}
    minimal, all_dims = Counter(),Counter()
    for p,t in sorted(reps.items()):
        dims = "".join(map(str,sorted(len(span(row)).bit_length()-1 for row in zip(*t))))
        all_dims[dims] += 1
        family,graphs = describe(tensor(t),k)
        if not graphs:
            continue
        require(p in family and family <= reps.keys(),"pattern missing")
        require(families.setdefault(family,graphs)==graphs, "graph not invariant")
        minimal[dims] += 1
    united = set().union(*families)
    require(len(united)==sum(minimal.values())==sum(map(len,families)),"families overlap")
    return families,dict(proper_lists=len(frames),patterns=dict(all_dims),
                         minimal=dict(minimal),families=len(families),
                         disconnected=sum(len(v)>1 for v in families.values()),
                         max_diameter=max(d for v in families.values() for _,d in v))

# Nonzero coordinate indices in Table 8, rows 12-29 of Bremner and Hu,
# arXiv:1206.5179v1, p. 10. Index starts at zero in the printed lexicographic order.
BH = {
    12: (14,16,20,24),
    13: (5,7,11,15,19,21,22,25),
    14: (17,20,22,24),
    15: (8,10,12,18,21,22),
    16: (14,16,20,22,24),
    17: (14,16,18,22,25,26),
    18: (8,14,16,18),
    19: (14,16,20,21),
    20: (8,16,20,21),
    21: (8,13,19,20,21,24),
    22: (8,10,12,18,21,22,25),
    23: (8,10,12,18,21,22,23,25),
    24: (8,14,16,18,25),
    25: (8,13,18,25),
    26: (8,13,15,18,23),
    27: (8,14,16,18,22),
    28: (8,13,18,23,25),
    29: (8,13,15,19,20,21),
}

def published(families):
    observed = set()
    reports = {}
    for n,positions in BH.items():
        p,g = describe(sum(1<<i for i in positions))
        require(p in families and families[p]==g and p not in observed, "Bremner-Hu correspondence")
        observed.add(p)
        reports[n] = dict(patterns=sorted(map(label,p)), size_diameter=g)
    require(observed == families.keys(),"unidentified rank-four type")
    return reports

def main():
    tests = {i:full(i) for i in range(1,5)}
    require(tests[4]['eccentricities']==dict(enumerate([36,96,36,56,144,80,2])),"full-mode counts")
    require(tests[4]['common_factor']=={6:2},"common factor")
    three,info3 = intrinsic(3)
    four,info4 = intrinsic(4)
    require((len(four),info4['disconnected'],info4['max_diameter'])==(18,4,6),"deficient graphs")
    print(json.dumps(dict(full=tests, deficient={3:info3,4:info4}, table8=published(four),
                          triple_graphs={";".join(sorted(map(label,p))):g for p,g in three.items()},
                          status="PASS"),sort_keys=True,indent=2))

if __name__=="__main__":
    main()
