"""Ordinary masks, arithmetic and literal paths, from the example reader for this paper."""
from collections import Counter, deque
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = '6f9d4e1755e84ea788583ebb73b9f15766c558354ce00e4f9951aa24245b1b63'
IDENTITY = 273
GOAL = tuple(int(i % 3 == j // 3 and 3*(i//3)+j%3 == k)
             for i,j,k in product(range(9),repeat=3))
def check(ok, why):
    if not ok:
        raise ValueError(why)

def transpose(a):
    return sum(((a >> (3*i+j)) & 1) << (3*j+i)
               for i,j in product(range(3),repeat=2))

def mul(a,b):
    return sum((sum(((a >> (3*i+k)) & 1)*((b >> (3*k+j)) & 1)
                    for k in range(3))%2) << (3*i+j)
               for i,j in product(range(3),repeat=2))

@cache
def inverse(m):
    return next(x for x in range(512) if mul(m,x)==mul(x,m)==IDENTITY)

def rank(words):
    pivots = {}
    for v in words:
        while v:
            col = v.bit_length()
            if col not in pivots:
                pivots[col] = v
                break
            v ^= pivots[col]
    return len(pivots)

def parse(data):
    lines = data.decode('ascii').splitlines()
    check(len(lines)==92, 'expected 23 blocks')
    out = []
    for index in range(0,92,4):
        rows = [line.split('|') for line in lines[index:index+3]]
        check(all(len(row)==3 for row in rows),'HKS fields')
        u,v,z = (tuple(map(int,' '.join(parts).split())) for parts in zip(*rows,strict=True))
        check(all(len(part)==9 and set(part)<={-1,0,1} and any(part) for part in (u,v,z)), 'HKS entry')
        out.append((u,v,tuple(z[i+3*j] for i in range(3) for j in range(3))))
    return tuple(out)

def tensor(terms):
    """All 729 integer coordinates, left input then right then ordinary output."""
    v = [0]*729
    for a,b,c in terms:
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if y:
                        for k,z in enumerate(c):
                            v[81*i+9*j+k] += x*y*z
    return tuple(v)

def term_id(terms):
    prefix = b'atoe.scheme-identity.v1\0term\x003,3,3,23,Z,row-major\0'
    def canonical(term):
        return min(bytes(1+s*x for vec,s in zip(term,(a,b,a*b),strict=True) for x in vec)
                   for a,b in product((-1,1),repeat=2))
    return sha256(prefix+b''.join(sorted(map(canonical,terms)))).hexdigest()

def binary(scheme):
    return tuple(tuple(sum((x%2)<<i for i,x in enumerate(v)) for v in term)
                 for term in scheme)

def vertex(state):
    check(len(state)==len(set(state))==23 and all(0<a<=511 for t in state for a in t)
          and all(len(t)==3 for t in state),'inactive or duplicate term')
    masks = [0]*81
    for a,b,c in state:
        for i in range(9):
            if a>>i & 1:
                for j in range(9):
                    if b>>j & 1:
                        masks[i*9+j] ^= c
    check(all(masks[i*9+j]==(1 << (3*(i//3)+j%3) if i%3==j//3 else 0)
              for i,j in product(range(9),repeat=2)), 'binary tensor identity')

def flip(state,i,j,s):
    """Physical positions i,j and role s all zero-based. Return None if illegal."""
    a,b = state[i],state[j]
    if i==j or a[s]!=b[s]:
        return None
    x,y = list(a),list(b)
    p,q = (s+1)%3,(s+2)%3
    x[p] ^= b[p]
    y[q] ^= a[q]
    x,y = tuple(x),tuple(y)
    if not all(x+y) or x==y or x in state or y in state:
        return None
    v = list(state)
    v[i],v[j] = x,y
    return tuple(v)

def neighbors(state,slots=range(23)):
    for i,j in permutations(slots,2):
        for s in range(3):
            if state[i][s]==state[j][s] and (child:=flip(state,i,j,s)) is not None:
                yield child,(i+1,j+1,'UVW'[s])

def walk(state,moves):
    out = [state]
    for i,j,s in moves:
        state = flip(state,i-1,j-1,'UVW'.index(s))
        check(state is not None, 'illegal move')
        vertex(state)
        out.append(state)
    return out

def ball(state,depth):
    start = tuple(sorted(state))
    distance = {start:0}
    queue = deque([start])
    while queue:
        u = queue.popleft()
        if distance[u] < depth:
            for v,_ in neighbors(u):
                v = tuple(sorted(v))
                if v not in distance:
                    vertex(v)
                    distance[v] = distance[u]+1
                    queue.append(v)
    return dict(sorted(distance.items(),key=lambda item:(item[1],item[0])))

RANK = [rank([(a>>i)&7 for i in (0,3,6)]) for a in range(512)]
def invariants(state):
    first = second = 0
    for (u,v,w),(x,y,z) in combinations(state,2):
        a,b,c = RANK[u^x], RANK[v^y], RANK[w^z]
        first += a+b+c
        second += a*b*c
    return first,second,sum(RANK[u]==RANK[v]==RANK[w]==1 for u,v,w in state)

