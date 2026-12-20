"""Check the nine specified grafts in the Version 1 signed comparison.

The only input is the original Perminov v1.0 directory. No project or
manuscript imports. Checks these cases, not completeness of the donor test.
All factors below are in the source's trace order U,V,Z. Use CPython 3.15.1
with -IB, this file and a single directory argument. No files are written.
"""
from collections import defaultdict
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
from pathlib import Path
import json
import sys

INDEX = 'aaf4a0ac23aad1575b684d59a497981fa28321d5c11d76763299c36008a70a54'
LIBRARY = '23fa4259d903692dcae2e84a7c17f424855bf10fe67ed3ebc8150ad55bd546e0'
# Each prefix below is checked for unambiguous identification within the pinned source.
# Signed child key prefix, receiver, one-based removal, donor, insertion, rank candidate.
CASES = (
    ('71ba477e','0d2f18ac',(10,14,22,23),'37a534ec',(12,15,22,23),'2d64f7c4'),
    ('7d8b21a7','37a534ec',(12,15,22,23),'0d2f18ac',(10,14,22,23),'97be9711'),
    ('9cb3bb26','97be9711',(9,14,22,23),'5d545e59',(13,14,20,23),'37a534ec'),
    ('298e297a','bd8c11b8',(10,14,22,23),'7295d6ce',(16,19,20,23),'4f6d4bc4'),
    ('4aab5935','7295d6ce',(16,19,20,23),'bd8c11b8',(10,14,22,23),'dd31be86'),
    ('5bcfc7dc','5d545e59',(13,14,20,23),'97be9711',(9,14,22,23),'cebbf2d0'),
    ('6c212fb6','6278cbd0',(12,13,21,22),'d5bd72d9',(14,15,21,22),'2d64f7c4'),
    ('c406585d','1f4e605c',(13,14,21,22),'d5bd72d9',(14,15,21,22),'37a534ec'),
    ('feb562c2','367417d7',(12,13,21,22),'d5bd72d9',(14,15,21,22),'7c2cdb39'),
)
ORDERS = tuple(permutations(range(3)))
GT = {(3*i+j,3*j+k,3*k+i):1 for i,j,k in product(range(3), repeat=3)}

def parse(raw):
    ob=json.loads(raw)
    assert ob['dimension']==[3,3,3] and ob['rank']==23
    z=tuple(zip(*(map(tuple,ob[k]) for k in 'uvw'),strict=True))
    assert len(z)==23 and all(len(a)==9 and any(a) and all(type(x) is int and abs(x)<=1 for x in a)
                              for term in z for a in term)
    return z

def transpose(m):
    return tuple(m[3*j+i] for i in range(3) for j in range(3))

def coefficient_map(z):
    out=defaultdict(int)
    for u,v,w in z:
        for i,a in enumerate(u):
            if a:
                for j,b in enumerate(v):
                    if b:
                        for k,c in enumerate(w):
                            if c:out[i,j,k]+=a*b*c
    return {k:x for k,x in out.items() if x}

def encode(z):
    def term(t):
        u,v,w=t
        p=-next(a for a in u if a)
        q=-next(a for a in v if a)
        return bytes(1+x*s for s,r in ((p,u),(q,v),(p*q,transpose(w))) for x in r)
    return b''.join(sorted(map(term,z)))

def key(z):
    return sha256(b'atoe.scheme-identity.v1\0term\0'+b'3,3,3,23,Z,row-major\0'+encode(z)).hexdigest()

@cache
def matrix_rank(m):
    # Fraction-free elimination with arbitrary precision integers.
    rows=[list(m[k:k+3]) for k in (0,3,6)]
    k=0
    for c in range(3):
        pivot=next((i for i in range(k,3) if rows[i][c]),None)
        if pivot is None:continue
        rows[pivot],rows[k]=rows[k],rows[pivot]
        for i in range(k+1,3):
            a,b=rows[k][c],rows[i][c]
            rows[i]=[a*x-b*y for x,y in zip(rows[i],rows[k],strict=True)]
        k+=1
    return k

def pattern(z):
    rho=[tuple(map(matrix_rank,t)) for t in z]
    return min(tuple(sorted((t[i],t[j],t[k]) for t in rho)) for i,j,k in ORDERS)

def zeros(z):
    def times(x,y):
        return tuple(x[3*i]*y[j]+x[3*i+1]*y[j+3]+x[3*i+2]*y[j+6]
                     for i,j in product(range(3),repeat=2))
    # Counts by cyclic starting factor. Only their sum is needed.
    result=[]
    for k in range(3):
        group=[times(t[k],times(t[(k+1)%3],t[(k+2)%3])) for t in z]
        result.append(sum(sum(times(x,y)[::4])==0 for x,y in combinations(group,2)))
    return tuple(result)

def permute(z,p):
    odd=p in ((0,2,1),(1,0,2),(2,1,0))
    return tuple(tuple(transpose(t[i]) if odd else t[i] for i in p) for t in z)

def aligned_binary(z,recipe):
    # A tuple of zero-based old coordinates in new order for the three index spaces.
    # These permutations are exact binary witnesses, not signed identifications.
    roles,abc=recipe
    def perm(x,p,q):return tuple(x[3*i+j]%2 for i in p for j in q)
    return sorted(tuple(perm(t[i],abc[i],abc[(i+1)%3]) for i in range(3))
                  for t in permute(z,roles))

BINARY = {
    '5bcfc7dc': ((1,0,2), ((0,2,1),(2,1,0),(0,1,2))),
    '6c212fb6': ((2,0,1), ((1,0,2),(1,2,0),(0,2,1))),
    'c406585d': ((0,2,1), ((0,2,1),(1,2,0),(1,0,2))),
    'feb562c2': ((0,2,1), ((1,2,0),(2,1,0),(1,2,0))),
}

def parts(z):
    # Binary role spans in trace order. All subset sums remain tiny in these examples.
    blocks=[[tuple(sum((x%2)<<j for j,x in enumerate(a)) for a in t)] for t in z]
    assert len({b[0] for b in blocks})==23 and all(all(b[0]) for b in blocks)
    def span(vs):
        h={0}
        for v in vs:h|={x^v for x in h}
        return h-{0}
    while True:
        ss=[[span(v) for v in zip(*b)] for b in blocks]
        m=next(((i,j) for i,j in combinations(range(len(ss)),2)
                if any(a&b for a,b in zip(ss[i],ss[j]))),None)
        if m is None:return sorted((len(b) for b in blocks),reverse=True)
        i,j=m
        blocks[i].extend(blocks.pop(j))

def main(src):
    raw=(src/'dataset.json').read_bytes()
    assert sha256(raw).hexdigest()==INDEX
    meta=json.loads(raw)
    names=sorted(f"schemes/{k}/{v['filename']}.json" for k,v in meta.items() if v['ring']=='ZT')
    assert len(meta)==62029 and len(names)==len(set(names))==21585
    by_id=defaultdict(list)
    for name in names:by_id[Path(name).name.split('_')[2][:8]].append(name)
    def get(prefix):
        (name,)=by_id[prefix]
        z=parse((src/name).read_bytes())
        assert coefficient_map(z)==GT
        return z
    cases={}
    wanted=set()
    for h,r,i,d,j,expected in CASES:
        u,v=get(r),get(d)
        p=[u[a-1] for a in i]
        q=[v[b-1] for b in j]
        assert len(set(i))==len(set(j))==4 and min(i+j)>0 and max(i+j)<=23
        assert coefficient_map(p)==coefficient_map(q)
        c=list(u)
        for a,t in zip(i,q,strict=True):c[a-1]=t
        c=tuple(c)
        assert coefficient_map(c)==GT and key(c).startswith(h)
        s,t=parts(u),parts(c)
        assert s!=t
        # If two endpoints were flip-related, the finest admissible sizes would
        # agree. Transport an admissible partition and use reversibility.
        print(h,'binary nonsingletons',[x for x in s if x>1],'to',[x for x in t if x>1])
        cases[h]=c,expected
        wanted.add(pattern(c))
    assert len(cases)==9
    found=defaultdict(list)
    digest=sha256()
    for name in names:
        buf=(src/name).read_bytes()
        digest.update((sha256(buf).hexdigest()+'  '+name+'\n').encode('ascii'))
        z=parse(buf)
        pat=pattern(z)
        if pat in wanted:found[pat].append(name)
    assert digest.hexdigest()==LIBRARY
    print('Ternary sources',len(names),'aggregate',digest.hexdigest())
    matched=[]; separated=[]
    for h,(z,e) in cases.items():
        (name,)=found[pattern(z)]
        assert [name]==by_id[e]
        t=get(e)
        assert encode(z)!=encode(t)
        hits=[p for p in ORDERS if sorted(permute(z,p))==sorted(t)]
        if hits:
            (p,)=hits
            assert sum(zeros(z))==sum(zeros(t))
            matched.append(h)
            print(h,'equals',e,'under trace order',''.join('UVZ'[i] for i in p),'no sign changes')
        else:
            assert aligned_binary(z,BINARY[h])==sorted(tuple(tuple(n%2 for n in x) for x in v) for v in t)
            print(h,'binary agreement with',e,'under role and coordinate permutations',BINARY[h])
            a,b=zeros(z),zeros(t)
            assert sum(a)!=sum(b)
            separated.append(pattern(z))
            print(h,'separated from sole candidate',e,'zeros out of 759',sum(a),sum(b))
    assert len(matched)==5 and len(separated)==len(set(separated))==4
    print('PASS for nine specified crossings. Five recover earlier inputs, four differ from all 21585 over Q.')
if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:raise SystemExit('Use -IB, this script and the original v1.0 directory.')
    main(Path(sys.argv[1]).resolve())
