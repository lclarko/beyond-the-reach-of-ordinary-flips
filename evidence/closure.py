"""Check all deficient four-sets, positive crossing maps, components and reach."""
from collections import Counter
from functools import cache
from hashlib import file_digest
from itertools import permutations
import json
from pathlib import Path
import struct
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from actions import image
from matrix import vertex, transpose
from local_graphs import (add, distances, expressions, flips, kernel, pattern,
                          require, span, tensor)

N=60099
ROW = struct.Struct('<69H')
EXCEPTIONAL = {(3,13,14),(3,15,15)}

def pin(path,digest):
    with path.open('rb') as f:
        require(file_digest(f,'sha256').hexdigest()==digest,path.name)

def read(f,n):
    f.seek(ROW.size*n)
    w=ROW.unpack(f.read(ROW.size))
    return tuple((a,b,transpose(z)) for a,b,z in zip(w[::3],w[1::3],w[2::3],strict=True))

def prototype(mask):
    # The highest relation bit specifies the dependent column.
    skip=mask.bit_length()-1
    row=[]
    unit=1
    for j in range(4):
        row.append(0 if j==skip else unit)
        if j!=skip:
            unit *= 2
    row[skip]=add(row,mask)
    require(kernel(tuple(row))==(mask,),"prototype")
    return tuple(row)

@cache
def analyze(masks):
    t=tuple(sorted(zip(*(prototype(m) for m in masks),strict=True)))
    require(pattern(t)==tuple((m,) for m in masks),"noncanonical input")
    solutions=expressions(tensor(t))
    require(t in solutions,"not a rank-four block")
    d=distances(t,flips)
    require(d.keys()<=solutions and max(d.values())<=5,"internal graph")
    other=tuple(sorted(solutions-d.keys()))
    require((len(d),len(other))==(3,3) if masks in EXCEPTIONAL else not other,
            "unexpected disconnected block")
    return t,other,len(d),max(d.values())

def embedding(t,slots,masks):
    # Locate the lexicographically first pair (role order, slot order)
    # that realizes this pattern. This is only a local linear map.
    choices=[]
    for order in permutations(slots):
        rows=tuple(zip(*(t[i] for i in order),strict=True))
        roles=sorted((kernel(row),i) for i,row in enumerate(rows))
        if tuple(r for r,_ in roles)==tuple((m,) for m in masks):
            choices.append((tuple(i for _,i in roles),order))
    require(choices,"placement pattern mismatch")
    roles,order=min(choices)
    bases=[]
    for r,m in zip(roles,masks,strict=True):
        b=tuple(t[i][r] for j,i in enumerate(order) if j!=m.bit_length()-1)
        require(len(span(b))==8,"local basis")
        bases.append(b)
    def transform(block):
        out=[]
        for point in block:
            raw=[0]*3
            for j,r in enumerate(roles):
                raw[r]=add(bases[j],point[j])
            out.append(tuple(raw))
        return tuple(sorted(out))
    return transform

def insertions(data,scan,hist):
    last=()
    with (data/'vertices.bin').open('rb') as f,scan.open() as rows:
        for line in rows:
            n,i,j,k,l,*rest=map(int,line.split())
            slots=(i,j,k,l)
            masks=tuple(rest)
            require(0<=n<N and 0<=i<j<k<l<23 and (n,slots)>last,"order")
            last=n,slots
            initial,other,_,_=analyze(masks)
            hist[masks]+=1
            if not other:
                continue
            state=read(f,n)
            g=embedding(state,slots,masks)
            old=tuple(sorted(state[p] for p in slots))
            require(g(initial)==old,"source block")
            alts=tuple(g(q) for q in other)
            require(len(set(alts))==3,"repeated alternative")
            yield n,state,old,alts

class Components:
    def __init__(self):
        self.parent=list(range(N))
    def get(self,x):
        while self.parent[x]!=x:
            self.parent[x]=self.parent[self.parent[x]]
            x=self.parent[x]
        return x
    def join(self,x,y):
        a,b=self.get(x),self.get(y)
        self.parent[max(a,b)]=min(a,b)
    def vector(self):
        return [self.get(i) for i in range(N)]


def verify(data):
    scan=data/'exceptions.txt'
    pin(data/'vertices.bin','97f620f01c0641a4aa42b54c4a8fd2bbb079e2544fad466b8def53b67eff9591')
    pin(scan,'aa697942e7bd9eac68a928cd02104fde8b1abf412f256ecb14d06cd97a284e90')
    from originals import PINS
    for name,h in PINS.items():
        pin(data/(name+'.txt'),h)
    seeds={int(row.split()[0]) for row in (data/'seeds.txt').read_text().splitlines()}
    groups=Components()
    with (data/'flips.txt').open() as edges:
        ordinary=set()
        for line in edges:
            x,y,_=line.split(maxsplit=2)
            u,v=int(x),int(y)
            groups.join(u,v)
            if u!=v:
                ordinary.add((u,v))
    require(all((v,u) in ordinary for u,v in ordinary),'ordinary reversals')
    n_edges=len(ordinary)//2
    del ordinary
    before=groups.vector()
    def reach(labels):
        met={labels[i] for i in seeds}
        return {i for i,c in enumerate(labels) if c in met}
    a=reach(before)
    require((len(seeds),len(a),len(set(before)),len({before[i] for i in a}))
            ==(9408,60035,531,530),'ordinary components')
    hist=Counter()
    ordered=set()
    with (data/'across.txt').open() as maps,(data/'vertices.bin').open('rb') as f:
        for x,state,old,alts in insertions(data,scan,hist):
            fixed=set(state)-set(old)
            require(len(fixed)==19,'background')
            for alt in alts:
                k,source,y,*sym=map(int,next(maps).split())
                require(k==len(ordered) and x==source and 0<=y<N and (x,y) not in ordered,'map order')
                require(before[x]!=before[y],'stayed in component')
                child=tuple(fixed)+alt
                vertex(child)
                require({image(t,tuple(sym)) for t in child}==set(read(f,y)),'full target map')
                ordered.add((x,y))
                groups.join(x,y)
        require(not maps.read(),'extra map')
    require(len(hist)==16 and sum(hist.values())==74783 and
            hist[3,13,14]==1516 and hist[3,15,15]==758,'patterns')
    require(len(ordered)==6822 and all((y,x) in ordered for x,y in ordered),'directed reversals')
    require((5000,5002) in ordered and 5000 in a and 5002 not in a,'specified bridge')
    bridges={(before[x],before[y]) for x,y in ordered}
    require(len(bridges)==54 and len({u for u,v in bridges})==52,'component edges')
    after=groups.vector()
    partition=Counter(Counter(after[i] for i in set(before)).values())
    require(partition=={1:479,2:23,3:2} and len(set(after))==504,'joined graph')
    b=reach(after)
    require(len(b)==N and len(b-a)==64 and len({before[i] for i in b-a})==1,'reach')
    inside=sum(x in a and y in a for x,y in ordered)//2
    require(inside==3267,'initial crossings')
    return dict(ordinary_edges=n_edges,components=[len(set(before)),len(set(after))],
                mergers=dict(partition),reach=[len(seeds),len(a),len(b)],directed=len(ordered),
                starts=len({x for x,y in ordered}),component_pairs=len(bridges)//2,
                inside_ordinary_closure=inside,
                patterns=[dict(masks=m,count=n,local_size=analyze(m)[2],
                               farthest=analyze(m)[3],elsewhere=len(analyze(m)[1]))
                          for m,n in sorted(hist.items())],status='PASS')

if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:raise SystemExit('Use -IB closure.py WORK')
    print(json.dumps(verify(Path(sys.argv[1])),indent=2,sort_keys=True))
