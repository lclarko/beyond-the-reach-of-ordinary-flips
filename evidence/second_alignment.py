"""Direct subset and forcing tests on the second printed-contrast example."""
import sys
from pathlib import Path
from itertools import combinations,permutations
sys.path.insert(0,str(Path(__file__).resolve().parent))
from second_example import originals,ref,reduce,ranks
def signature(z):
    # Compute individual and pair-sum ranks with binary row reduction.
    return tuple(ranks((x&7,x>>3&7,x>>6)) for x in z)
def data(z):
    return [(signature(t),tuple(sorted(signature(tuple(x^y for x,y in zip(t,s)))
                                  for s in z))) for t in z]
def comparison(z):
    ds={(i,j):signature(tuple(a^b for a,b in zip(z[i],z[j]))) for i,j in combinations(range(23),2)}
    def remap(x,p):
        vals=(x>>4,(x>>2)&3,x&3)
        return 16*vals[p[0]]+4*vals[p[1]]+vals[p[2]]
    tables=[bytes(remap(x,p) if x<64 else 0 for x in range(256)) for p in permutations(range(3))]
    codes={ij:16*a+4*b+c for ij,(a,b,c) in ds.items()}
    classes={}
    for omit in combinations(range(23),4):
        subset=sorted(set(range(23))-set(omit))
        one=bytes(codes[k] for k in combinations(subset,2))
        sig=min(bytes(sorted(one.translate(t))) for t in tables)
        classes.setdefault(sig,[]).append(tuple(i+1 for i in omit))
    return classes
def main(root):
    R,D=map(ref.parse,originals(root))
    C=list(R)
    for a,b in zip((13,14,20,23),(9,14,22,23)):C[a-1]=D[b-1]
    r,d,c=(reduce(tuple((a,b,ref.transpose(t)) for a,b,t in z)) for z in (R,D,C))
    u,v,w=[[0]+list(col) for col in zip(*r)]
    assert u[3]==u[12] and v[12]==v[15] and w[3]^w[12]^w[15]==w[4]==128 and u[4]^u[15]==u[10]==384
    assert w[8]==w[13] and u[13]==u[14] and v[8]^v[13]^v[14]==v[9]==292
    print('All receiver forcing equalities checked. Child slots 13,14',c[12],c[13])
    candidates=comparison(c)
    for name,z in [('R',r),('D',d)]:
        other=comparison(z)
        pairs=[(o,t) for s in candidates.keys()&other.keys() for t in candidates[s] for o in other[s]]
        assert len(pairs)==1
        (o,t),=pairs
        q=tuple(x for i,x in enumerate(z,1) if i not in o)
        assert set(q)=={x for i,x in enumerate(c,1) if i not in t}
        a=data(q);assert len(set(a))==19 and all(ranks(col)==9 for col in zip(*q))
        keep=[]
        for p in permutations(range(3)):
            if set(data([tuple(t[k] for k in p) for t in q]))==set(a):keep.append(p)
        assert keep==[(0,1,2)]
        print(name,'unique omission pair',pairs,'19 different labels and full spans, only identity role order')
    print('PASS')
if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:raise SystemExit("Use -IB second_alignment.py DATASET")
    main(Path(sys.argv[1]))
