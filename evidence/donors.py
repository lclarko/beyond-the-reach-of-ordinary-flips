"""All direct signed donor crossings in the pinned ternary pool, after closure.py.

Pull each verified crossing back to a source file. Intersect the four
postings of the required terms, so no donor block classifier is needed.
"""
from collections import defaultdict
from functools import cache
from hashlib import sha256
from pathlib import Path
from struct import iter_unpack
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from originals import originals,filenames,reduce,signed
from matrix import transpose,inverse
from actions import product
from closure import Components

def unpack(raw):
    return tuple(iter_unpack('<3H',raw))

def undo(t,action,seed=False):
    """Undo left cyclic shift, possible reflected swap and simultaneous bases.
    For seeds the recorded bases are inverse. For a crossing they are direct.
    """
    j,f,*p=action
    if not seed:
        p=list(map(inverse,p))
    a,b,c=[product(product(p[i],t[i]),inverse(p[(i+1)%3])) for i in range(3)]
    u=(transpose(a),transpose(c),transpose(b)) if f else (a,b,c)
    return u[-j:]+u[:-j] if j else u

def recipe(root,d):
    names=filenames(root)
    verts=(d/'vertices.bin').read_bytes()
    assert sha256(verts).hexdigest()=='97f620f01c0641a4aa42b54c4a8fd2bbb079e2544fad466b8def53b67eff9591'
    def vertex(i):
        return unpack(verts[i*138:(i+1)*138])
    moves=defaultdict(list)
    for row in (d/'across.txt').read_text().splitlines():
        n,x,y,*g=map(int,row.split())
        moves[x].append((n,y,g))
    groups=Components()
    with (d/'flips.txt').open() as f:
        for row in f:
            x,y,_=row.split(maxsplit=2)
            groups.join(int(x),int(y))
    comp=groups.vector()
    seeds=[tuple(map(int,row.split())) for row in (d/'seeds.txt').read_text().splitlines()]
    assert len(seeds)==len(names)
    table=(d/'sources.bin').read_bytes()
    assert sha256(table).hexdigest()=='6f19cc6f599d1f3fd51d94a5a96041c6869d7f7a89cc500acfe78116056ba3f2'
    def raw(i):return unpack(table[i*138:(i+1)*138])
    queries=[]
    targets=set()
    used=set()
    for i,(v,*s) in enumerate(seeds):
        if v not in moves: continue
        used.add(i)
        receiver=raw(i)
        assert set(receiver)=={undo(t,s,True) for t in vertex(v)}
        for n,y,g in moves[v]:
            proposal={undo(undo(t,g),s,True) for t in vertex(y)}
            old=tuple(k for k,t in enumerate(receiver) if t not in proposal)
            new=tuple(sorted(proposal-set(receiver)))
            assert len(new)==len(old)==4
            queries.append((i,old,new,n,y))
            targets.update(new)
    assert len(used)==1019 and len(queries)==len({q[:3] for q in queries})==3066
    postings=defaultdict(set)
    for i in range(len(names)):
        for t in raw(i):
            if t in targets:postings[t].add(i)
    @cache
    def source(i):
        z=signed.parse((root/names[i]).read_bytes())
        assert reduce(z)==raw(i)
        return z
    valid=[]
    trials=0
    for i,old,new,n,y in queries:
        for j in sorted(set.intersection(*(postings[t] for t in new))):
            trials+=1
            donor=raw(j)
            insert=tuple(k for k,t in enumerate(donor) if t in new)
            assert len(insert)==4
            u,dn=source(i),source(j)
            if signed.coefficient_map(u[k] for k in old)!=signed.coefficient_map(dn[k] for k in insert):
                continue
            child=list(u)
            for a,b in zip(old,insert,strict=True):child[a]=dn[b]
            assert signed.coefficient_map(child)==signed.GT
            assert signed.parts(u)!=signed.parts(child)
            assert comp[seeds[i][0]]!=comp[y]==comp[seeds[j][0]]
            valid.append((i,old,j,insert,n,y,tuple(child)))
    assert (trials,len(valid))==(54,20)
    # Use byte strings, not hashes, for all signed membership tests.
    required={signed.encode(row[-1]) for row in valid}
    assert len(required)==17
    earlier={}
    for k,(name,src) in enumerate(originals(root)):
        assert name==names[k] and reduce(src)==raw(k)
        z=signed.encode(src)
        if z in required: earlier[z]=name
    assert len(earlier)==8
    assert {signed.key(row[-1])[:8] for row in valid if signed.encode(row[-1]) not in earlier}=={c[0] for c in signed.CASES}
    first={}
    for ix,(label,*_) in enumerate(seeds):
        first.setdefault(label,names[ix])
    results=[]
    for i,old,j,insert,n,y,c in valid:
        results.append(dict(receiver=names[i],donor=names[j],remove=[1+a for a in old],
                            insert=[1+a for a in insert],child=signed.key(c),crossing=n,
                            binary_class=y,binary_original=first[y],
                            signed_original=earlier.get(signed.encode(c))))
    assert len({r['binary_class'] for r in results})==14
    assert len({tuple(sorted((comp[seeds[i][0]],comp[y]))) for i,_,_,_,_,y,_ in valid})==1
    return dict(receivers=len(used),insertions=len(queries),directed=trials,signed=len(valid),
                distinct_signed=len(required),already_signed=len(earlier),distinct_binary=14,
                recipes=results,status='PASS')

if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=3:raise SystemExit('Use -IB donors.py DATASET WORK')
    print(json.dumps(recipe(*map(Path,sys.argv[1:])),indent=2,sort_keys=True))
