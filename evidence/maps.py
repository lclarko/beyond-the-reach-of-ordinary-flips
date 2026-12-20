"""Check the recipe table and the map appendix of one integrated article."""
from pathlib import Path
from hashlib import sha256
from itertools import permutations,combinations
from functools import cache
import json,sys,re
sys.path.insert(0,str(Path(__file__).resolve().parent))
from originals import filenames,signed
from matrix import GOAL,tensor,term_id

@cache
def rank(m):
    a,b,c,d,e,f,g,h,i=m
    if a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g):return 3
    return 2 if any(m[3*x+p]*m[3*y+q]!=m[3*x+q]*m[3*y+p]
                    for x,y in combinations(range(3),2) for p,q in combinations(range(3),2)) else int(any(m))
def trace_eval(z):
    def times(a,b):
        return tuple(sum(x*y for x,y in zip(a[k:k+3],b[l::3],strict=True)) for k in (0,3,6) for l in range(3))
    total=0
    for k in range(3):
        t=[times(times(x[k],x[(k+1)%3]),x[(k+2)%3]) for x in z]
        total+=sum(sum(x*y for x,y in zip(m,signed.transpose(n)))==0 for m,n in combinations(t,2))
    return total
def check(src,article):
    ids={}
    for name in filenames(src):
        key=Path(name).stem.split('_')[2][:8]
        ids.setdefault(key,[]).append(name)
    paths={}
    @cache
    def load(k):
        (name,)=ids[k]
        raw=(src/name).read_bytes()
        paths[k]=dict(path=name,sha256=sha256(raw).hexdigest())
        t=signed.parse(raw)
        assert tensor(ordinary(t))==GOAL
        return t
    def ordinary(z):return tuple((u,v,signed.transpose(w)) for u,v,w in z)
    def compact(z):return tuple(tuple(tuple(x%2 for x in a) for a in t) for t in z)
    assert sha256((src/'dataset.json').read_bytes()).hexdigest()==signed.INDEX
    _, recipes = article.read_text().split(r'\label{nine}')
    tex=recipes.split(r'\bottomrule',1)[0]
    lines=[s for s in tex.splitlines() if s.startswith(r'\texttt{')]
    out={}
    for (h,r,old,d,new,candidate),line in zip(signed.CASES,lines,strict=True):
        fields=[a.strip() for a in line.removesuffix(r'\\').split('&')]
        fmt=lambda k:r'\texttt{'+k+'}'
        xs=lambda t:','.join(map(str,t))
        assert fields[:4]==[fmt(h),fmt(r)+' '+xs(old),fmt(d)+' '+xs(new),fmt(candidate)]
        receiv,donor,target=map(load,(r,d,candidate))
        child=list(receiv)
        for i,j in zip(old,new,strict=True):child[i-1]=donor[j-1]
        x=ordinary(child)
        assert tensor(x)==GOAL and term_id(x)==signed.key(child) and term_id(x).startswith(h)
        assert tensor(x[i-1] for i in old)==tensor(ordinary(receiv)[i-1] for i in old)
        a,b=map(trace_eval,(child,target))
        for p in permutations(range(3)):
            assert trace_eval(signed.permute(child,p))==a
        assert all(rank(m)==signed.matrix_rank(m) for t in [*child,*target] for m in t)
        if h in signed.BINARY:
            role,perm=signed.BINARY[h]
            z=signed.permute(child,role)
            transformed=[tuple(tuple(m[3*i+j]%2 for i in perm[k] for j in perm[(k+1)%3])
                               for k,m in enumerate(t)) for t in z]
            destination=compact(target)
            assert fields[4]==f'{a}, {b}' and a!=b
        else:
            role,=tuple(p for p in signed.ORDERS if set(signed.permute(child,p))==set(target))
            perm=((0,1,2),)*3
            transformed=signed.permute(child,role)
            destination=target
            assert fields[4]==r'\('+''.join('UVZ'[k] for k in role)+r'\)' and a==b
        slots=[destination.index(t)+1 for t in transformed]
        assert sorted(slots)==list(range(1,24))
        out[h]=dict(signed_id=term_id(x),receiver=r,remove=old,donor=d,insert=new,candidate=candidate,
                    role_order=''.join('UVZ'[k] for k in role),signed_exact=h not in signed.BINARY,
                    index_orders=[[x+1 for x in p] for p in perm],target_slots=slots,zeros=[a,b])
    return dict(inputs=paths,maps=out,status='PASS')
def check_appendix(article, results):
    """Read the printed coordinate orders and first slot map as well."""
    before, table = article.read_text().split(r'\label{positive}')
    entries, tail = table.split(r'\bottomrule',1)
    rows = [s for s in entries.splitlines() if s.startswith(r'\texttt{')]
    for (child,*_),line in zip(signed.CASES,rows,strict=True):
        result = results['maps'][child]
        expected = [r'\texttt{'+child+'}', r'\texttt{'+result['candidate']+'}',
                    r'\('+result['role_order']+r'\)']
        expected += [''.join(map(str,order)) for order in result['index_orders']]
        assert line.removesuffix(r'\\').split('&') == expected
    first = tail.split(r'\[',1)[1].split(r'\]',1)[0].strip().removesuffix('.')
    assert list(map(int,first.split(','))) == results['maps']['71ba477e']['target_slots']

if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit('Use -IB maps.py DATASET manuscript.tex')
    data, article = map(Path, sys.argv[1:])
    result = check(data, article)
    check_appendix(article, result)
    result['appendix_readback']='9 positive maps and first slot bijection'
    print(json.dumps(result,indent=2,sort_keys=True))
