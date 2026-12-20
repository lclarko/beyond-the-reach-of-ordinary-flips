"""Parse the actual TeX table. Check the masks, signed controls and two alignments."""
from pathlib import Path
from itertools import combinations,permutations
import json,re,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from crossing.verify import source,OLD,NEW,MOVES
from matrix import GOAL,binary,walk,neighbors,tensor,rank,vertex
from second_alignment import comparison,data

def entry(s):
    m=re.fullmatch(r'([0-9]+)(?:_\{([0-9]+)\})?',s.strip())
    yes,no=int(m[1]),int(m[2] or '0')
    assert 0<yes<512 and no & ~yes==0
    return tuple(((yes>>i)&1)-2*((no>>i)&1) for i in range(9))

def alignment(x,y):
    results=[]
    candidates=comparison(y)
    for s,xx in comparison(x).items():
        for old in xx:
            for new in candidates.get(s,()):
                kept=tuple(t for i,t in enumerate(x,1) if i not in old)
                assert set(kept)=={t for i,t in enumerate(y,1) if i not in new}
                sig=data(kept)
                assert len(set(sig))==19 and [rank(row) for row in zip(*kept)]==[9,9,9]
                allowed=[p for p in permutations(range(3)) if set(data([tuple(t[k] for k in p) for t in kept]))==set(sig)]
                assert allowed==[(0,1,2)]
                results.append((old,new))
    assert len(results)==1
    return results[0]

def check_route(tex, r, d, t, route):
    """Bind the complementary four-slot blocks and every new route column."""
    def table(label):
        pre, body = tex.read_text().split(r'\label{'+label+'}')
        return body.split(r'\midrule',1)[1].split(r'\bottomrule',1)[0].strip().splitlines()
    common = set(r) & set(d)
    assert len(common)==15 and common <= set(t)
    def indices(x, used):
        return tuple(i for i,term in enumerate(x,1) if term not in used)
    keep_r = indices(r, common | {r[i-1] for i in OLD})
    keep_d = indices(d, common | {d[i-1] for i in NEW})
    assert keep_d == (4,11,13,14) and keep_r == (4,6,13,15)
    def block(role, slots):
        return r'\('+role+r'\) slots \('+','.join(map(str,slots))+r'\)'
    parts = [(r'Receiver \(R\)',block('R',OLD),block('R',keep_r)),
             (r'Child \(C\)',block('D',NEW),block('R',keep_r)),
             (r'Donor \(D\)',block('D',NEW),block('D',keep_d))]
    for line,(name,lhs,rhs) in zip(table('halves'),parts,strict=True):
        assert [x.strip() for x in line.removesuffix(r'\\').split('&')] == [name,'15',lhs,rhs]
    assert {i for i,j,k in MOVES}|{j for i,j,k in MOVES} == set(keep_d)
    for row, slot in zip(table('route'),keep_d,strict=True):
        fields = [str(slot)]
        for frame in route:
            fields.append(r'\(('+','.join(map(str,frame[slot-1]))+r')\)')
        fields.append(str(t.index(route[-1][slot-1])+1))
        assert fields == [x.strip() for x in row.removesuffix(r'\\').split('&')]
    assert set(keep_r) == {t.index(route[-1][slot-1])+1 for slot in keep_d}
    return dict(shared=15,unchanged_receiver=keep_r,changed_donor=keep_d,frames=len(route))

def proof(tex):
    src=tex.read_text().split(r'\label{parents}')[1].split(r'\midrule')[1].split(r'\bottomrule')[0]
    rows=[]
    for i,row in enumerate(src.strip().splitlines(),1):
        pos,*t=row.strip().removesuffix(r'\\').split('&')
        assert int(pos)==i and len(t)==6
        rows.append(tuple(map(entry,t)))
    a=tuple(t[:3] for t in rows)
    b=tuple(t[3:] for t in rows)
    assert a==source('receiver') and b==source('donor')
    c=list(a)
    for i,j in zip(OLD,NEW,strict=True):c[i-1]=b[j-1]
    assert tensor(a)==tensor(b)==tensor(c)==GOAL
    assert tensor(a[i-1] for i in OLD)==tensor(b[j-1] for j in NEW)
    r,d,t=map(binary,(a,b,c))
    for s in (r,d,t):vertex(s)
    route=walk(d,MOVES)
    assert set(route[-1])==set(t)
    assert set(walk(d,[MOVES[i] for i in (0,2,1)])[-1])==set(t)
    def near(x):return {tuple(sorted(y)) for y,_ in neighbors(x)}
    first=near(r)
    assert [len(near(x)) for x in (r,d,t)]==[6,8,8]
    assert sum(len(near(y)&first) for y in first)==6
    assert r[3][0]==r[12][0] and r[12][1]==r[14][1]
    assert r[3][2]^r[12][2]^r[14][2]==r[5][2]==128 and r[5][0]^r[14][0]==r[2][0]==320
    assert t[8][1]==t[9][1]==292 and t[9][0]==t[13][0]==2
    assert t[8][2]^t[9][2]^t[13][2]==t[11][2]==292
    # Negative controls. Both are intentionally wrong.
    trans=lambda w:tuple(w[(k%3)*3+k//3] for k in range(9))
    wrong=tensor((u,v,trans(w)) for u,v,w in a)
    changed=list(c)
    u,v,w=changed[9]
    changed[9]=(u,v,tuple(-x for x in w))
    assert binary(changed)==t
    failures=[sum(m!=n for m,n in zip(test,GOAL,strict=True)) for test in (wrong,tensor(changed))]
    assert failures==[36,12]
    return dict(displayed=check_route(tex,r,d,t,route),signed_entries=1242,degrees=[6,8,8],edges_between_neighbors=3,
                failed_equations_in_negative_controls=failures,donor_commands=MOVES,
                receiver_omissions=alignment(r,t),donor_omissions=alignment(d,t),status='PASS')
if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:raise SystemExit('Use -IB printed.py manuscript.tex')
    print(json.dumps(proof(Path(sys.argv[1])),indent=2,sort_keys=True))
