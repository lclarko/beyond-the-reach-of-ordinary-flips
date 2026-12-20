"""Two-file verification of the second crossing and its entire receiver component."""
from pathlib import Path
from collections import Counter,deque
from itertools import combinations,permutations
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import nine_presentations as ref

RECEIVER='schemes/4x^2y^2z^2+2x^2y^2z+3x^2yz^2+xy^2z^2+xy^2z+xyz^2+11xyz/3x3x3_m23_5d545e59120f8ced20551637c6399b6083e0ca22_ZT.json'
DONOR='schemes/4x^2y^2z^2+2x^2y^2z+2x^2yz^2+xy^2z+2xyz^2+12xyz/3x3x3_m23_97be9711727f1cf27519584e7776794dec06846c_ZT.json'
def reduce(z):
    return tuple(tuple(sum((v%2)<<j for j,v in enumerate(M)) for M in t) for t in z)
def good(z):return len(z)==len(set(z))==23 and all(min(t)>0 for t in z)
def flip(z,i,j,k):
    t=list(z); a=list(t[i]);b=list(t[j])
    assert a[k]==b[k]
    a[(k+1)%3]^=b[(k+1)%3]
    b[(k+2)%3]^=a[(k+2)%3]
    t[i]=tuple(a);t[j]=tuple(b)
    return tuple(t)
def neighbors(z):
    for k,col in enumerate(zip(*z)):
        for i,j in combinations(range(len(z)),2):
            if col[i]==col[j]:
                for x,y in ((i,j),(j,i)):
                    u=flip(z,x,y,k)
                    assert good(u)
                    yield tuple(sorted(u))
def ranks(vs):
    b={}
    for v in vs:
        while v:
            m=v&-v
            if m not in b:b[m]=v;break
            v^=b[m]
    return len(b)
def outer(a,b):
    return sum(b<<(9*i) for i in range(9) if a>>i&1)
def score(z):
    return sum(ranks((m&7,(m>>3)&7,m>>6))==1 for col in zip(*z)
               for a,b in combinations(col,2) for m in [a^b])
def audit(z):
    root=tuple(sorted(z)); distances={root:0};q=deque([root])
    totals=Counter()
    while q:
        u=q.popleft()
        for k in range(3):
            assert ranks(outer(t[k-1],t[k-2]) for t in u)==23
        for a,b,c in combinations(u,3):
            n=sum(x!=y and x!=w and y!=w and (x^y^w)!=0 for x,y,w in zip(a,b,c))
            totals[n]+=1
        for v in neighbors(u):
            if v not in distances:
                distances[v]=distances[u]+1
                q.append(v)
                assert len(distances)<=500
    print('Receiver literal states, layers',len(distances),sorted(Counter(distances.values()).items()))
    print('Paired lists of rank 23',3*len(distances),'triples by number of independent roles',sorted(totals.items()))
    assert not totals[0] and totals.total()==1771*len(distances)
    return distances
PINS=('97f1b0530d161939d8ff52bca59fb487e37e51ccd79d7122b290f67961afa9e1',
      'b1be6cfb8bc0e983768aa2802d507faee53caa5667efedebb261f9c2c9269f3b')
def originals(src):
    raw=[(src/n).read_bytes() for n in (RECEIVER,DONOR)]
    if tuple(ref.sha256(buf).hexdigest() for buf in raw)!=PINS:
        raise ValueError('second crossing source bytes differ from pinned originals')
    return raw

def main(src):
    raw=originals(src)
    for buf in raw:print('Source',ref.sha256(buf).hexdigest())
    R,D=map(ref.parse,raw)
    a=[13,14,20,23]; b=[9,14,22,23]
    assert ref.coefficient_map(R[i-1] for i in a)==ref.coefficient_map(D[i-1] for i in b)
    C=list(R)
    for i,j in zip(a,b):C[i-1]=D[j-1]
    assert all(ref.coefficient_map(z)==ref.GT for z in [R,D,C])
    assert ref.key(C)=='5bcfc7dccd2da656db4eef74c86a6c650b6f05ce9ed9b82371bb5905c6ebb6f2'
    print('Signed child',ref.key(C),'729 integer coefficients per partial/whole tensor checked')
    assert ref.parts(R)==[5,4]+[1]*14 and ref.parts(C)==[5,2]+[1]*16
    print('Finest parts, R and C',ref.parts(R),ref.parts(C))
    r,d,c=map(reduce,(R,D,C))
    assert all(map(good,(r,d,c)))
    assert [len(set(x)&set(y)) for x,y in ((r,d),(r,c),(d,c))]==[15,19,19]
    print('Binary shared terms RD RC DC',15,19,19)
    degrees=[len(set(neighbors(z))) for z in (r,d,c)]
    assert degrees==[8,6,6]
    print('First-step degrees R D C',*degrees)
    w=d
    for i,j,k in [(12,15,'W'),(3,12,'U'),(12,13,'V')]:
        w=flip(w,i-1,j-1,'UVW'.index(k))
        assert good(w)
    assert set(w)==set(c)
    bins=[sorted(score(t) for t in [z,*neighbors(z)]) for z in (d,c)]
    print('Donor and child rank-one pair-sum counts on radius-one balls',bins)
    assert set(bins[0]).isdisjoint(bins[1])
    states=audit(r)
    assert len(states)==384 and sorted(Counter(states.values()).items())==list(enumerate([1,8,22,36,65,72,76,60,36,8]))
    print('PASS')
if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:raise SystemExit('Use -IB, this file, and the Perminov v1.0 root directory')
    main(Path(sys.argv[1]))
