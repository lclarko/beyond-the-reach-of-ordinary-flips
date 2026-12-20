"""One earlier HKS pair only. No assertion about other pairs."""
from pathlib import Path
import sys,tarfile
from hashlib import sha256
from collections import Counter,deque
sys.path.insert(0,str(Path(__file__).resolve().parent))
from matrix import (parse,tensor,GOAL,binary,ARCHIVE,rank,vertex,ball,invariants,
                    walk,neighbors,term_id)
PARENTS={
   'schemes/20x2+49x+4y6+8y4+11y3+z33+2z28/i47w257c358i-000.tab':
      '1d03587a878f995faae26c6d13ce2d6c3a8dd5eb88cfc7d8a33bf04fb7290c59',
   'schemes/19x2+50x+4y6+7y4+12y3+z33+z28+z27/i32w263c369i-000.tab':
      'fb9d604fd4d99a95653d878662d65fd4128fbf7ae4bf01d63fa225d327c3169c'
}
def five(archive):
    assert sha256(archive.read_bytes()).hexdigest()==ARCHIVE
    terms={}
    with tarfile.open(archive,'r:gz') as f:
        for row in f:
            if row.name in PARENTS:
                assert row.isfile() and row.name not in terms
                data=f.extractfile(row).read()
                assert sha256(data).hexdigest()==PARENTS[row.name]
                terms[row.name]=parse(data)
    r,d=(terms[k] for k in PARENTS)
    slots=(13,16,19,22)
    c=tuple(d[k] if k in slots else r[k] for k in range(23))
    assert tensor(r)==tensor(d)==tensor(c)==GOAL
    assert term_id(c)=='33b625784260d433ed90639d7232c5bfa9b33e90a79be6ec9905fabd1689803e'
    assert tensor(r[i] for i in slots)==tensor(d[i] for i in slots)
    R,D,C=map(binary,(r,d,c))
    for t in R,D,C:vertex(t)
    assert len(set(R)&set(C))==19
    path=[(17,20,'U'),(14,20,'W'),(14,23,'U'),(17,20,'U'),(20,23,'W')]
    assert set(walk(R,path)[-1])==set(C)
    balls=[ball(t,2) for t in (R,C)]
    pairs=[{invariants(t)[:2] for t in b} for b in balls]
    assert [len(b) for b in balls+pairs]==[65,61,63,60] and not pairs[0]&pairs[1]
    start=tuple(sorted(R[i] for i in slots))
    assert [rank(col) for col in zip(*start)]==[2,4,2]
    assert rank(sum(t[2]<<(9*i) for i in range(9) if t[0]>>i&1) for t in start)==4
    q=deque([start]);dist={start:0}
    while q:
        s=q.popleft()
        for u,_ in neighbors(s,range(4)):
            z=tuple(sorted(u))
            if z not in dist:
                dist[z]=dist[s]+1
                q.append(z)
    assert [Counter(dist.values())[i] for i in range(6)]==[1,4,11,29,32,4]
    assert len(dist)==81 and dist[tuple(sorted(C[i] for i in slots))]==5
    print('HKS example. 729 integer coefficients per formula and partial sum verified.')
    print('Layers',sorted(Counter(dist.values()).items()),'balls 65 61, distinct invariant pairs 63 60, disjoint.')
    print('PASS. Local and ambient distances both five.')
if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=2:raise SystemExit('Use -IB five.py HKS.tgz')
    five(Path(sys.argv[1]))
