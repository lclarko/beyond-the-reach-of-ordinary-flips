"""Check the extra-move theorem. The graph vertices are literal expressions.
Full-rank flattenings are covered by local_graphs.py. Here we need only
the small exceptional rows, recomputed on the same elementary coordinates.
"""
from itertools import combinations,product
import json
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from local_graphs import (add,BH,describe,distances,expressions,flips,
                          intrinsic,pattern,require,tensor)

RECEIVER=((1,1,1),(1,2,2),(2,4,4),(4,5,6))
CHILD=((1,6,5),(1,7,7),(3,4,4),(5,5,6))
DIAGONAL=((1,1,1),(2,2,2),(3,3,3))

def components(vertices):
    unseen=set(vertices)
    groups=[]
    while unseen:
        part=set(distances(min(unseen),flips))
        require(part<=unseen,"invalid component")
        groups.append(part)
        unseen-=part
    return groups

def cyclic(source,target):
    # Choose an order on the three terms, then rotate the two other roles
    # oppositely. Each input has three different vectors in each binary plane.
    require(pattern(source)==((7,),(7,),(7,)),"not the diagonal type")
    return any(tuple(sorted((source[i][0],source[(i+j)%3][1],source[(i-j)%3][2])
                            for i in range(3)))==target for j in (1,2))

def short_moves():
    families,counts=intrinsic(3)
    require(counts['families']==2 and counts['disconnected']==1,"rank three")
    verts=expressions(tensor(DIAGONAL),3)
    require(len(verts)==3 and len(components(verts))==3 and
            all(cyclic(a,b) for a,b in combinations(sorted(verts),2)),"cycle")
    results={}
    for row,indices in BH.items():
        target=sum(1<<i for i in indices)
        full=expressions(target)
        comps=components(full)
        if len(comps)==1:
            continue
        between=[]
        for A,B in combinations(comps,2):
            pairs=[(a,b)for a,b in product(A,B) if set(a)&set(b)]
            between.append(len(pairs))
            for a,b in pairs:
                shared=set(a)&set(b)
                require(len(shared)==1,"not a triple")
                x,y=tuple(sorted(set(a)-shared)),tuple(sorted(set(b)-shared))
                require(tensor(x)==tensor(y) and cyclic(x,y),"triple not a cycle")
        results[row]=between
    require(results=={15:[1,1,1],16:[0],17:[1,1,1],21:[0]},"smaller moves")
    return results

def project(state):
    # In local coordinates, send (x,y,z) to (u+v,u,v).
    return tuple(sorted((add((3,1,2),x),b,c) for x,b,c in state))

def verify_four():
    t=tensor(RECEIVER)
    full=expressions(t)
    tp=tensor(project(RECEIVER))
    smaller=expressions(tp)
    require(CHILD in full and RECEIVER in full and CHILD not in distances(RECEIVER,flips),
            "printed identity")
    require(describe(t)==describe(sum(1<<i for i in BH[21])) and
            describe(tp)==describe(sum(1<<i for i in BH[16])),"reference labels")
    require(len(full)==len(smaller)==6 and {project(s)for s in full}==smaller,"bijection")
    for state in full:
        require({project(q)for q in flips(state)}==set(flips(project(state))),"projected edges")
    for a,b in combinations(full,2):
        require(len(set(a)&set(b))==len(set(project(a))&set(project(b))),"overlap changed")
    require(project(CHILD) not in distances(project(RECEIVER),flips),"projected step")
    return dict(receiver=RECEIVER,inserted=CHILD,projected_receiver=project(RECEIVER),
                projected_inserted=project(CHILD))

if __name__=='__main__':
    print(json.dumps(dict(between=short_moves(),four=verify_four(),status="PASS"),
                     indent=2,sort_keys=True))
