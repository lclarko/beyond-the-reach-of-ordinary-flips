"""Binary trace symmetries. The public interface takes ordinary U,V,W masks."""
from functools import cache
from matrix import check,inverse,mul,transpose

@cache
def product(a,b):
    return mul(a,b)

def image(t,action):
    """Apply a left cycle j times, then optional transposed swap of V and Z, then bases."""
    j,f,p,q,s=action
    check(j in range(3) and f in (0,1),'role permutation')
    check(all(0<x<512 and inverse(x) for x in (p,q,s)),'vertex map')
    t=(t[0],t[1],transpose(t[2]))
    a,b,c=t[j:]+t[:j]
    if f:
        a,b,c=transpose(a),transpose(c),transpose(b)
    return (product(product(p,a),inverse(q)),product(product(q,b),inverse(s)),
            transpose(product(product(s,c),inverse(p))))
