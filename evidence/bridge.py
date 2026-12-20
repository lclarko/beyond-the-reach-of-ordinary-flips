"""Check the paper's four-line bridge in original file order and against its transport."""
from pathlib import Path
from hashlib import sha256
import sys,re
sys.path.insert(0,str(Path(__file__).resolve().parent))
from originals import signed,filenames,reduce
from matrix import transpose,vertex,walk
from donors import unpack,undo

def check(root,article,d):
    name=filenames(root)[13374]
    assert '6a191bbb093d9bdb7165eb0daf271f134ede1bc6' in name
    buf=(root/name).read_bytes()
    assert sha256(buf).hexdigest()=='58a5c544bcbe23ab4027d124dc388b2641130a1aa632239c1f66f01d69c872da'
    def swap(t):
        a,b,c=t
        return a,b,transpose(c)
    start=tuple(map(swap,reduce(signed.parse(buf))))
    vertex(start)
    print('Original',name,sha256(buf).hexdigest())
    new=list(start)
    block=article.read_text().split(r'\label{bridge}')[1].split(r'\midrule')[1].split(r'\bottomrule')[0]
    rows=[]
    printed_middle=list(start)
    for row in block.strip().splitlines():
        fields = [x.strip() for x in row.strip().removesuffix(r'\\').split('&')]
        i = int(fields[0])
        triples = []
        for cell in fields[1:]:
            m = re.fullmatch(r'\\\(\(([0-9]+),([0-9]+),([0-9]+)\)\\\)', cell)
            assert m is not None, cell
            triples.append(tuple(map(int,m.groups())))
        (a,b,c),printed_middle[i-1],(u,v,w) = triples
        assert start[i-1]==(a,b,c)
        rows.append(i)
        new[i-1]=(u,v,w)
    assert rows==[14,18,19,20] and len(set(start)&set(new))==19
    vertex(new)
    # The same step as the local rule in order V,U,W followed by one ordinary flip.
    u,v,w=zip(*start)
    x,y,z=v[13],v[19],v[18]
    p,q,h=u[13],u[17],u[19]
    E,F,K=w[13],w[17],w[19]
    assert v[17]==x and u[18]==p^h and w[18]==F^K
    from matrix import rank
    assert all(rank(row)==3 for row in ((x,y,z),(p,q,h),(E,F,K)))
    intermediate=list(start)
    intermediate[13]=(p^q^h,x,E^F^K)
    intermediate[17]=(q^h,x,E^K)
    intermediate[19]=(h,x^y,K)
    intermediate[18]=(p^h,x^z,F^K)
    vertex(intermediate)
    assert intermediate == printed_middle, 'printed intermediate column'
    from local_graphs import pattern
    selected = (13,17,19,18)
    assert [pattern(tuple(t[i] for i in selected)) for t in (start,intermediate,new)] == [
        ((3,),(13,),(14,)), ((3,),(15,),(15,)), ((3,),(13,),(14,))]
    assert ((x,y,z),(p,q,h),(E,F,K))==((4,511,487),(65,257,327),(450,260,194))
    assert walk(tuple(intermediate),[(18,14,'V')])[-1]==tuple(new)
    v,*g=map(int,(d/'seeds.txt').read_text().splitlines()[13374].split())
    assert [v,*g]==[5000,1,1,403,107,345]
    vs=(d/'vertices.bin').read_bytes()
    for i,expected in ((5000,start),(5002,new)):
        rep=unpack(vs[138*i:138*(i+1)])
        back=[swap(undo(t,g,True)) for t in rep]
        assert set(back)==set(expected)
        if i==5000:
            assert [back.index(start[j-1]) for j in [14,18,20,19]]==[11,12,8,19]
    assert (d/'across.txt').read_text().splitlines()[253]=='253 5000 5002 0 0 273 273 273'
    assert '5000 8 11 12 19 3 13 14' in (d/'exceptions.txt').read_text().splitlines()
    print('All three printed columns. Block 14,18,20,19 in roles V,U,W. Patterns 3/13/14, 3/15/15, 3/13/14.')
    print('Printed masks, 729 binary equations, slot alignment and crossing 253 from 5000 to 5002. PASS.')
if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=4:raise SystemExit('Use -IB bridge.py DATASET manuscript.tex WORK')
    check(*map(Path,sys.argv[1:]))
