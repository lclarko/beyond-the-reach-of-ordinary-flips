"""Verify the complete pinned ZT input and expand untrusted transport instructions."""
from gzip import open as gunzip
from hashlib import sha256
from pathlib import Path
import json
import struct
import sys
HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import nine_presentations as signed
from second_example import reduce

PINS = {
    'seeds': '566c6df57c5c76ec20eca0e997c148228a809f934892a834c8c401222aac356f',
    'flips': '09c0618fb026bb89a7f8ff88d168118e80e7abba2bdd53fdbeefbdf960ed7ff3',
    'across': '06a5b745d1732871044792c6db2bfd856176bd6fb3a2e66794ed7cc5dbd110d0',
}

def filenames(root):
    catalog=(root/'dataset.json').read_bytes()
    assert sha256(catalog).hexdigest()==signed.INDEX
    index=json.loads(catalog)
    names=sorted(f"schemes/{base}/{v['filename']}.json"
                 for base,v in index.items() if v['ring']=='ZT')
    assert len(index)==62029 and len(names)==len(set(names))==21585
    return names

def originals(root):
    h=sha256()
    for name in filenames(root):
        data=(root/name).read_bytes()
        h.update((sha256(data).hexdigest()+'  '+name+'\n').encode('ascii'))
        yield name,signed.parse(data)
    assert h.hexdigest()==signed.LIBRARY

def prepare(root,work):
    with (work/'sources.bin').open('xb') as f:
        for name,t in originals(root):
            assert signed.coefficient_map(t)==signed.GT, name
            b=reduce(t)
            assert len(set(b))==23 and all(min(x)>0 for x in b)
            for term in b:
                f.write(struct.pack('<3H',*term))
    print('21,585 originals, 729 integer equations each. Index and ZT file inventory match.')
    for stem,digest in PINS.items():
        h=sha256()
        with gunzip(HERE/'transport'/(stem+'.txt.gz'),'rb') as g, (work/(stem+'.txt')).open('xb') as out:
            while block:=g.read(1048576):
                h.update(block)
                out.write(block)
        assert h.hexdigest()==digest
        print(stem,digest)

if __name__=='__main__':
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit('Use -IB originals.py DATASET WORK')
    prepare(*map(Path,sys.argv[1:]))
