"""Read the integrated displays, supplementing printed.py, maps.py and bridge.py.

Use the actual compiled source and the output of verify.sh, never a second text.
The parser is deliberately specific to these tables. It checks data, not TeX in general.
"""
from hashlib import sha256
import json
import re
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import local_graphs as local
from crossing.verify import MOVES, NEW, OLD, source
from matrix import ARCHIVE, binary, parse, rank, tensor, walk
from moves import CHILD, RECEIVER, project


def rows(text, label):
    _, body = text.split(r'\label{' + label + '}')
    body = body.split(r'\bottomrule', 1)[0].split(r'\midrule', 1)[1]
    result = []
    for line in body.replace(r'\midrule', '').strip().splitlines():
        line = line.strip()
        if not line:
            continue
        assert line.endswith(r'\\'), (label, line)
        result.append([v.strip().replace(r'\(', '').replace(r'\)', '').replace(r'\,', '')
                       for v in line[:-2].split('&')])
    return result


def terms(value):
    assert re.fullmatch(r'\(\d+,\d+,\d+\)(?:,\(\d+,\d+,\d+\))*', value)
    return tuple(tuple(map(int, t.split(','))) for t in value[1:-1].split('),('))


def product(word, letters):
    """Interpret the three short linear factors in either printed exchange."""
    factors = re.findall(r'\([a-zA-Z+-]+\)|[a-zA-Z]', word)
    assert len(factors) == 3 and ''.join(factors) == word.removeprefix('-')
    triple = []
    for role, factor in enumerate(factors):
        entries = [0] * 9
        expr = factor.strip('()')
        assert re.fullmatch(r'[a-zA-Z](?:[-+][a-zA-Z])*', expr)
        for sign, var in re.findall(r'([-+]?)([a-zA-Z])', expr):
            for pos in letters[var]:
                entries[abs(pos) - 1] += (1 if pos > 0 else -1) * (-1 if sign == '-' else 1)
        if role == 0 and word.startswith('-'):
            entries = [-x for x in entries]
        triple.append(entries)
    return tensor([triple])


def exchange(text):
    # The letters name signed, one-based row-major entries from the text.
    forms = dict(x=[2], y=[3,6,8], z=[3,7,8], p=[4], q=[1,3,6], r=[1,9],
                 E=[1], F=[3], K=[6,-7])
    r, d = source('receiver'), source('donor')
    for (a, lhs, b, rhs), i, j in zip(rows(text, 'exchange'), OLD, NEW, strict=True):
        assert (int(a), int(b)) == (i, j), 'integer slots'
        assert product(lhs, forms) == tensor([r[i-1]]), 'removed term'
        assert product(rhs, forms) == tensor([d[j-1]]), 'inserted term'
    assert commands(text, 'donorpath', 'partition') == MOVES, 'first path'
    print('Integer exchange. Eight signed terms, all slots and the three donor commands agree.')


def commands(text, start, stop):
    part = text.split(r'\label{' + start + '}')[1].split(r'\label{' + stop + '}')[0]
    return tuple((int(i), int(j), s) for i,j,s in
                 re.findall(r'\\cmd\{(\d+)\}\{(\d+)\}\{([UVW])\}', part))


def earlier(text, archive):
    from five import PARENTS
    assert sha256(archive.read_bytes()).hexdigest() == ARCHIVE
    with tarfile.open(archive, 'r:gz') as f:
        r, d = (parse(f.extractfile(key).read()) for key in PARENTS)
    forms = dict(x=[8], y=[9], E=[8], F=[9], p=[1,2,7,8], q=[4,5], r=[6], s=[3,9])
    for (slot, lhs, rhs), i in zip(rows(text, 'five'), (14,17,20,23), strict=True):
        assert int(slot) == i
        assert product(lhs, forms) == tensor([r[i-1]]), 'earlier removed term'
        assert product(rhs, forms) == tensor([d[i-1]]), 'earlier inserted term'
    assert commands(text, 'prescribed', 'deficient') == (
        (17,20,'U'), (14,20,'W'), (14,23,'U'), (17,20,'U'), (20,23,'W')), 'five commands'
    final = walk(binary(r), commands(text,'prescribed','deficient'))[-1]
    order = [binary(d).index(final[x-1])+1 for x in (14,17,20,23)]
    assert order == [20,17,14,23] and r'from slots \(20,17,14,23\)' in text, 'earlier slot order'
    print('Earlier example. Eight signed HKS terms, commands and final slot order agree.')


def local_tables(text, work):
    data = json.loads((work/'local_graphs.json').read_bytes())
    stats = data['full']['4']
    row, = rows(text, 'ecc')
    assert list(map(int, row[1:])) == [stats['eccentricities'][str(i)] for i in range(7)], 'eccentricities'
    got = {}
    for line in rows(text, 'orbits'):
        assert len(line) == 9
        for i in range(0, 9, 3):
            key, sizes, diam = line[i:i+3]
            copies, size = map(int, ('1' + r'\times' + sizes if sizes.isdigit() else sizes).split(r'\times'))
            assert key not in got and 1 <= copies <= 3
            got[key] = [[size, int(diam)]] * copies
    assert len(got) == 18
    assert got == {k:v['size_diameter'] for k,v in data['table8'].items()}, 'rank-four census'
    moves = json.loads((work/'moves.json').read_bytes())
    exp = rows(text, 'exceptions')
    assert exp == [['15', 'Three isolated vertices', r'\Delta_3 on three terms'],
                   ['17', 'Three triangles', r'\Delta_3 on three terms'],
                   ['21', 'Two triangles', r'The graft \Delta_4'],
                   ['16', 'Two triangles', r'The projected \Delta_4']], 'disconnected rows'
    assert {key for key,_,_ in exp} == set(moves['between']) == {k for k,v in got.items() if len(v)>1}
    assert rows(text, 'core') == [line.split() for line in (
        'P aab aba baa','Q aac aca baa','R aac aba caa','S aab aca caa')], 'rank-three core'
    assert rows(text, 'slices') == [['1', r'N,\ O'], ['2', r"N+O,\ M,\ M'=M+N+O"],
                                     ['3', r'M+N,\ M+O']], 'contraction rows'
    m,n,o = (local.outer(1,1)^local.outer(2,2), local.outer(4,4), local.outer(5,6))
    assert [rank([(t >> b)&7 for b in (0,4,8)]) for t in
            (n,o,n^o,m,m^n^o,m^n,m^o)] == [1,1,2,2,2,3,3]
    parts = [set(), set()]
    for i,(split, first, second, pattern) in enumerate(rows(text, 'sixmasks')):
        assert split == ('M' if i < 3 else "M'"), 'triangle name'
        value = terms(first) + terms(second)
        assert list(map(len, (terms(first), terms(second)))) == [2,2]
        assert value == tuple(sorted(value)) and len(value) == 4
        mask, = terms(pattern)
        assert tuple((v,) for v in mask) == local.pattern(value), 'relation mask'
        parts[i//3].add(value)
    assert RECEIVER in parts[0] and CHILD in parts[1]
    assert parts[0] | parts[1] == local.expressions(local.tensor(RECEIVER)), 'six expressions'
    assert {project(v) for part in parts for v in part} == local.expressions(local.tensor(project(RECEIVER)))
    for group in parts:
        for v in group:
            assert set(local.flips(v)) == group - {v}, 'triangle edges'
            assert set(local.flips(project(v))) == {project(q) for q in group - {v}}
    rule = text.split(r'\label{delta-four}')[1].split(r'\end{aligned}')[0]
    masks = [tuple(map(int, tup)) for tup in re.findall(r'\((\d),(\d),(\d)\)', rule)]
    assert tuple(masks[:4]) == RECEIVER and tuple(sorted(masks[4:])) == CHILD, 'Delta4 identity'
    projection = text.split(r'\label{proj}')[1].split(r'\end{equation}')[0]
    assert ' '.join(projection.split()) == (r'x\mapsto u+v,\qquad y\mapsto u,\qquad z\mapsto v, '
                                            r'\qquad u,v\ \text{independent}.'), 'projection'
    print('Local displays. Ranks, core, distances, 18 rows, four exceptions, six expressions, masks and projected graph agree.')


def two_examples(text, work):
    import ast
    from math import comb
    printed = json.loads((work/'printed.json').read_bytes())
    first = json.loads((work/'crossing.json').read_bytes())
    second = (work/'second.txt').read_text().splitlines()
    align = (work/'alignment.txt').read_text().splitlines()
    assert commands(text, 'secondparts', 'overlap') == ((12,15,'W'),(3,12,'U'),(12,13,'V')), 'second path'
    degrees = list(map(int, next(s for s in second if s.startswith('First-step')).split()[-3:]))
    scores = ast.literal_eval(next(s[s.index('[['):] for s in second if s.startswith('Donor and child')))
    states = int(next(s for s in second if s.startswith('Receiver literal states')).split()[4])
    def item(child, steps, number, counts):
        return [child, ','.join(map(str, steps)), str(number), str(number*comb(23,3)),
                ', '.join(f'{min(a)}--{max(a)}' for a in counts)]
    assert rows(text, 'twocases') == [
        item('C', printed['degrees'], first['receiver_literal_component'],
             [first['donor_radius_one'], first['child_radius_one']]),
        item("C'", degrees, states, scores)], 'two examples'
    omissions = []
    for key, role in [('receiver', 'Receiver'), ('donor', 'Donor')]:
        omissions.append(['C',role,*[','.join(map(str,m)) for m in printed[key+'_omissions']]])
    for line, role in zip(align[1:3], ['Receiver','Donor'], strict=True):
        pair, = ast.literal_eval(line[line.index('['):line.index(']')+1])
        omissions.append(["C'",role,*[','.join(map(str,m)) for m in pair]])
    assert rows(text, 'omit') == omissions, 'four alignments'
    assert commands(text, 'bridge', 'closed') == ((18,14,'V'),), 'bridge command'
    print('Complete formulas. Two paths, degrees, component orders, triples, rank ranges, omissions and bridge command agree.')


def coverage(text, work):
    closure = json.loads((work/'closure.json').read_bytes())
    assert closure['status'] == 'PASS' and closure['reach']==[9408,60035,60099]
    patterns = {tuple(p['masks']):(p['count'], p['local_size'], p['farthest'], p['elsewhere'])
                for p in closure['patterns']}
    assert len(patterns) == 16
    actual = {}
    for line in rows(text,'observed'):
        assert len(line)==10
        for i in (0,5):
            key, = terms(line[i])
            assert key not in actual
            actual[key] = tuple(map(int,line[i+1:i+5]))
    assert patterns == actual, 'observed patterns'
    from math import comb
    total = comb(23, 4) * closure['reach'][-1]
    full = total - sum(v[0] for v in patterns.values())
    connected = sum(v[0] for v in patterns.values() if not v[3])
    expected = [['Full flattening',str(full),'0'],['No full flattening, connected',str(connected),'0']]
    for key,(n,_,_,other) in sorted(patterns.items()):
        if other:
            expected.append(['Pattern ('+','.join(map(str,key))+')', str(n), str(n*other)])
    expected.append(['Total',str(total),str(closure['directed'])])
    assert rows(text,'counts') == expected, 'class census'
    assert sum(int(line[2]) for line in expected[:-1])==closure['directed']==6822
    print('Coverage. Sixteen observed patterns, local sizes, distances, alternatives, four-set totals and crossings agree.')


def direct_rows(text):
    """Decode the eleven one-based file recipes in the signed-match appendix."""
    def name(cell):
        return re.fullmatch(r'\\texttt\{([0-9a-f]{8})\}',cell)[1]

    def parent(cell):
        prefix, numbered = cell.split()
        slots = tuple(map(int, numbered.split(',')))
        assert len(slots) == len(set(slots)) == 4 and all(1 <= n <= 23 for n in slots)
        return name(prefix), slots

    result = []
    for key, first, second, target in rows(text, 'directmatches'):
        result.append((name(key), *parent(first), *parent(second), name(target)))
    assert len(result)==len(set(result))==11 and len({r[0] for r in result})==8, 'direct rows'
    return result


def direct_check(text, dataset):
    """Check the direct matches without the graph, including the four equal outputs."""
    from originals import filenames, signed
    from functools import cache
    paths = filenames(dataset)
    originals = {}
    accepted = []
    by_id = {Path(p).stem.split('_')[2][:8]:p for p in paths}
    assert len(paths)==len(by_id)==21585

    @cache
    def read(label):
        data = (dataset/by_id[label]).read_bytes()
        v = signed.parse(data)
        assert signed.coefficient_map(v)==signed.GT
        originals[label] = dict(path=by_id[label], sha256=sha256(data).hexdigest())
        return v

    children = {}
    for key, receiver, remove, donor, insert, target in direct_rows(text):
        r,d = read(receiver),read(donor)
        c=list(r)
        for i,j in zip(remove,insert,strict=True):
            c[i-1]=d[j-1]
        assert signed.coefficient_map(r[i-1] for i in remove)==signed.coefficient_map(d[j-1] for j in insert)
        assert signed.coefficient_map(c)==signed.GT and signed.parts(r)!=signed.parts(c)
        assert signed.key(c).startswith(key), 'direct child identifier'
        raw = signed.encode(c)
        assert children.setdefault(key,raw)==raw==signed.encode(read(target)), 'direct signed equality'
        accepted.append(dict(child=signed.key(c), receiver=by_id[receiver], remove=remove,
                             donor=by_id[donor], insert=insert, signed_original=by_id[target]))
    assert len(set(children.values()))==len(children)==8
    print(json.dumps(dict(status='PASS', inputs=originals, recipes=accepted,
                          signed_children=len(children)), indent=2, sort_keys=True, ensure_ascii=True))


def compare_direct(text, ledger, work):
    # Join the independently evaluated exchanges to the source-derived census.
    direct = json.loads((work/'direct.json').read_bytes())
    assert direct['status'] == 'PASS' and direct['signed_children'] == 8
    fields = ('child', 'receiver', 'remove', 'donor', 'insert', 'signed_original')

    def identity(row):
        return tuple(row[k] for k in fields)

    def prefix(path):
        label = Path(path).stem.split('_')[2][:8]
        assert direct['inputs'][label]['path'] == path
        return label

    displayed = [(r['child'][:8], prefix(r['receiver']), tuple(r['remove']), prefix(r['donor']),
                  tuple(r['insert']), prefix(r['signed_original'])) for r in direct['recipes']]
    assert direct_rows(text) == displayed, 'direct ledger join'
    recorded = [identity(r) for r in ledger['recipes'] if r['signed_original'] is not None]
    assert sorted(map(identity, direct['recipes'])) == sorted(recorded), 'full direct join'
    print('All eleven direct recipes agree by full child ID, source paths, both slot lists and signed target.')


def join_recipes(text,work):
    maps = json.loads((work/'maps.json').read_bytes())
    ledger = json.loads((work/'donors.json').read_bytes())
    assert len(ledger['recipes']) == 20
    compare_direct(text, ledger, work)
    remaining = [r for r in ledger['recipes'] if r['signed_original'] is None]
    assert len(remaining) == len(maps['maps']) == 9
    assert len({r['child'] for r in ledger['recipes']}) == 17
    def identity(v):
        return v['signed_id'], maps['inputs'][v['receiver']]['path'], v['remove'], \
               maps['inputs'][v['donor']]['path'], v['insert']
    expected = sorted(identity(v) for v in maps['maps'].values())
    actual = sorted((v['child'], v['receiver'], v['remove'], v['donor'], v['insert'])
                    for v in remaining)
    assert actual == expected and len({r[0] for r in actual}) == 9, 'signed recipe join'
    print('All nine remaining recipes agree by full child ID, both original paths and both slot lists.')


def main():
    if not __debug__ or len(sys.argv) not in (4,5):
        raise SystemExit('Use -IB displays.py manuscript.tex REPLAY_OUTPUT small|full [HKS.tgz] '
                         'or -IB displays.py --direct manuscript.tex DATASET')
    if len(sys.argv)==4 and sys.argv[1]=='--direct':
        direct_check(Path(sys.argv[2]).read_text(),Path(sys.argv[3]))
        return
    article, work = map(Path, sys.argv[1:3])
    mode = sys.argv[3]
    assert mode in ('small','full') and (mode == 'full' or len(sys.argv)==4)
    text = article.read_text()
    assert text.count(r'\begin{document}')==text.count(r'\end{document}')==text.count(r'\appendix')==1
    print('Article SHA-256',sha256(article.read_bytes()).hexdigest())
    exchange(text)
    local_tables(text, work)
    if mode == 'full':
        two_examples(text, work)
        coverage(text, work)
        join_recipes(text,work)
        if len(sys.argv) == 5:
            earlier(text, Path(sys.argv[4]))
    print('PASS. Supplemental readback of the integrated article.')


if __name__=='__main__':
    main()
