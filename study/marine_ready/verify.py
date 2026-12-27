"""Pure topology/identifier audit of the 91 Chen tips. No traits or reconstruction."""
import argparse
import csv
import gzip
import hashlib
import io
import json
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ASTRAL = '9615ba8f719de57f08604e4a92bfc4cb717ff50ec9b7153d51d39d681b50d1bb'
OUT = {'acoramer', 'atri291', 'austscan', 'nympcolor'}
DIGEST = '4cf618a1b9ee18edf6e9e0207eb545aae5fa25b252021e772b782cc342c0f54e'


def check(ok, where):
    if not ok:
        raise ValueError(where)


def rows(path):
    with (gzip.open if path.suffix == '.gz' else open)(path, 'rt', encoding='utf-8') as f:
        yield from csv.DictReader(f, delimiter='\t')


def sha(b):
    return hashlib.sha256(b).hexdigest()


def parse(raw):
    """Read only a binary, unquoted, simple Newick like the two pinned inputs."""
    text = raw.decode('ascii').strip()
    pos = 0
    groups = set()
    number = re.compile(r'(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?')

    def take(symbol):
        nonlocal pos
        check(text[pos] == symbol, 'Newick token')
        pos += 1

    def walk():
        nonlocal pos
        if text[pos] == '(':
            take('(')
            left = walk()
            take(',')
            right = walk()
            take(')')
            check(left.isdisjoint(right), 'duplicate sample')
            below = left | right
            groups.add(below)
            support = number.match(text, pos)
            if support:
                pos = support.end()
        else:
            m = re.compile(r'[A-Za-z][A-Za-z0-9_-]*').match(text, pos)
            check(m, 'sample token')
            pos = m.end()
            below = frozenset([m[0]])
        if text[pos] == ':':
            take(':')
            length = number.match(text, pos)
            check(length, 'length')
            pos = length.end()
        return below

    all_tips = walk()
    check(text[pos:] == ';' and len(groups) == len(all_tips)-1, 'Newick coverage')
    return all_tips, groups


def canonical(groups):
    """Write only rooted containment and terminal record IDs, with canonical child order."""
    def branch(block):
        if len(block) == 1:
            return next(iter(block))
        left = max((g for g in groups if g < block), key=len, default=None)
        if not left:
            check(len(block) == 2, 'missing cluster')
            left = frozenset([min(block)])
        right = block - left
        check(len(right) == 1 or right in groups, 'not a binary hierarchy')
        return '(' + ','.join(branch(g) for g in sorted((left, right), key=min)) + ')'

    data = (branch(max(groups, key=len)) + ';\n').encode()
    check(parse(data)[1] == groups, 'roundtrip')
    return data


def archive(raw, code):
    check(sha(raw) == ASTRAL, 'Figshare v9 species tree digest')
    all_tips, edges = parse(raw)
    check(all_tips == code.keys() | OUT and len(all_tips) == 95, 'original sample codes')
    # An arbitrary writing root can reverse an edge. The four outgroups orient it.
    groups = set()
    for side in edges:
        other = all_tips - side
        if side & OUT and other & OUT:
            continue
        inside = side if not side & OUT else other
        if len(inside) >= 2:
            groups.add(frozenset(code[x] for x in inside))
    check(len(groups) == 90 and frozenset(code.values()) in groups, 'ingroup')
    return canonical(groups)


def workbook(path, records, locations):
    """Check only identifiers from S1 column D. Never produce a trait table."""
    data = path.read_bytes()
    with ZipFile(io.BytesIO(data)) as book:
        key = 'Supplementary Tables S1-8.xlsx'
        if key in book.namelist():
            data = book.read(key)
    check(sha(data) == 'f82f3957f4f7752407f663fad65870dc386cbe56ed30a3e2ef11a68e55cc6772', 'S1 digest')
    with ZipFile(io.BytesIO(data)) as book:
        strings = ET.fromstring(book.read('xl/sharedStrings.xml'))
        table = ET.fromstring(book.read('xl/worksheets/sheet1.xml'))
    codes = defaultdict(list)
    for cell in table.iterfind('.//{*}c'):
        if cell.get('t') == 's' and re.fullmatch('D[0-9]+', cell.get('r')):
            label = ''.join(strings[int(cell.findtext('{*}v'))].itertext()).strip()
            codes['c22-' + label].append(cell.get('r')[1:])
    loc = {r['record']:r['row'] for r in rows(locations)} if locations else {}
    for r in records:
        row, = codes[r['sample']]
        if locations:
            check(loc[r['record']] == row, r['sample'])


def hierarchy(nodes, samples):
    """nodes contains (node ID, parent ID or empty, terminal label or empty)."""
    links = defaultdict(list)
    labels = {}
    for k, parent, sample in nodes:
        check(k and k not in labels, 'node ID')
        links[parent].append(k)
        labels[k] = sample
    root, = links['']
    groups, visited = set(), set()

    def visit(k):
        check(k not in visited, 'repeated node')
        visited.add(k)
        if labels[k]:
            check(not links[k], 'label on internal node')
            return frozenset([samples[labels[k]]])
        kids = [visit(i) for i in links[k]]
        block = frozenset().union(*kids)
        check(len(kids) >= 2 and len(block) == sum(map(len, kids)), 'invalid children')
        groups.add(block)
        return block

    tips = visit(root)
    check(visited == labels.keys() and tips == set(samples.values()), 'tree coverage')
    return groups


def site(root, sample):
    with gzip.open(root/'site/data/chen.json.gz', 'rt', encoding='utf-8') as f:
        data = json.load(f)['rows']
    check(len(data) == 181 and all(-1 <= r[0] < i for i, r in enumerate(data)), 'site parents')
    return hierarchy(((r[1], '' if r[0] < 0 else data[r[0]][1], r[2]) for r in data), sample)


def registered_views(root, target):
    """Induce each public view on the 91 records, merging identical projected groups."""
    views = defaultdict(set)
    with gzip.open(root/'study/registry/inputs/clades.tsv.gz', 'rt', encoding='utf-8') as f:
        check(next(f).strip() == 'id\tviews\trecords', 'registered groups')
        for line in f:
            _, names, ids = line.strip().split('\t')
            projected = target.intersection('tbm%06d' % int(x) for x in ids.split(','))
            for name in names.split(','):
                if len(projected) > 1:
                    views[name].add(frozenset(projected))
    check(len(views) == 18, 'view count')
    return {name: groups | {target} for name, groups in views.items()}


def historic(root, records):
    original = ((r['id'], r['parent'], r['sample']) for r in rows(root/'data/genetic/chen.tsv.gz'))
    yield 'transcription', hierarchy(original, {r['sample']:r['record'] for r in records})
    for policy, folder in [('previous', 'marine/g10'), ('expanded', 'registrations/marine')]:
        units = {r[policy]:r['record'] for r in records}
        check(len(units) == 91, 'Chen unit collision')
        paths = sorted((root/'data'/folder).glob('*/profile.tsv'))
        check(len(paths) == 9, 'historic profile count')
        for path in paths:
            block = ((r['id'], r['parent'], r['unit']) for r in rows(path)
                     if r['study'] in ('chen', 'gen.chen'))
            yield policy + '/' + path.parent.name, hierarchy(block, units)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root', type=Path, default=Path.cwd())
    ap.add_argument('--source', type=Path, help='standalone MO_1005genes_astral_speciestree')
    ap.add_argument('--chen', type=Path, help='original supplement ZIP or S1-8 workbook')
    ap.add_argument('--locators', type=Path, help='optional public marine locators.tsv')
    ap.add_argument('--emit', type=Path, help='new file from --source')
    ap.add_argument('--local', action='store_true', help='compare historical source profiles')
    args = ap.parse_args()
    records = [r for r in rows(args.root/'study/registry/inputs/records.tsv.gz') if r['study']=='chen']
    sample = {r['sample']:r['record'] for r in records}
    tips = frozenset(sample.values())
    check(len(records) == len(sample) == len(tips) == 91, 'unique Chen records')
    check(all(s.startswith('c22-') for s in sample), 'sample codes')
    check([r['record'] for r in records if r['previous'] != r['expanded']] == ['tbm014191'],
          'unit revision')
    if args.chen:
        workbook(args.chen, records, args.locators)
        print('OK S1 column D, 91 unique matches')
    elif args.locators:
        ap.error('--locators requires --chen')
    if args.source:
        expected = archive(args.source.read_bytes(), {s[4:]:k for s,k in sample.items()})
        if args.emit:
            with args.emit.open('xb') as f:
                f.write(expected)
        else:
            check(expected == (HERE/'chen91.nwk').read_bytes(), 'original vs public')
        print('OK Figshare v9, 95 tips to 91')
    elif args.emit:
        ap.error('--emit requires --source')
    raw = (args.emit or HERE/'chen91.nwk').read_bytes()
    check(sha(raw) == DIGEST, 'reference digest')
    leaves, reference = parse(raw)
    check(leaves == tips and canonical(reference) == raw, 'sample IDs and child order')
    check(site(args.root, sample) == reference, 'public Chen tree mismatch')
    print('OK 91 tips, 90 internal groups including crown')
    print('projection\tinternal\tshared\tabsent\tother')
    def report(name, groups):
        print(name, len(groups), len(groups & reference), len(reference - groups),
              len(groups - reference), sep='\t')
    for name, groups in sorted(registered_views(args.root, tips).items()):
        report(name, groups)
        check(groups < reference, name)
    if args.local:
        profiles = dict(historic(args.root, records))
        for name, groups in profiles.items():
            report(name, groups)
            if name == 'transcription' or name.endswith('/chen'):
                check(groups == reference, name)
            else:
                check(len(groups & reference) == 82 and len(groups) == (82 if name.endswith('_exact') else 90), name)
        check(len(set.intersection(*profiles.values())) == 79, 'common profile clusters')
        check(len({frozenset(g) for g in profiles.values()}) == 5, 'profile diversity')


if __name__ == '__main__':
    main()
