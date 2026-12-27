"""Offline local checks of Kew 4.0 sample 82. No sequence or alignment inputs."""
import argparse
import csv
import gzip
import io
import json
import os
import re
from collections import defaultdict
from hashlib import sha256
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
DOC = ROOT / "docs/research"
ORDER = set(range(31, 332))
FAMILY = set(range(68, 89))
SHIFT = set(range(334, 4281)) - {472, 2363}


def check(x, why):
    if not x:
        raise ValueError(why)


def graph(text):
    check(not re.search('[^0-9(),;x\\s]', text), 'unexpected annotation')
    adj = defaultdict(list)
    stack = []
    internal = 0
    for token in re.findall(r'\d+|[()]', text):
        if token == ')':
            stack.pop()
            continue
        if token == '(':
            internal -= 1
            v = internal
        else:
            v = int(token)
            check(v not in adj, 'duplicate leaf')
        if stack:
            adj[stack[-1]].append(v)
            adj[v].append(stack[-1])
        if token == '(':
            stack.append(v)
    check(not stack, 'parentheses')
    if len(adj[-1]) == 2:
        a, b = adj.pop(-1)
        adj[a].remove(-1)
        adj[b].remove(-1)
        adj[a].append(b)
        adj[b].append(a)
    return adj


def branch(adj, node, prev):
    queue = [(node, prev, 2)]
    tips = []
    nearest = []
    dmin = None
    for v, p, d in queue:
        if v > 0:
            tips.append(v)
            if dmin is None:
                dmin = d
            if d == dmin:
                nearest.append(v)
        else:
            queue.extend((w, v, d+1) for w in adj[v] if w != p)
    return sorted(tips), dmin, sorted(nearest)


def local(adj, x=82):
    j, = adj[x]
    return sorted([branch(adj, v, j) for v in adj[j] if v != x], key=lambda x: (len(x[0]), x[0]))


def csv_ids(x):
    return ','.join(map(str, sorted(x)))


def profile(line, i, names):
    locus, tree = line.decode().strip().split('\t')
    adj = graph(tree)
    seen = {v for v in adj if v > 0}
    branches = local(adj)
    nearest = min(d for _, d, _ in branches)
    tied = sorted(v for _, d, tips in branches if d == nearest for v in tips)
    small = branches[0][0]
    control = local(adj, 81)[0][0]
    check(len(branches)==2 and len(branches[0][0]) < len(branches[1][0]), 'ambiguous adjacent sizes')
    row = dict(locus=locus, half=i%2, tips=len(seen), order_n=len(seen & ORDER),
               family_n=len(seen & FAMILY), x81=int(81 in seen),
               arm_sizes=','.join(str(len(s)) for s, _, _ in branches),
               arm_min=min(small), arm_max=max(small),
               arm_members=csv_ids(small) if len(small) <= 20 else '',
               arm_family=len(FAMILY.intersection(small)), arm_order=len(ORDER.intersection(small)),
               arm_shift=len(SHIFT.intersection(small)), shift_n=len(SHIFT & seen),
               control_size=len(control), control_family=len(FAMILY.intersection(control)),
               distance=nearest, tied=csv_ids(tied),
               nearest_names='|'.join(names[v] for v in tied))
    return row


def verify_fits(fits, raw, lines):
    for k, step in [('full', 1), ('half0', 4), ('half1', 2)]:
        d = fits / k / f'step{step}'
        info = json.loads((d/'summary.json').read_text())
        if k == 'full':
            blob = raw
        else:
            stream = io.BytesIO()
            with gzip.GzipFile(fileobj=stream, mode='wb', filename='', mtime=0) as f:
                f.write(b'locus\ttree\n')
                f.writelines(lines[int(k[-1])::2])
            blob = stream.getvalue()
        check(sha256(blob).hexdigest() == info['genes_sha256'], 'panel digest')
        files = sorted(d.glob('*.nwk'))
        check(len(files) == int(info['ties']), 'tree count')
        for path in files:
            adj = graph(path.read_text())
            check({v for v in adj if v > 0} == set(range(1, 20486)), 'fit leaf set')
            branches = local(adj)
            small, large = [set(tips) for tips, _, _ in branches]
            if k == 'half1':
                check(small == SHIFT, 'half1 arm')
                check(ORDER - {82} <= large, 'other members')
            else:
                check(small == {81}, 'expected 81')
            # Orient edges away from tip 20476 solely to test these particular sets.
            parent = {20476: None}
            queue = [20476]
            for v in queue:
                for w in adj[v]:
                    if w != parent[v]:
                        parent[w] = v
                        queue.append(w)
            group = ORDER if k != 'half1' else ORDER - {82}
            total, hits = defaultdict(int), defaultdict(int)
            exact = False
            for v in reversed(queue[1:]):
                total[v] += int(v > 0)
                hits[v] += int(v in group)
                exact |= total[v] == hits[v] == len(group)
                total[parent[v]] += total[v]
                hits[parent[v]] += hits[v]
            check(exact, 'lost split')
            if k == 'half1':
                check(20476 in large and len(small) > 1, '82 cannot complete order')
            print(k, path.name, len(small), min(small), max(small), 'set', len(group))


def main():
    os.nice(max(0, 19-os.nice(0)))
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fits', type=Path, default=ROOT/'.work/robust/crown')
    p.add_argument('--kew', type=Path, default=ROOT/'.work/pristine/kew')
    p.add_argument('--write', action='store_true')
    args = p.parse_args()
    files = json.loads((DATA/'kew4/manifest.json').read_text())['source_files']
    src = []
    for desc in files[:4]:
        raw = (args.kew / desc['url'].split('/')[-1]).read_bytes()
        check(sha256(raw).hexdigest() == desc['sha256'], 'Kew source drift')
        src.append(raw.decode())
    with gzip.open(DATA/'kew4/kew4_samples.tsv.gz', 'rt') as f:
        samples = {int(r['sample'][4:]):r for r in csv.DictReader(f, delimiter='\t')}
    check({i for i,r in samples.items() if r['order']=='Alismatales'} == ORDER, 'order IDs')
    check({i for i,r in samples.items() if r['family']=='Alismataceae'} == FAMILY, 'family IDs')
    check('ERR16921749_ERR16921750' in src[0].splitlines()[6506] and
          'K003193071' in src[1].splitlines()[6506], 'manifest row')
    pair = '(' + samples[81]['label'] + ',' + samples[82]['label'] + ')'
    check(pair + '0.97' in src[2], 'reference pair')
    print(src[3].split(pair)[1].split(']')[0])
    names = {i:r['scientific_name'] for i,r in samples.items()}
    with (DATA/'loci/outgroups.tsv').open() as f:
        names.update({int(r['tip']):r['label'] for r in csv.DictReader(f, delimiter='\t')})
    raw = (DATA/'loci/topologies.tsv.gz').read_bytes()
    lines = gzip.decompress(raw).splitlines(keepends=True)[1:]
    cov = {x:set() for x in FAMILY}
    rows = []
    for i,line in enumerate(lines):
        for v in set(re.findall(rb'\b(?:6[89]|7\d|8[0-8])\b',line.split(b'\t')[1])):
            cov[int(v)].add(i)
        if i in cov[82]:
            rows.append(profile(line, i, names))
    print('coverage', [(x,len(cov[x]),len(cov[x]&cov[82])) for x in sorted(cov)])
    verify_fits(args.fits, raw, lines)
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    path = DOC/'110-echinodorus.tsv'
    blob = stream.getvalue().encode()
    if args.write:
        with path.open('wb') as f:
            f.write(blob)
    else:
        check(path.read_bytes() == blob, 'table drift')
    print(len(rows), sha256(blob).hexdigest())


if __name__ == '__main__':
    main()
