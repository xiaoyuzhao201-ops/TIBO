"""Independent G29 replay for a fixed rooted tree, preserving each vertex and every tie."""
import argparse
import csv
import gzip
import hashlib
import importlib.util
import itertools
import json
from collections import defaultdict
from pathlib import Path

FIELDS = ('marine', 'marine_broad', 'submerged', 'author_form')
FORMS = ('Terrestrial', 'Emergent', 'Submersed', 'Marine')
SCOPES = ('all', 'screened', 'direct', 'direct_screened')
ROOTS = ('0', '1', 'free')
SUBJECTS = ('tbm014958', 'tbm009509', 'tbm014968')
COLUMNS = {
    'exact': ('view', 'field', 'scope', 'root', 'cost', 'score', 'optima'),
    'masked': ('view', 'unit', 'score', 'optima'),
    'paths': ('view', 'record', 'child', 'pairs'),
}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def read(path):
    with (gzip.open if path.suffix == '.gz' else open)(path, 'rt', encoding='utf-8', newline='') as src:
        yield from csv.DictReader(src, delimiter='\t')


def load_input(root, chen):
    path = root/'study/marine_inputs/inputs.py'
    spec = importlib.util.spec_from_file_location('g29_sources', path)
    src = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(src)
    data = src.load(root, chen)
    records = {v['record']:v for v in data}
    require(len(data) == len(records) == 576, 'record coverage')
    return records


class Tree:
    def __init__(self, rows):
        self.nodes = {r['id']:r for r in rows}
        require(len(self.nodes) == len(rows) and '' not in self.nodes, 'node IDs')
        self.children = {v: [] for v in self.nodes}
        self.root, = [r['id'] for r in rows if not r['parent']]
        for v, r in self.nodes.items():
            if v != self.root:
                self.children[r['parent']].append(v)
        self.order = [self.root]
        for v in self.order:
            self.order.extend(self.children[v])
        require(len(self.order) == len(self.nodes), 'tree connectivity')
        self.leaves = [v for v in self.order if not self.children[v]]
        require(len({self.nodes[v]['unit'] for v in self.leaves}) == len(self.leaves), 'duplicate unit')
        self.subject = {}
        for v, r in self.nodes.items():
            if self.children[v]:
                require(not any(r[k] for k in ('unit','records','coding')), 'internal labels')
                continue
            require(r['unit'] and r['records'], 'unlabelled leaf')
            for key in r['records'].split(','):
                if key in SUBJECTS:
                    require(key not in self.subject, 'repeated focal record')
                    self.subject[key] = v


def observe(tree, records, field, scope):
    """Only listed coding records vote. Exclusions are applied before merging."""
    obs = {}
    for v in tree.leaves:
        labels = set()
        for member in filter(None, tree.nodes[v]['coding'].split(',')):
            r = records[member]
            if scope in ('direct','direct_screened') and r['material_direct'] != '1':
                continue
            if scope in ('screened','direct_screened') and r['issue']:
                continue
            x = r[field]
            if field == 'author_form':
                if x in FORMS:
                    labels.add(FORMS.index(x))
            elif x != '':
                require(x in ('0','1'), 'non-binary label')
                labels.add(int(x))
        if len(labels) == 1:
            obs[v] = labels.pop()
    return obs


# Each term is (minimum cost, {packed vector: number of optimal assignments}).
# None is impossible. Products combine disjoint variable sets by convolution.
ONE = (0, {0: 1})


def best(items):
    candidates = [v for v in items if v is not None]
    if not candidates:
        return None
    floor = min(v[0] for v in candidates)
    coeffs = defaultdict(int)
    for cost, terms in candidates:
        if cost == floor:
            for key, count in terms.items():
                coeffs[key] += count
    return floor, dict(coeffs)


def times(a, b):
    if a is None or b is None:
        return None
    if a == ONE:
        return b
    if b == ONE:
        return a
    coeffs = defaultdict(int)
    for i, x in a[1].items():
        for j, y in b[1].items():
            coeffs[i+j] += x*y
    return a[0]+b[0], dict(coeffs)


class Solver:
    def __init__(self, tree, labels, cost):
        self.tree = tree
        self.base = max(2, len(tree.order))  # every count is at most the edge count
        self.size = 2 if ':' in cost else 4
        self.states = range(self.size)
        self.edge = {}
        for a, b in itertools.product(self.states, repeat=2):
            if self.size == 2:
                amount = 0 if a == b else int(cost.split(':')[a])
                power = 0 if a == b else self.base**a
            else:
                require(cost in ('ordered','equal'), cost)
                amount = abs(a-b) if cost == 'ordered' else int(a != b)
                power = self.base**a if (a == 3) != (b == 3) else 0
            self.edge[a,b] = amount, {power:1}
        self.down = {}
        self.message = {}
        for v in reversed(tree.order):
            for a in self.states:
                p = ONE if v not in labels or labels[v] == a else None
                for w in tree.children[v]:
                    p = times(p, self.message[w,a])
                self.down[v,a] = p
            for a in self.states:
                self.message[v,a] = best(times(self.edge[a,b], self.down[v,b]) for b in self.states)

    def unpack(self, key):
        parts = []
        for _ in self.states:
            key, x = divmod(key, self.base)
            parts.append(x)
        require(key == 0, 'vector overflow')
        return tuple(parts)

    def result(self, root):
        roots = self.states if root == 'free' else [int(root)]
        floor = min(self.down[self.tree.root,a][0] for a in roots if self.down[self.tree.root,a] is not None)
        vectors = {(a,) + self.unpack(k) for a in roots
                   if self.down[self.tree.root,a] is not None and self.down[self.tree.root,a][0] == floor
                   for k in self.down[self.tree.root,a][1]}
        return floor, vectors

    def margins(self):
        """Outside messages for the root-0 baseline. No observations on internal vertices."""
        tree = self.tree
        original = self.down[tree.root,0]
        outside = {(tree.root,a): ONE if a == 0 else None for a in self.states}
        pairs = {}
        for v in tree.order:
            children = tree.children[v]
            # Compute all leave-one-child products without division by a polynomial.
            before = {}
            for a in self.states:
                acc = outside[v,a]
                for w in children:
                    before[w,a] = acc
                    acc = times(acc, self.message[w,a])
                tail = ONE
                for w in reversed(children):
                    before[w,a] = times(before[w,a], tail)
                    tail = times(tail, self.message[w,a])
            for w in children:
                joint = {}
                for b in self.states:
                    line = {a: times(before[w,a], self.edge[a,b]) for a in self.states}
                    outside[w,b] = best(line.values())
                    for a in self.states:
                        joint[a,b] = times(line[a], self.down[w,b])
                # The disjoint endpoint cases must partition all optimal assignments
                # with the same cost, transition vectors and exact multiplicities.
                require(best(joint.values()) == original, 'edge partition ' + str(w))
                pairs[w] = sorted(k for k,val in joint.items() if val is not None and val[0] == original[0])
        masked = {}
        for v in tree.leaves:
            # At a leaf the missing local factor becomes one for every child state.
            score, terms = best(outside[v,a] for a in self.states)
            masked[v] = score, {(0,) + self.unpack(k) for k in terms}
        return masked, pairs


def pack(result):
    cost, vectors = result
    return str(cost), '|'.join(','.join(map(str, x)) for x in sorted(vectors))


def mincut(tree, fixed):
    """Unit capacities. All 0 vertices are sources and all 1 vertices sinks."""
    adjacent = {v:list(kids) for v,kids in tree.children.items()}
    for v in tree.order[1:]:
        adjacent[v].append(tree.nodes[v]['parent'])
    # Unlisted directed edges have residual capacity one.
    capacity = {}
    flow = 0
    while True:
        queue = [v for v,state in fixed.items() if state == 0]
        previous = dict.fromkeys(queue)
        for v in queue:
            if fixed.get(v) == 1:
                break
            for u in adjacent[v]:
                if u not in previous and capacity.get((v,u), 1):
                    previous[u] = v
                    queue.append(u)
        else:
            boundary = sum(w not in previous for x in previous for w in adjacent[x])
            require(flow == boundary, 'cut certificate')
            return flow
        while previous[v] is not None:
            u = previous[v]
            capacity[u,v] = capacity.get((u,v), 1) - 1
            capacity[v,u] = capacity.get((v,u), 1) + 1
            v = u
        flow += 1


def check_cuts(tree, labels, score, masks, pairs):
    fixed = dict(labels)
    fixed[tree.root] = 0
    require(mincut(tree, fixed) == score, 'primary cost')
    for leaf in labels:
        trial = fixed.copy()
        del trial[leaf]
        require(mincut(tree, trial) == masks[leaf][0], 'masked cost ' + leaf)
    seen = set()
    for v in tree.subject.values():
        while v != tree.root and v not in seen:
            seen.add(v)
            parent = tree.nodes[v]['parent']
            for a, b in itertools.product((0,1), repeat=2):
                possible = False
                if fixed.get(parent,a) == a and fixed.get(v,b) == b:
                    pinned = dict(fixed)
                    pinned[parent], pinned[v] = a, b
                    possible = mincut(tree, pinned) == score
                require(possible == ((a,b) in pairs[v]), 'forced endpoints ' + v)
            v = parent


def analyze(name, tree, records, cuts=False):
    for field, scope in itertools.product(FIELDS, SCOPES):
        labels = observe(tree, records, field, scope)
        costs = ('equal','ordered') if field == 'author_form' else ('1:1','2:1','1:2')
        for cost in costs:
            solver = Solver(tree, labels, cost)
            for root in ROOTS:
                yield 'exact', (name, field, scope, root, cost, *pack(solver.result(root)))
            if (field,scope,cost) == ('marine','all','1:1'):
                masks, pairs = solver.margins()
                if cuts:
                    check_cuts(tree, labels, solver.result('0')[0], masks, pairs)
                for v in labels:
                    yield 'masked', (name, tree.nodes[v]['unit'], *pack(masks[v]))
                for record, tip in sorted(tree.subject.items()):
                    path = []
                    v = tip
                    while v != tree.root:
                        path.append(v)
                        v = tree.nodes[v]['parent']
                    for w in reversed(path):
                        text = ','.join(str(a)+str(b) for a,b in pairs[w])
                        yield 'paths', (name, record, w, text)


def check_panel(tree, info, records):
    """Regroup original records without consulting trait values or using node labels as names."""
    policy = info['policy']
    joint = policy in ('previous','expanded','g27')
    linked = info['linked'] == '1'
    by_unit, revised = defaultdict(list), defaultdict(list)
    for key, item in records.items():
        if joint:
            by_unit[item[policy]].append(key)
        elif item['study'] == policy:
            by_unit[key].append(key)
        revised[item['g27']].append(key)
    require(len(by_unit) == len(tree.leaves) == int(info['units']), 'panel units')
    material, used = [], []
    for v in tree.leaves:
        node = tree.nodes[v]
        unit = node['unit']
        members = by_unit[unit]
        require(members and sorted(node['records'].split(',')) == sorted(members), 'records ' + v)
        source = revised[records[unit]['g27']] if linked else members
        require(sorted(node['coding'].split(',')) == sorted(source), 'coding ' + v)
        material.extend(members)
        used.extend(source)
    require(len(material) == len(set(material)) == int(info['records']), 'record totals')
    require(len(used) == len(set(used)) == int(info['coding']), 'coding totals')
    key = hashlib.sha256('\0'.join(sorted(material)).encode()).hexdigest()[:20]
    require('tbg'+key == info['material'], 'material group')


def generate(path, records, cuts=False):
    panels = {r['view']:r for r in read(path.with_name('views.tsv'))}
    groups = defaultdict(list)
    for item in read(path):
        groups[item['view']].append(item)
    require(len(groups) == 39 and groups.keys() == panels.keys(), 'tree view count')
    tables = {k:[] for k in COLUMNS}
    for name, rows in groups.items():
        tree = Tree(rows)
        check_panel(tree, panels[name], records)
        for key, row in analyze(name, tree, records, cuts):
            tables[key].append(row)
    require(len(tables['exact']) == 39*(12*3*3+4*2*3), 'parameter coverage')
    return tables


def validate(folder, tables):
    for key, expected in tables.items():
        path = folder/(key+'.tsv')
        items = read(path)
        cols = COLUMNS[key]
        actual = [tuple(row[col] for col in cols) for row in items]
        if sorted(actual) != sorted(expected):
            only_here = sorted(set(expected)-set(actual))
            only_there = sorted(set(actual)-set(expected))
            raise ValueError((key, 'expected',len(expected),only_here[:2],
                              'supplied',len(actual),only_there[:2]))
        print('matched', key, len(expected))


def save(folder, tables):
    folder.mkdir(parents=True, exist_ok=False)
    for key, data in tables.items():
        with (folder/(key+'.tsv')).open('w', encoding='utf-8', newline='') as f:
            out = csv.writer(f, delimiter='\t', lineterminator='\n')
            out.writerow(COLUMNS[key])
            out.writerows(data)


def summary(tables):
    fingerprints = {}
    for key, data in tables.items():
        lines = sorted('\t'.join(row)+'\n' for row in data)
        header = '\t'.join(COLUMNS[key])+'\n'
        digest = hashlib.sha256((header+''.join(lines)).encode()).hexdigest()
        fingerprints[key] = dict(rows=len(lines), sha256=digest)
    baseline = {view:(score, vectors) for view, field, scope, root, cost, score, vectors in tables['exact']
                if (field, scope, root, cost) == ('marine','all','0','1:1')}
    changed = sum(baseline[view] != (score, vectors) for view, _, score, vectors in tables['masked'])
    delta = sum(baseline[view][0] != score for view, _, score, _ in tables['masked'])
    return dict(tables=fingerprints, views=len(baseline), masks_changed=changed, masks_cost_changed=delta,
                masks_vectors_only=changed-delta,
                record_paths=len({(v,r) for v,r,_,_ in tables['paths']}),
                edges_on_paths=len({(v,w) for v,_,w,_ in tables['paths']}),
                ties=sum('|' in r[-1] for r in tables['exact']),
                tied_roots=sum(len({x.split(',')[0] for x in r[-1].split('|')}) > 1 for r in tables['exact']))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path, default=Path.cwd())
    ap.add_argument('--trees',type=Path)
    ap.add_argument('--chen',type=Path, required=True)
    ap.add_argument('--cuts',action='store_true',help='cross-check primary costs and path pairs by unit cuts')
    ap.add_argument('--out',type=Path, help='new local validation directory')
    ap.add_argument('--compare',type=Path, help='folder with reference TSV files')
    args = ap.parse_args()
    inputs = load_input(args.root, args.chen)
    results = generate(args.trees or args.root/'study/g29/trees/nodes.tsv.gz', inputs, args.cuts)
    frozen = json.loads(Path(__file__).with_name('summary.json').read_text(encoding='utf-8'))
    require(summary(results) == frozen, 'G29 replay digest mismatch')
    print('verified', {k:len(rows) for k,rows in results.items()})
    if args.cuts:
        print('verified primary and masked costs and path marginals by minimum cuts')
    if args.out:
        save(args.out, results)
    if args.compare:
        validate(args.compare, results)
