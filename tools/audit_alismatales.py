"""Audit Alismatales quartets from stored, numeric unrooted topologies only."""
import argparse
import csv
from hashlib import sha256
from math import fsum, prod
from pathlib import Path
import re
import sys
from xml.etree import ElementTree
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tibo.systematics import DATA, ensure, rows, tsv
from tibo.systematics.loci import sides
from tibo.systematics.locus_backbone import build
from tibo.systematics.tree import Index

PANELS = {'kew': 'loci', 'chen': 'chen-loci', 'chen50': 'chen-contracted'}
GROUPS = ('core', 'araceae', 'tofieldiaceae')
RUN = 'ERR2040119'


def verify_s1(path):
    ensure(sha256(path.read_bytes()).hexdigest() ==
           'f82f3957f4f7752407f663fad65870dc386cbe56ed30a3e2ef11a68e55cc6772', 'S1 digest')
    with ZipFile(path) as book:
        strings = [''.join(r.itertext()) for r in ElementTree.fromstring(book.read('xl/sharedStrings.xml'))]
        sheet = ElementTree.fromstring(book.read('xl/worksheets/sheet1.xml'))
        for addr, value in [('D102', 'austscan'), ('H102', RUN)]:
            c = sheet.find(f'.//{{*}}c[@r="{addr}"]')
            ensure(c.get('t') == 's' and strings[int(c.findtext('{*}v'))] == value, addr)


def source(kew):
    folder, prefix, node = (('kew4', 'kew4', 'k4-n00233') if kew else
                            ('genetic', 'chen', 'c22-node-01-88'))
    tree = Index(rows(DATA/folder/f'{prefix}.tsv.gz'))
    meta = {r['sample']: r for r in rows(DATA/folder/f'{prefix}_samples.tsv.gz')}
    a, b, c, _ = sides(tree, node)
    groups = tuple(set(tree.descendants(x)) for x in ((c,b,a) if kew else (a,b,c)))
    ensure(tuple(map(len, groups)) == ((85,210,6) if kew else (63,25,3)), node)
    return node, {s:i+1 for i,s in enumerate(tree.tips)}, meta, groups


def register(k, c):
    g = build()
    links = g.links['chen']
    evidence = {r['sample']:r for r in g.pairs if r['study'] == 'chen'}
    ensure(len(links) == len(set(links.values())) == 55 and set(links) == set(evidence), 'bijection')
    pairs = []
    for s, t in sorted(links.items()):
        group, = [i for i,x in enumerate(k[3]) if s in x]
        e = evidence[s]
        ensure(t in c[3][group] and e['peer'] == t and e['same_set'] == 1, s)
        pairs.append(dict(group=GROUPS[group], kew=s, chen=t, k_tip=k[1][s], c_tip=c[1][t],
                          identifiers=e['identifiers'], k_flag=k[2][s]['review_flag'],
                          c_flag=c[2][t]['possible_issues'], source='registered'))
    ensure([r['sample'] for r in k[2].values() if RUN in r['accession'].split(',')] ==
           ['k4-s00018'] and k[1]['k4-s00018'] == 18, RUN)
    pairs.append(dict(group='outside', kew='k4-s00018', chen='austscan', k_tip=18, c_tip=94,
                      identifiers='run:'+RUN, k_flag='', c_flag='', source='S1!D102,H102'))
    return pairs


def selections(kew, src, pairs, draws):
    _, ids, meta, groups = src
    key = 'k_tip' if kew else 'c_tip'
    full = [{ids[s] for s in group} for group in groups]
    def shared(test):
        return [{r[key] for r in pairs if r['group'] == name and test(r)} for name in GROUPS]
    common = shared(lambda r: True)
    ensure(list(map(len,common)) == [43,10,2], 'coverage')
    if kew:
        near = {ids[s] for s,r in meta.items() if r['genus'] == 'Acorus'}
        far = {ids[s] for s,r in meta.items() if r['order'] in
               ('Amborellales','Nymphaeales','Austrobaileyales')}
        ensure(near == {28,29,30} and far == set(range(1,28))|{4756}, 'outside')
    else:
        near, far = {92}, {93,94,95}
    run = {pairs[-1][key]}
    sel = {}
    for label, abc in [('full',full), ('shared',common)]:
        for name, d in [('all',None),('run',run),('near',near),('far',far)]:
            sel[label+'_'+name] = (*abc,d)
    for i, name in enumerate(GROUPS):
        abc = full.copy()
        abc[i] = common[i]
        sel['only_'+name] = (*abc,None)
    for t in sorted(r['kew'] for r in pairs if r['group'] == GROUPS[2]):
        sel['single_'+t] = (*shared(lambda r: r['group'] != GROUPS[2] or r['kew'] == t),run)
    sel['unflagged'] = (*shared(lambda r: not (r['k_flag'] or r['c_flag'])),run)
    sel['runs_only'] = (*shared(lambda r:r['identifiers'].startswith('run:')),run)
    for i in range(draws):
        def rank(r):
            return sha256(f"{i}/{r['kew']}".encode()).digest()
        abc = [{r[key] for r in sorted((p for p in pairs if p['group']==name),key=rank)[:2]}
               for name in GROUPS]
        sel[f'balanced_{i:02}'] = (*abc,run)
    return sel


def vertices(text, weights, inside):
    """Low bits encode selected leaves. High bits add the original D count."""
    stack = []
    forks = []
    for token in re.findall(r'\d+|[()]',text):
        if token == '(':
            stack.append([])
        elif token == ')':
            children = stack.pop()
            subtotal = sum(children)
            if subtotal & inside:
                active = [x for x in children if x & inside]
                if len(active) >= 2:
                    forks.append((active,subtotal))
            if stack:
                stack[-1].append(subtotal)
        else:
            stack[-1].append(weights[int(token)])
    total = subtotal
    directions = []
    for active, subtotal in forks:
        up = total - subtotal
        if up & inside:
            active.append(up)
        if len(active) >= 3:
            directions.append(active)
    return total, directions


def score(total, forks, shift, core, ar, tof, outside):
    def d(x):
        return x >> shift if outside is None else (x & outside).bit_count()
    a,b,c = [(total & m).bit_count() for m in (core,ar,tof)]
    n = d(total)
    size = a*b*c*n
    h0 = h1 = h2 = 0
    if size:
        inside = core | ar | tof
        for fork in forks:
            cells = [((v & core).bit_count(), (v & ar).bit_count(), (v & tof).bit_count(), d(v))
                     for v in fork if v & inside]
            if len(cells) < 3:
                continue
            ab = bc = ac = 0
            for i,j,k,_ in cells:
                ab += i*j
                bc += j*k
                ac += i*k
            for i,j,k,l in cells:
                h0 += k*l*((a-i)*(b-j)-ab+i*j)
                h1 += i*l*((b-j)*(c-k)-bc+j*k)
                h2 += j*l*((a-i)*(c-k)-ac+i*k)
    u = size-h0-h1-h2
    ensure(min(h0,h1,h2,u)>=0, 'partition')
    return a,b,c,n,h0,h1,h2,u


def baseline(folder,node,kew):
    row = next(r for r in rows(folder/'quartets.tsv.gz') if r['node']==node)
    for cell in row['ordered_counts'].split(';'):
        a,b,c,d,x,y,z,*u = map(int,cell.split(','))
        yield (c,b,a,d,z,x,y,0) if kew else (a,b,c,d,x,z,y,*u)


def panel(name, src, sel):
    folder = DATA/PANELS[name]
    kew = name == 'kew'
    ext = {int(r['tip']):r['label'] for r in rows(folder/'outgroups.tsv')}
    if not kew:
        ensure(ext == {92:'acoramer',93:'atri291',94:'austscan',95:'nympcolor'}, 'Chen outgroups')
    universe = set(src[1].values()) | set(ext)
    abc = set.union(*sel['full_all'][:3])
    keep = set.union(abc, *(s[3] for s in sel.values() if s[3]))
    bits = {v:1<<i for i,v in enumerate(sorted(keep))}
    shift = len(bits)
    weights = {v:bits.get(v,0) + ((v not in abc)<<shift) for v in universe}
    def mask(tips):
        return None if tips is None else sum(bits[t] for t in tips)
    masks = {k:tuple(map(mask, s)) for k,s in sel.items()}
    out = {k:[] for k in sel}
    ids = []
    for row, gene, base in zip(rows(folder/'manifest.tsv'), rows(folder/'topologies.tsv.gz'),
                               baseline(folder,src[0],kew), strict=True):
        locus = row['locus']
        ensure(locus == gene['locus'], 'locus order')
        ids.append(locus)
        total,forks = vertices(gene['tree'], weights, mask(abc))
        for k,m in masks.items():
            cell = score(total,forks,shift,*m)
            ensure(all(v<=w for v,w in zip(cell,base)), f'{name} {locus} {k}')
            out[k].append(cell)
        ensure(four_point(gene['tree'],sel['shared_run'])==out['shared_run'][-1], 'four-point '+locus)
        ensure(out['full_all'][-1]==base and sum(base[:4])==int(row['tips']), locus)
    return ids,out


def four_point(text, selection):
    """Exhaust shared_run quartets using path prefixes in the original Newick."""
    wanted = set.union(*selection)
    path, paths = [], {}
    for m in re.finditer(r'\d+|[()]', text):
        token = m[0]
        if token == '(':
            path.append(m.start())
        elif token == ')':
            path.pop()
        elif (tip := int(token)) in wanted:
            paths[tip] = set(path)
    groups = [g & paths.keys() for g in selection]
    counts = [0]*4
    if all(groups):
        sim = {(x,y):len(paths[x] & paths[y]) for i,g in enumerate(groups)
               for other in groups[i+1:] for x in g for y in other}
        core, ar, tof, (d,) = groups
        for a in core:
            for b in ar:
                for c in tof:
                    sums = (sim[a,b]+sim[c,d],sim[b,c]+sim[a,d],sim[a,c]+sim[b,d])
                    ensure(sums.count(min(sums)) >= 2, 'non-additive distance')
                    counts[3 if sums[0]==sums[1]==sums[2] else sums.index(max(sums))] += 1
    return (*map(len,groups),*counts)


def winner(values):
    return ','.join(f'H{i}' for i,v in enumerate(values) if v==max(values))


def summary(name, label, cells, chosen, scope):
    values = [cells[i] for i in chosen]
    votes = [sum(r[j] == prod(r[:4]) for r in values) for j in range(4,7)]
    means = [fsum(r[j]/prod(r[:4]) for r in values)/len(values) for j in range(4,8)]
    totals = [sum(r[j] for r in values) for j in range(4,8)]
    resolved = [r for r in values if sum(r[4:7])]
    conditional = [fsum(r[j]/sum(r[4:7]) for r in resolved)/len(resolved) for j in range(4,7)]
    return dict(panel=name, scenario=label, scope=scope, loci=len(cells),
                d_present=sum(r[3]>0 for r in cells), usable=len(values),
                any_resolved=len(resolved), only_unresolved=len(values)-len(resolved),
                core_sum=sum(r[0] for r in values), ar_sum=sum(r[1] for r in values),
                tof_sum=sum(r[2] for r in values), d_sum=sum(r[3] for r in values),
                v0=votes[0], v1=votes[1], v2=votes[2], other=len(values)-sum(votes),
                v_max=winner(votes), q_max=winner(means[:3]),
                **{f'q{j}':f'{x:.12f}' for j,x in zip('012u',means)},
                **{f'conditional{j}':f'{x:.12f}' for j,x in enumerate(conditional)},
                **{f'n{j}':x for j,x in zip('012u',totals)})


def ranges(group):
    if group is None:
        return 'original'
    parts = []
    for tip in sorted(group):
        if parts and parts[-1][-1]+1==tip:
            parts[-1][-1] = tip
        else:
            parts.append([tip,tip])
    return ','.join(str(a) if a==b else f'{a}-{b}' for a,b in parts)


def results():
    k,c = source(True),source(False)
    pairs = register(k,c)
    tables = dict(pairs=pairs,groups=[],summary=[],loci=[])
    for name in PANELS:
        kew = name=='kew'
        src = k if kew else c
        sel = selections(kew,src,pairs,32)
        ids,out = panel(name,src,sel)
        if name=='chen':
            original,raw = ids,out
        elif name=='chen50':
            ensure(original==ids, 'Chen order')
            for label,cells in out.items():
                for r,x in zip(cells,raw[label],strict=True):
                    ensure(r[:4]==x[:4] and all(a<=b for a,b in zip(r[4:7],x[4:7]))
                           and r[7]>=x[7], 'inconsistent contraction')
        valid = {l:{i for i,r in enumerate(v) if prod(r[:4])} for l,v in out.items()}
        for l,m in sel.items():
            if name!='chen50':
                tables['groups'].append(dict(panel=name, scenario=l, core=ranges(m[0]),
                                             ar=ranges(m[1]), tof=ranges(m[2]), d=ranges(m[3])))
            tables['summary'].append(summary(name,l,out[l],sorted(valid[l]),'available'))
        for scope,labels in [
            ('factorial',['full_all','shared_all','full_run','shared_run']),
            ('outside',['shared_all','shared_near','shared_far']),
            ('side',['full_all','only_core','only_araceae','only_tofieldiaceae','shared_all']),
            ('single',['shared_run','single_k4-s00116','single_k4-s00119'])]:
            chosen = sorted(set.intersection(*(valid[l] for l in labels)))
            for l in labels:
                tables['summary'].append(summary(name,l,out[l],chosen,scope))
        for l in ['shared_run', 'runs_only', 'unflagged']:
            wanted = tuple(map(len,sel[l]))
            complete = [i for i,r in enumerate(out[l]) if r[:4]==wanted]
            tables['summary'].append(summary(name,l,out[l],complete,'complete'))
        for i,locus in enumerate(ids):
            tables['loci'].append(dict(panel=name, locus=locus, **{
                l:','.join(map(str,out[l][i])) for l in (
                    'full_all','shared_all','full_run','shared_run','shared_near','shared_far')}))
        print(name, 'matched quartets checked',sum(prod(row[:4]) for row in out['shared_run']),flush=True)
    return tables


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--s1',type=Path,help='optional original Chen workbook for metadata cross-check')
    parser.add_argument('--write',action='store_true',help='regenerate the four audit tables')
    opt = parser.parse_args()
    csv.field_size_limit(sys.maxsize)
    if opt.s1:
        verify_s1(opt.s1)
    for name,items in results().items():
        path = ROOT/'docs/research'/f'76-{name}.tsv'
        data = tsv(items).encode()
        if opt.write:
            path.write_bytes(data)
        else:
            ensure(path.read_bytes()==data,f'drift in {path}')
        print(path.name,len(items),sha256(data).hexdigest())


if __name__ == '__main__':
    main()
