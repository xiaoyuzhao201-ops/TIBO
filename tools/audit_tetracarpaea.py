"""Independent four-point audit of two Ribes and one Tetracarpaea on published numeric trees."""
import argparse
import csv
import gzip
import io
import os
from collections import Counter
from itertools import accumulate
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
DOC = ROOT / 'docs/research'
PANELS = dict(kew='loci', z24='z24-loci', z24raw='z24-raw',
              z24cut='z24-contracted', z24retained='z24-retained')
TRIO = [(6578, 6577, 6575), (6319, 6348, 6349)]
CODES = ['RR', 'Ts', 'Tr', 'star']
OMIT = {1691, 3795, 4252, 5579, 6804, 11831, 13301, 16161, 18742}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def rows(path):
    with (gzip.open(path, 'rt') if path.suffix == '.gz' else path.open()) as f:
        yield from csv.DictReader(f, delimiter='\t')


def roster():
    m = list(rows(DATA/'paired-loci/materials.tsv'))
    ids = {int(v['k']): int(v['z']) for v in m}
    require(len(ids) == len(set(ids.values())) == len(m) == 7401, 'material mapping')
    require(ids.pop(6575) == 6349, 'shared tip')
    for x in OMIT:
        del ids[x]
    require(not set(ids).intersection(TRIO[0]) and
            not set(ids.values()).intersection(TRIO[1]), 'reference leakage')
    for path, key, positions, labels in (
        ('kew4/kew4_samples', 'sample', TRIO[0], ['k4-s06578','k4-s06577','k4-s06575']),
        ('genetic/nuclear_samples','sample', TRIO[1], ['s03957','s14439','s18101'])):
        records = list(rows(DATA/(path+'.tsv.gz')))
        require([records[i-1][key] for i in positions] == labels, path)
    return {x:x for x in ids}, {y:x for x,y in ids.items()}


def score(tree, focus, refs):
    # Between two leaves, the lowest nesting reached is their shared ancestor's depth.
    words = tree.rstrip(';').split(',')
    tips = [int(w.strip('()')) for w in words]
    require(len(set(tips)) == len(tips), 'duplicate tip')
    common = set(tips).intersection(refs)
    presence = ''.join('1' if t in tips else '0' for t in focus)
    if presence != '111':
        return presence, {refs[x]: None for x in common}, None
    levels = []
    depths = []
    level = 0
    for w in words:
        levels.append(level)
        level += w.count('(')
        depths.append(level + 1)
        level -= w.count(')')
    require(level == 0, 'unbalanced')
    idx = [tips.index(t) for t in focus]
    def distances(i):
        ranges = list(accumulate(levels[i:0:-1], min))[::-1]
        ranges.append(depths[i])
        ranges.extend(accumulate(levels[i+1:], min))
        return [depths[i]+a-2*b for a,b in zip(depths, ranges, strict=True)]
    t, r, s = map(distances, idx)
    rs, ts, tr = r[idx[2]], t[idx[2]], t[idx[1]]
    matched = {}
    all_leaves = [0]*4
    for x, a, b, c in zip(tips, t, r, s, strict=True):
        if x in focus:
            continue
        a += rs
        b += ts
        c += tr
        if a == b == c:
            i = 3
        elif a < b == c:
            i = 0
        elif b < a == c:
            i = 1
        elif c < a == b:
            i = 2
        else:
            raise ValueError('not an additive tree')
        all_leaves[i] += 1
        if x in refs:
            matched[refs[x]] = i
    require(len(matched) == len(common), 'lost reference')
    return presence, matched, (rs,ts,tr,*all_leaves)


def save(name, table, write):
    path = DOC/('118-'+name+'.tsv')
    stream = io.StringIO()
    w = csv.DictWriter(stream, fieldnames=list(table[0]), delimiter='\t', lineterminator='\n')
    w.writeheader()
    w.writerows(table)
    blob = stream.getvalue().encode()
    if write:
        path.write_bytes(blob)
    else:
        require(path.read_bytes() == blob, name)


def main():
    os.nice(max(0,19-os.nice(0)))
    csv.field_size_limit(1_000_000)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--local', type=Path, default=ROOT/'.work/transfer/local')
    p.add_argument('--write', action='store_true')
    a = p.parse_args()
    refs = roster()
    single = {(r['locus'], r['source']):r for r in rows(a.local/'single.tsv')}
    paired = {(r['locus'], r['panel']):r for r in rows(a.local/'paired.tsv')}
    require(len(single)==1765 and len(paired)==1412, 'reference table lengths')
    inputs = [rows(DATA/d/'topologies.tsv.gz') for d in PANELS.values()]
    details, summary = [], []
    visits = set()
    coverage = {k:Counter() for k in PANELS}
    for batch in zip(*inputs, strict=True):
        locus = batch[0]['locus']
        require(locus not in visits and all(r['locus']==locus for r in batch), locus)
        visits.add(locus)
        scores = {}
        for key,row in zip(PANELS,batch,strict=True):
            z = key != 'kew'
            status, seen, full = score(row['tree'], TRIO[z], refs[z])
            coverage[key].update(j for j,v in enumerate(status) if v=='1')
            scores[key] = (seen,full)
            check = single[locus,key]
            bins = Counter(seen.values())
            require(check['visible']==str(len(seen)) and check['trio']==str(int(bool(full))), (key,locus))
            require(all(check[v] == (str(bins[j]) if full else '') for j,v in enumerate(CODES)), (key,locus))
            if full:
                details.append(dict(locus=locus,source=key,d_rs=full[0],d_ts=full[1],d_tr=full[2],
                    **{'all_'+v:full[3+j] for j,v in enumerate(CODES)},
                    **{'ref_'+v:bins[j] for j,v in enumerate(CODES)}))
        left, has_k = scores.pop('kew')
        for key,(right,has_z) in scores.items():
            shared = left.keys() & right.keys()
            both = bool(has_k and has_z)
            check = paired[locus,key]
            require(check['fourth']==str(len(shared)) and check['both']==str(int(both)), (key,locus))
            pairs = Counter((left[x],right[x]) for x in shared) if both else Counter()
            for i,v in enumerate(CODES):
                for j,w in enumerate(CODES):
                    require(check[v+'_'+w] == (str(pairs[i,j]) if both else ''), (key,locus,v,w))
            if both:
                modes = [Counter(q[x] for x in shared).most_common() for q in (left,right)]
                require(all(q[0][0]!=3 and (len(q)==1 or q[0][1]>q[1][1]) for q in modes), 'ambiguous mode')
                i,j = [q[0][0] for q in modes]
                minority = sorted(x for x in shared if (left[x],right[x]) != (i,j))
                summary.append(dict(locus=locus,panel=key,fourth=len(shared),
                       k_mode=CODES[i],z_mode=CODES[j],joint_mode=pairs[i,j],
                       agree=sum(pairs[h,h] for h in range(3)),
                       conflict=sum(n for (b,c),n in pairs.items() if b!=c and max(b,c)<3),
                       star=sum(n for pair,n in pairs.items() if 3 in pair),
                       example_k=min(minority,default='')))
    require(len(visits)==353,'locus count')
    for key in PANELS:
        d = [v for v in details if v['source']==key]
        print(key,coverage[key],len(d),Counter(max(CODES,key=lambda x:v['all_'+x]) for v in d),
              [sum(v['all_'+x] for v in d) for x in CODES])
        if key=='kew':
            continue
        s = [v for v in summary if v['panel']==key]
        print(key,len(s), Counter((v['k_mode'],v['z_mode']) for v in s),
              {x:sum(v[x] for v in s) for x in ['fourth','agree','conflict','star']})
    save('distances',details,a.write)
    save('common',summary,a.write)


if __name__ == '__main__':
    main()
