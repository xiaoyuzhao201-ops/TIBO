"""Pool variable quartet counts on projected edges with unique raw optima."""
import argparse
from collections import defaultdict
import csv
import gzip
from hashlib import sha256
from itertools import combinations, zip_longest
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data'
SOURCE = {'chen':'chen-loci','chen50':'chen-contracted','onekp':'onekp-loci',
          'onekpraw':'onekp-uncontracted','z24':'z24-loci','z24retained':'z24-retained',
          'z24raw':'z24-raw','z24cut':'z24-contracted'}
HEADER = 'edge a b c d ab ac bc u'.split()


def check(ok, text):
    if not ok:
        raise ValueError(text)


def rows(p):
    with (gzip.open if p.suffix=='.gz' else open)(p,'rt',encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')


def digest(p):
    h = sha256()
    with p.open('rb') as stream:
        for chunk in iter(lambda:stream.read(1<<20),b''):
            h.update(chunk)
    return h.hexdigest()


def unique_edge(row,length):
    check(re.fullmatch('[1-9][0-9]*',row['optima']) and int(row['optima'])<=length
          and row['optima_edges']=='1' and row['unique_projected']=='1',
          f"{row['panel']} query {row['query']} requires a single projected edge, found {row['optima']}")
    return int(row['optima'])


def layout(folder,panel,source):
    meta = json.loads((folder/f'{panel}.json').read_text())
    ref = meta['reference']
    registry = folder/f'{ref}-registry.tsv'
    check(meta['panel']==panel and digest(registry)==meta['membership'] and
          digest(source/'topologies.tsv.gz')==meta['input'],'panel digest mismatch')
    tree = list(rows(folder/f'{ref}-tree.tsv'))
    check(len(tree)==meta['projected'],'reference mismatch')
    anchor = {}
    for e,r in enumerate(tree,1):
        check(int(r['edge'])==e,'reference order')
        if r['sample']:
            check(r['sample'] not in anchor and int(r['tip'])==len(anchor)+1,'anchor identity')
            anchor[r['sample']]=e
    check(len(anchor)==meta['shared'],'anchor count')
    result = {}
    for r in rows(folder/f'{panel}.tsv'):
        q = int(r['query'])
        check(r['panel']==panel and q>0 and q not in result,'query identity')
        result[q]=r,unique_edge(r,len(tree))
    check(set(result)==set(range(1,meta['queries']+1)), 'query coverage')
    entries = []
    groups = defaultdict(list)
    used = set()
    for i,r in enumerate(rows(registry),1):
        check(int(r['entry'])==i,'registry order')
        if r['query']:
            q = int(r['query'])
            item,e = result.pop(q)
            check(not r['anchor'] and all(r[f]==item[f] for f in ('sample','record','unit')),
                  'query registration')
            groups[e].append(q)
            entries.append((e,q))
        else:
            a = r['anchor']
            check(a in anchor and a not in used,'missing or repeated anchor')
            used.add(a)
            entries.append((anchor[a],0))
    check(not result and used==anchor.keys() and len(entries)==meta['units'],'incomplete registry')
    for r in rows(source/'outgroups.tsv'):
        check(int(r['tip'])==len(entries)+1,'external order')
        entries.append((0,0))
    return [int(r['parent']) for r in tree],entries,groups


def compile_cpp(tmp):
    binary = tmp/'count'
    subprocess.run(['c++','-Wall','-Wextra','-std=c++17','-O3',ROOT/'tools/port_counts.cpp',
                    '-o',binary],check=True)
    return binary


def encode(stream,parents,entries,genes,source):
    print(len(entries),len(parents),len(genes),file=stream)
    print(*parents,file=stream)
    for e,q in entries:
        print(e,q,file=stream)
    for item,tree in zip(genes,rows(source/'topologies.tsv.gz'),strict=True):
        check(item['locus']==tree['locus'] and 1+tree['tree'].count(',')==int(item['tips']),
              'manifest mismatch')
        print(tree['tree'],file=stream)


def produce(binary,folder,output,panel,tmp,locus_dir=None):
    source = DATA/SOURCE[panel]
    parents,entries,groups = layout(folder,panel,source)
    genes = list(rows(source/'manifest.tsv'))
    raw = tmp/f'{panel}.tsv'
    cells = tmp/f'{panel}.u32'
    cmd = [binary,cells] if locus_dir else [binary]
    with raw.open('wb') as out:
        with subprocess.Popen(cmd,stdin=subprocess.PIPE,stdout=out,text=True,encoding='ascii') as p:
            with p.stdin:
                encode(p.stdin,parents,entries,genes,source)
            check(p.wait()==0,f'{panel} count failure')
    keys = ((e,*q) for e in sorted(groups) for q in combinations(range(len(groups[e])+2),4))
    totals = [0]*4
    count = empty = 0
    with raw.open('rt',encoding='ascii') as f:
        check(next(f).rstrip('\n').split('\t')==HEADER,'wrong output header')
        for k,line in zip_longest(keys,f):
            check(k is not None and line is not None,'wrong number of rows')
            values = tuple(map(int,line.split()))
            check(len(values)==9 and values[:5]==k and min(values[5:])>=0,'bad cell')
            for i,n in enumerate(values[5:]):
                totals[i]+=n
            count+=1
            empty+=not any(values[5:])
    name = raw.name+'.gz'
    packed = tmp/name
    with raw.open('rb') as src,packed.open('wb') as sink:
        with gzip.GzipFile(filename='',mode='wb',fileobj=sink,mtime=0,compresslevel=6) as z:
            shutil.copyfileobj(src,z)
    dest = output/name
    if dest.exists():
        check(digest(dest)==digest(packed),f'different existing output {dest}')
    else:
        with packed.open('rb') as src,dest.open('xb') as sink:
            shutil.copyfileobj(src,sink)
    raw.unlink()
    packed.unlink()
    if locus_dir:
        size = cells.stat().st_size
        check(size==16*len(genes)*count,'wrong locus stream length')
        os.link(cells,locus_dir/cells.name)
        cells.unlink()
        print(panel,'loci',len(genes),'bytes',size,'cell sha256',digest(locus_dir/cells.name),flush=True)
    print(panel,'groups',sum(len(v)>1 for v in groups.values()),'rows',count,'zero',empty,
          'ab/ac/bc/u',*totals,'sha256',digest(dest),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--positions',type=Path,default=DATA/'positions/g10')
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--panel',choices=SOURCE,action='append')
    parser.add_argument('--locus-dir',type=Path,help='new scratch directory for locus-major little-endian uint32 counts')
    args = parser.parse_args()
    if os.getpriority(os.PRIO_PROCESS,0)<19:
        os.setpriority(os.PRIO_PROCESS,0,19)
    csv.field_size_limit(sys.maxsize)
    panels = args.panel or SOURCE
    check(len(set(panels))==len(panels),'duplicate panel')
    args.output.mkdir(parents=True,exist_ok=True)
    if args.locus_dir:
        args.locus_dir.mkdir(parents=True,exist_ok=False)
    with TemporaryDirectory(dir=args.locus_dir or args.output) as d:
        tmp=Path(d)
        binary=compile_cpp(tmp)
        for panel in panels:
            produce(binary,args.positions,args.output,panel,tmp,args.locus_dir)


if __name__=='__main__':
    main()
