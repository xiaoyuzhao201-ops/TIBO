"""Independently audit the published Z24 annotation columns; read no gene trees."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import io
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT/'data/genetic/nuclear.tsv.gz'
OUT = ROOT/'docs/research/90-orientation.tsv'
OLD_ROOT_TIP = 's03949'
EXTERNAL = '12_gymnosperms'


def check(test, message):
    if not test:
        raise ValueError(message)


def posterior(f, n):
    """Beta upper tails via the positive series for I_(2/3)(n-x+1,x+1).

    The range of the archived data permits this direct series. Mimic the
    1-CDF cancellation and the Colt MACHEP cutoff used in ASTRAL-MP 5.15.5.
    """
    weights = []
    for x in f:
        a,b,z = n-x+1,x+1,2/3
        term = series = 1.
        for j in range(1600):
            term *= z*(a+b+j)/(a+1+j)
            series += term
            if term < 1e-16*series:
                break
        else:
            raise ArithmeticError('beta tail did not converge')
        log_beta = math.lgamma(a)+math.lgamma(b)-math.lgamma(a+b)
        tail = math.exp(a*math.log(z)+b*math.log1p(-z)-math.log(a)-log_beta)*series
        g = 1-(1-tail)
        weights.append(0. if g <= 2**-53 else math.exp(math.log(2)*x+log_beta)*g)
    return [w/sum(weights) for w in weights]


def audit():
    children = defaultdict(list)
    parent = {}
    with gzip.open(SOURCE,'rt',encoding='utf-8-sig') as stream:
        nodes = {}
        for row in csv.DictReader(stream,delimiter='\t'):
            k = row['id']
            check(k not in nodes and (not row['parent'] or row['parent'] in nodes), k)
            nodes[k] = row
            parent[k] = row['parent'] or EXTERNAL
            children[parent[k]].append(k)
    root, = children[EXTERNAL]
    sizes = {}
    for k in reversed(nodes):
        if nodes[k]['sample']:
            sizes[k] = 1
        else:
            a,b = children[k]
            sizes[k] = sizes[a]+sizes[b]
    check(sizes[root]==9512,'crown size')

    # At the original root the adjacent leaf serves as the incoming direction.
    old = parent.copy()
    x = OLD_ROOT_TIP
    while x!=root:
        old[parent[x]] = x
        x = parent[x]

    counts = Counter()
    error = Counter()
    affected = []
    for u,r in nodes.items():
        if r['sample']:
            continue
        a,b = children[u]
        if u==root:
            qc = sizes[a]*sizes[b]*3*9   # Original external split, per study 13.
        else:
            v = parent[u]
            c, = [k for k in children[v] if k!=u]
            qc = sizes[a]*sizes[b]*sizes[c]*(9524-sizes[v])
            # Name directions in local TSV order. Recover order at scoring time
            # by rotating the old incoming neighbour to the end of each ring.
            name = {a:'A', b:'B', c:'C', parent[v]:'D'}
            below,above = (u,v) if old[u]==v else (v,u)
            check(old[below]==above,u)
            ring = children[below]+[parent[below]]
            second = ring[ring.index(above)-1]
            sister, = [k for k in children[above]+[parent[above]]
                       if k not in (below,old[above])]
            raw = ''.join(sorted(name[second]+name[sister]))
            check(raw in ('AC','BD','BC','AD'),u)
            q2,q3 = ('AC','BC') if raw in ('AC','BD') else ('BC','AC')
            counts['q2_'+q2] += 1
            if old[v]!=parent[v]:
                affected.append(dict(node=u,reversed=int(below==v),second_and_sister=raw,
                                     q2=q2,q3=q3))
            else:
                check(q2=='BC',u)
        check(qc==int(r['QC']),u)
        counts['QC'] += 1
        n = float(r['EN'])
        check(0<n<=353,u)
        counts['fractional_EN'] += not n.is_integer()
        f = [float(r['f'+i]) for i in '123']
        error['EN'] = max(error['EN'],abs(sum(f)-n))
        p = posterior(f,n)
        for i in range(3):
            err = abs(f[i]/n-float(r['q'+str(i+1)]))
            error['q'] = max(error['q'],err)
            pp = float(r['pp'+str(i+1)])
            counts['zero_pp'] += pp==0
            counts['different_zero_pp'] += (pp==0)!=(p[i]==0)
            error['pp'] = max(error['pp'],abs(p[i]-pp))
        length = max(0.,-math.log(1.5*(1-f[0]/(n+1))))
        counts['zero_length'] += length==0
        error['length'] = max(error['length'],abs(length-float(r['length'])))
    print('counts',dict(counts))
    print('max absolute differences',dict(error))
    check(counts['QC']==9511 and max(error.values())<1e-10 and not counts['different_zero_pp'],
          'inconsistent annotations')
    return affected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    opt = parser.parse_args()
    records = audit()
    buf = io.StringIO()
    writer = csv.DictWriter(buf,list(records[0]),delimiter='\t',lineterminator='\n')
    writer.writeheader()
    writer.writerows(records)
    data = buf.getvalue().encode()
    if opt.write:
        OUT.write_bytes(data)
    else:
        check(OUT.read_bytes()==data,'orientation report differs')


if __name__=='__main__':
    main()
