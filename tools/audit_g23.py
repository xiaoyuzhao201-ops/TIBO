"""Recount sampled observations without C++, using a second Newick parser.

Real panel check. The optional transcript is verified before indexing cells.
The separate small-tree tests use exhaustive distances rather than this identity.
"""
from pathlib import Path
from collections import Counter
import argparse
import json
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from g23_replay import query_files, PUBLIC, DATA, stream
from tibo.challenge import CELL, read_transcript
from tibo.systematics import ensure
from tibo.systematics.flank import quartets


def ids(tree):
    return {int(n) for n in re.findall(r"\d+",tree)}


def examine(inputs, trees, directory):
    info = json.loads((directory/"trials.json").read_text())
    mapping, queries = query_files(inputs)
    total = Counter()
    for trial in info["trials"]:
        peer,policy,profile,side = [trial[k] for k in ("peer","policy","profile","side")]
        data = read_transcript(directory,trial)
        pairs = dict(mapping[peer,policy])
        q = queries[peer,policy]
        n = len(q)
        width = 2 if side=="pair" else 1
        # Test endpoints, the broadest crossing, at least one fixed witness,
        # and an interior point. Select indices before looking at any votes.
        tests = {0,n//2,n-1,max(range(n),key=lambda i:sum(len(v) for v in q[i][1])),
                 max(range(n),key=lambda i:len(q[i][1][3]))}
        m = len(trial["loci"])
        loci = {0,m//4,m//2,3*m//4,m-1}
        visited = 0
        for i,(locus,line) in enumerate(stream(trees,peer,profile,side)):
            if i not in loci:
                continue
            ensure(trial["loci"][i]==locus,"source order differs")
            a,b,mask = line.decode("ascii").split()
            left, right = ids(a), ids(b)
            if mask != "-":
                right &= ids(mask)
            roster = {l:v for l,v in pairs.items() if (a=="-" or l in left) and (b=="-" or v in right)}
            for j in tests:
                test,(x,z,y,exclude) = q[j]
                ensure(test==trial["tests"][j],"wrong trial test index")
                colors = {k:c for c,arm in enumerate((x,z,y)) for k in arm}
                ignored = set(exclude)
                selected = {k:colors.get(k,3) for k in roster if k not in ignored}
                programs = []
                if a != "-":
                    programs.append((a,selected))
                if b != "-":
                    programs.append((b,{roster[k]:v for k,v in selected.items()}))
                for h,(newick,labels) in enumerate(programs):
                    observed = quartets(newick,labels)
                    saved = CELL.unpack_from(data,((i*n+j)*width+h)*CELL.size)
                    ensure(observed==saved,f"recount {test} {locus}: {observed} vs {saved}")
                    total["complete" if sum(saved[4:]) else "missing"] += 1
                    visited += 1
        ensure(visited==len(tests)*len(loci)*width,"not all samples visited")
        print(trial["file"],visited,"OK",flush=True)
    print("checked",sum(total.values()),dict(total))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,default=PUBLIC/"inputs")
    p.add_argument("--trees",type=Path,default=DATA)
    p.add_argument("--cells",type=Path,required=True)
    a=p.parse_args()
    examine(a.inputs,a.trees,a.cells)
