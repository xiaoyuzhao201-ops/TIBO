"""Summarize G23's challenges per candidate, not as independent observations.

This groups comparisons by reused peer branches and non-exterior records.
Connected components only diagnose shared inputs; they do not imply that
distinct components are independent statistical replicates.
"""
from collections import Counter, defaultdict
from pathlib import Path
import argparse
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.challenge import ROOT23, PROFILES
from tibo.systematics import ensure, rows, dump, tsv


def grouped(sets):
    parent = {k:k for k in sets}

    def root(k):
        while parent[k]!=k:
            k = parent[k]
        return k
    used = {}
    for k,keys in sorted(sets.items()):
        for u in sorted(keys):
            a,b = root(k),root(used.setdefault(u,k))
            if a != b:
                parent[max(a,b)] = min(a,b)
    return {k:root(k) for k in sets}


def vote(results):
    if "counter" in results:
        return "counter"
    if results and set(results)=={"supports"}:
        return "supports"
    return "open"


def split(s):
    return s.split(",") if s else []


def distributions(ledger):
    def tally(field):
        return dict(sorted(Counter(r[field] for r in ledger).items()))
    return dict(n=len(ledger),decision=tally("reason"),direct=tally("main"),masked=tally("raw_mask"),
                raw=tally("raw"),both_halves=tally("halves"),fixed_runs=tally("fixed_runs"),
                same_result_across_treatments=sum(r["raw"]==r["raw_mask"]==r["main"] for r in ledger),
                fixed_peers=sum(r["paired_alternative"] for r in ledger),
                shared_peer_components=len(tally("by_branch")),shared_record_components=len(tally("by_material")))


def analysis(folder):
    prior = {r["node"]:r for r in rows(folder/"inputs/candidates.tsv.gz")}
    final = {r["node"]:r for r in rows(folder/"results/decisions.tsv.gz")}
    focus = {n for n,r in prior.items() if r["genetic"]=="1" and r["published"]=="0"}
    relevant = {n for n,r in final.items() if r["crossed"]=="1" and r["reason"]!="local_gate"}
    comparison = list(rows(folder/"results/comparisons.tsv.gz"))
    matrix = {r["test"]:r for r in rows(folder/"inputs/matrix.tsv.gz")}
    branches = {k:set() for k in relevant}
    records = {k:set() for k in relevant}
    per_branch = defaultdict(list)
    old = defaultdict(list)
    outcomes = {}
    for r in comparison:
        node = r["node"]
        if r["primary"]=="1":
            per_branch[node].append(r)
            branches[node].update((r["peer"],v) for v in split(r["projected"]))
            for section in ("x","z","y"):
                records[node].update(split(matrix[r["test"]][section]))
        if r["profile"]=="main" and r["kind"]=="three":
            old[node].append(r)
        outcomes[r["test"],r["profile"]] = r["verdict"]
    ensure(set(per_branch)==relevant and set(old)==focus,"different G22 reference set")
    by_branch,by_tip = grouped(branches),grouped(records)
    ledger = []
    for n in sorted(relevant):
        t = per_branch[n]
        base = final[n]
        def one(profile):
            return vote([outcomes[r["test"],profile if r["peer"]=="nuclear" else "main"] for r in t])
        history = {p:one(p) for p in PROFILES}
        def selected(policy):
            cases = [r["verdict"] for r in old[n] if r["policy"]==policy]
            return vote(cases) if cases else "not_tested"
        halves = [r[h] for r in t for h in ("first","second")]
        row = dict(node=n,id=base["id"],prior_genetic=int(n in focus),reason=base["reason"],**history,
                   halves=vote(halves),fixed_unit=selected("same_unit"),fixed_runs=selected("literal_runs"),
                   paired_alternative=int(any(r["a"]==r["b"]=="xy" for r in t)),
                   comparisons=len(t),peer_branches=len(branches[n]),non_exterior=len(records[n]),
                   by_branch=by_branch[n],by_material=by_tip[n])
        ledger.append(row)
    focus_rows = [r for r in ledger if r["prior_genetic"]]
    literal = {r["node"] for r in rows(folder/"literal-baseline.tsv")
               if r["direct"]=="1" and r["kew4"]==r["nuclear"]=="ab"}
    ensure(literal<=focus,"unknown witness")
    high = [r for r in focus_rows if r["reason"]=="all_supported"]
    summary = dict(contested=distributions(ledger),prior_genetic=distributions(focus_rows),
                   prior_literal=distributions([r for r in focus_rows if r["node"] in literal]),
                   all_supported=distributions(high))
    return tsv(ledger), dump(summary)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder",type=Path,default=ROOT23)
    p.add_argument("--write",action="store_true")
    p.add_argument("--from-145",type=Path,help="extract fixed reference records from the local G22 analysis")
    args=p.parse_args()
    if args.from_145:
        selected = [dict((k,r[k]) for k in ("node","direct","kew4","nuclear","decisive"))
                    for r in rows(args.from_145)
                    if r["policy"]=="literal_runs" and r["status"]=="conflict"]
        dest=args.folder/"literal-baseline.tsv"
        if args.write:
            dest.write_text(tsv(selected),encoding="utf-8")
        ensure(dest.read_text(encoding="utf-8")==tsv(selected),"changed G22 baseline")
    table,summary=analysis(args.folder)
    for name,value in [("controls.tsv",table), ("controls.json",summary)]:
        f=args.folder/name
        if args.write:
            f.write_text(value,encoding="utf-8")
        ensure(f.read_text(encoding="utf-8")==value,"control analysis changed")
    print(summary)
