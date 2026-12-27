"""Linear-space audit of g20261226.2 from the frozen metadata and topology tables.

No dependency on build/. Optional --compare loads the implementation only after
the independent computation. Only the four binary comparison trees are assumed.
"""
from collections import Counter, defaultdict
from pathlib import Path
import argparse
import csv
import gzip
import re
import sys


DATA = Path(__file__).resolve().parents[1] / "data"
REF = DATA / "reference"
OTHERS = ("nuclear", "plastid", "chen", "onekp")


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def names():
    """Count all names first, including unavailable names with another status."""
    candidates = {}
    isolated = {r["wcvp_id"] for r in read(DATA / "parent_audit.tsv")}
    for path in (DATA / "taxonomy/wcvp_names.tsv.gz", REF / "additional.tsv.gz"):
        for r in read(path):
            name, wid = r["taxon_name"], r["plant_name_id"]
            valid = (name not in candidates and wid not in isolated and len(name.split()) == 2
                     and r["taxon_rank"] == "Species" and r["taxon_status"] == "Accepted"
                     and r["accepted_plant_name_id"] == wid)
            candidates[name] = wid if valid else None
    return candidates


class Study:
    def __init__(self, study, accepted, flags):
        folder = DATA / ("kew4" if study == "kew4" else "genetic")
        self.title, self.runs, self.flags = {}, {}, set()
        units = defaultdict(list)
        for r in read(folder / (study + "_samples.tsv.gz")):
            s, title = r["sample"], r["scientific_name"]
            assert s and s not in self.title
            self.title[s] = title
            if s in flags or r.get("review_flag") or r.get("possible_issues"):
                self.flags.add(s)
            elif accepted.get(title):
                units[accepted[title]].append(s)
            field = r.get("accession") or r.get("data_source", "")
            tokens = re.findall("[DES]RR[0-9]+", field)
            if tokens:
                assert field.removeprefix("$") == "_".join(tokens), field
                assert len(tokens) == len(set(tokens)), field
                self.runs[s] = set(tokens)
        self.ids = {key: group[0] for key, group in units.items() if len(group) == 1}

        self.parent, self.tip, self.score = {}, {}, {}
        children = defaultdict(list)
        for r in read(folder / (study + ".tsv.gz")):
            k, p = r["id"], r["parent"]
            assert k and k not in self.parent
            self.parent[k] = p
            children[p].append(k)
            if r["sample"]:
                self.tip[k] = r["sample"]
            elif p and r.get("q1"):
                self.score[k] = float(r["q1"])
        self.root, = children[""]
        self.order = []
        stack = [self.root]
        while stack:
            k = stack.pop()
            assert len(children[k]) == (0 if k in self.tip else 2)
            stack.extend(children[k])
            self.order.append(k)
        assert len(self.order) == len(self.parent)
        assert len(self.tip) == len(self.title) and set(self.tip.values()) == self.title.keys()

    def projection(self, rank):
        """Store only min, max and count of comparator ranks at each node."""
        groups, spans = defaultdict(list), {}
        for k in reversed(self.order):
            if k in self.tip:
                point = rank.get(self.tip[k])
                if point is None:
                    continue
                spans[k] = point, point, 1
            if k not in spans:
                continue
            lo, hi, n = spans[k]
            if 1 < n < len(rank):
                groups[lo, hi, n].append(k)
            p = self.parent[k]
            a, b, m = spans.get(p, (lo, hi, 0))
            spans[p] = min(a, lo), max(b, hi), m + n
        assert spans[self.root] == (0, len(rank)-1, len(rank))
        assert len(groups) == len(rank)-2
        return groups


def shared_runs(left, right):
    owners = defaultdict(set)
    for s, runs in left.runs.items():
        for run in runs:
            owners[run].add(s)
    edges = {}
    for t, runs in right.runs.items():
        for run in runs:
            for s in owners[run]:
                edges[s, t] = ",".join(sorted(left.runs[s] & runs))
    a, b = Counter(s for s, t in edges), Counter(t for s, t in edges)
    return {pair: (codes, a[pair[0]] == b[pair[1]] == 1) for pair, codes in edges.items()}


def compare(left, right, pairs):
    chosen = set(pairs.values())
    slots = {right.tip[k]: i for i, k in enumerate(
        k for k in right.order if k in right.tip and right.tip[k] in chosen)}
    assert len(slots) == len(pairs)
    x = left.projection({s: slots[t] for s, t in pairs.items()})
    y = right.projection(slots)
    assert all(hi-lo+1 == n for lo, hi, n in y)
    same = x.keys() & y.keys()
    states = {node: ("shared" if key in same else "conflict") for key, path in x.items() for node in path}
    return (len(slots), len(x), len(same), len(x)-len(same),
            sum(len(p)>1 for p in x.values()), sum(len(p)>1 for p in y.values())), states

def audit(against):
    accepted = names()
    flags = {r["sample"] for path in (DATA / "taxonomy/check_samples.tsv", REF / "review.tsv")
             for r in read(path)}
    studies = {s: Study(s, accepted, flags) for s in ("kew4", *OTHERS)}
    tree = studies["kew4"]
    majority = {k for k, q in tree.score.items() if q > .5}
    results, strict, edges, masks = {}, {}, {}, {}
    print("projection: n, splits per side, shared, unique per side, chains left/right; majority veto")
    for study in OTHERS:
        peer = studies[study]
        strict[study] = {w: (tree.ids[w], peer.ids[w]) for w in tree.ids.keys() & peer.ids.keys()}
        masks[study] = dict(strict[study].values())
    for study in ("nuclear", "chen"):
        peer = studies[study]
        edges[study] = shared_runs(tree, peer)
        active = {a:b for (a,b), (_,ok) in edges[study].items() if ok}
        clean = {a:b for a,b in active.items() if a not in tree.flags and b not in peer.flags}
        equal = {a:b for a,b in active.items() if tree.title[a] == peer.title[b]}
        whole = {a:b for a,b in active.items() if tree.runs[a] == peer.runs[b]}
        named = masks[study]
        reverse = {b:a for a,b in named.items()}
        consistent = {a:b for a,b in active.items() if named.get(a,b) == b and reverse.get(b,a) == a}
        paired = {b:a for a,b in active.items()}
        masks["agreed_"+study] = {a:b for a,b in named.items()
                                  if active.get(a,b) == b and paired.get(b,a) == a}
        mismatches = set(active) - consistent.keys()
        print("different name/run peers", study, len(mismatches))
        for a in sorted(mismatches):
            b = active[a]
            print(a, tree.title[a], b, peer.title[b], edges[study][a,b][0],
                  "strict peers", named.get(a, "-"), reverse.get(b, "-"))
        print("run edges/exclusive/clean/same title/whole/in strict", study, len(edges[study]), len(active),
              len(clean), len(equal), len(whole), len(active.items() & masks[study].items()))
        for key, pairs in (("run", active), ("clean", clean), ("equal", equal), ("whole", whole),
                           ("consistent", consistent)):
            masks[key+"_"+study] = pairs
    veto = {}
    for probe, pairs in masks.items():
        stats, states = compare(tree, studies[probe.split("_")[-1]], pairs)
        results[probe] = stats, states
        veto[probe] = {k for k, flag in states.items() if flag == "conflict"} & majority
        print(probe, stats, len(veto[probe]))
    base = set().union(*(veto[k] for k in OTHERS))
    plus = (veto["run_nuclear"] | veto["run_chen"]) - base
    print("majority, strict excluded, additional, retained", len(majority), len(base), len(plus),
          len(majority-base-plus))
    for key in ("run", "clean", "equal", "whole", "consistent"):
        a, b = (veto[key+"_"+s]-base for s in ("nuclear", "chen"))
        print(key, "additional nuclear, chen, both, lost, new", len(a),len(b),len(a&b),
              len(plus-a-b),len((a|b)-plus))
        if plus-a-b:
            print("no longer excluded", *sorted(plus-a-b))
    print("additional nodes", *sorted(plus))
    names_only = set().union(*(veto[k] for k in ("agreed_nuclear", "agreed_chen", "plastid", "onekp",
                                                "run_nuclear", "run_chen")))
    print("drop divergent name links only, retained", len(majority-names_only),
          "restored", *sorted((base|plus)-names_only), "newly excluded", *sorted(names_only-base-plus))
    adjusted = set().union(*(veto[k] for k in ("agreed_nuclear", "agreed_chen", "plastid", "onekp",
                                              "consistent_nuclear", "consistent_chen")))
    print("drop divergent links on both projections, restored", *sorted((base|plus)-adjusted))
    print("newly excluded", *sorted(adjusted-base-plus))
    for study in ("nuclear", "chen"):
        for a in sorted(masks[study].keys() - masks["agreed_"+study].keys()):
            left_out = {s:t for s,t in masks[study].items() if a != s}
            _, states = compare(tree, studies[study], left_out)
            restored = [k for k in sorted(veto[study]-adjusted) if states.get(k) != "conflict"]
            if restored:
                print("one name pair omitted", a, masks[study][a], tree.title[a], *restored)
    probes = (*OTHERS, "run_nuclear", "run_chen")
    keep = majority - base - plus
    print("retained by number of shared projections", sorted(Counter(
        sum(results[p][1].get(k) == "shared" for p in probes) for k in keep).items()))
    keep.update(tree.tip)
    keep.add(tree.root)
    frozen = list(read(REF / "expanded.tsv.gz"))
    ids = {r["source"]: r["id"] for r in frozen}
    registry = {r["sample"]:r["id"] for r in read(REF / "registry4.tsv.gz")}
    assert len(ids) == len(frozen) == len(set(ids.values())) and ids.keys() == keep
    closest = {"": ""}
    for k in tree.order:
        closest[k] = k if k in keep else closest[tree.parent[k]]
    for row in frozen:
        k = row["source"]
        assert row["parent"] == ids.get(closest[tree.parent[k]], ""), k
        assert row["sample"] == (registry[tree.tip[k]] if k in tree.tip else ""), k
        if k in tree.tip:
            assert row["sample"] == ids[k]
    print("frozen nodes and parents OK", len(keep))
    if against:
        sys.path.insert(0, str(DATA.parent))
        from tibo.systematics.classify import Classification
        actual = Classification("kew4")
        for study, pairs in strict.items():
            tag = "kew4-" + study
            assert pairs == {r["wcvp"]:(r["left"], r["right"]) for r in actual.links if r["pair"] == tag}
        for study, pairs in edges.items():
            tag = "kew4-" + study
            assert pairs == {(r["left"], r["right"]):(r["runs"], r["both_exclusive"])
                             for r in actual.run_links if r["pair"] == tag}
        for probe in probes:
            mode = "runs" if probe.startswith("run_") else "strict"
            tag = "kew4-" + probe.split("_")[-1] + ("-runs" if mode == "runs" else "")
            row, = (r for r in actual.comparisons if r["pair"] == tag and r["mode"] == mode)
            assert results[probe][0] == tuple(row[f] for f in (
                "shared_tips","left_clusters","common","left_only","left_chains","right_chains"))
        for r in actual.decisions:
            node = r["node"]
            assert bool(r["retained"]) == (node in keep), node
            for probe in probes:
                assert r[probe] == results[probe][1].get(node, "unassessed"), (probe, node)
        assert actual.tibo.records.keys() == keep
        print("Classification('kew4') matches all six projections, pairs and contraction")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", action="store_true")
    audit(parser.parse_args().compare)

