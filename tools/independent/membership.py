"""Check publication linkages, all G23 crossing regions and G11 branch identities.

This is an independent audit. No TIBO modules are imported.
Usage from repository root:
  python3 -IB tools/independent/membership.py --g11 proofs/G11 --out scratch/focus.tsv
"""

import argparse
import csv
import gzip
import hashlib
import json
import re
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path


def require(value, details):
    if not value:
        raise ValueError(details)


def rows(file):
    p = Path(file)
    with gzip.open(p, "rt", encoding="utf-8") if p.suffix == ".gz" else p.open(encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def digest(group):
    return "tbc" + hashlib.sha256("\0".join(sorted(group)).encode("ascii")).hexdigest()[:20]


class Topology:
    def __init__(self, path):
        parent = {}
        children = defaultdict(list)
        labels = {}
        for r in rows(path):
            k = r.get("node", r.get("id", None))
            p = r["parent"]
            require(k and k not in parent and (not p or p in parent), "ordered topology")
            parent[k] = p
            children[p].append(k)
            labels[k] = r["sample"]
        self.parent = parent
        self.children = children
        (self.root,) = children[""]
        self.labels = labels
        self.members = {}
        self.tips = []
        self.index = {}
        for k in reversed(parent):
            if labels[k]:
                s = labels[k]
                require(not children[k] and s not in self.index, "repeated tip")
                self.tips.append(s)
                self.index[s] = k
                self.members[k] = (s,)
            else:
                require(len(children[k]) >= 2, "internal degree")
                self.members[k] = tuple(x for c in children[k] for x in self.members[c])
        self.tips.reverse()
        require(tuple(self.tips) == self.members[self.root], "input order")

    def projected(self, pairs):
        # Accumulate ancestor counts from the selected leaves. This avoids using
        # TIBO's tree constructor, split index or projected clade signatures.
        rev = {v: k for k, v in pairs.items()}
        require(len(rev) == len(pairs) and rev.keys() <= self.index.keys(), "projection domain")
        available = Counter()
        for s in rev:
            p = self.parent[self.index[s]]
            while p:
                available[p] += 1
                p = self.parent[p]

        def inspect(group):
            if len(group) <= 1 or len(group) == len(rev):
                return "unassessed", {}
            totals = Counter()
            for s in group:
                p = self.parent[self.index[pairs[s]]]
                while p:
                    totals[p] += 1
                    p = self.parent[p]
            chains = defaultdict(set)
            same = False
            for p, n in totals.items():
                if n == available[p] == len(group):
                    same = True
                if n < available[p] and n < len(group):
                    other = frozenset(rev[s] for s in self.members[p] if s in rev)
                    require(other & group and other - group and group - other, "crossing")
                    chains[other].add(p)
            require(not (same and chains), "incompatible exact match")
            return "shared" if same else "conflict" if chains else "compatible", chains

        return inspect

    def neighbourhood(self, k):
        l, r = self.children[k]
        p = self.parent[k]
        (other,) = set(self.children[p]) - {k}
        return frozenset([frozenset(self.members[l]), frozenset(self.members[r])]), frozenset(
            self.members[other]
        )


def unique_pairs(a, b, strict):
    # Reject endpoints with more than one compatible record, even if exactly
    # one could survive the complete-set restriction.
    by_id = defaultdict(list)
    for r, entries in b.items():
        for e in entries:
            by_id[e].append(r)
    edges = {(l, r) for l, entries in a.items() for e in entries for r in by_id[e]}
    nl = Counter(l for l, r in edges)
    nr = Counter(r for l, r in edges)
    return {l: r for l, r in edges if nl[l] == nr[r] == 1 and (not strict or a[l] == b[r])}


def source_links(studies, files):
    metadata = {
        s: {r["sample"]: r for r in rows(f.with_name(s + "_samples.tsv.gz"))} for s, f in files.items()
    }
    old = {}
    for r in rows("data/registry/ena.tsv"):
        sec = r["secondary_sample_accession"]
        for name in ("run_accession", "sample_accession", "secondary_sample_accession"):
            require(sec and r[name] and r[name] not in old, "legacy identity")
            old[r[name]] = sec
    labels = {
        s[4:]: r["accession"].split(",")
        for s, r in metadata["onekp"].items()
        if re.fullmatch("1kp-[A-Z]{4}", s)
    }
    freq = Counter(e for entries in labels.values() for e in entries)
    for k, v in labels.items():
        if len(v) == 1 and freq[v[0]] == 1:
            old[k] = v[0]
    candidates = defaultdict(set)
    secondary = defaultdict(set)
    for f in (
        "data/registry/ena.tsv",
        "data/registrations/registrations.tsv.gz",
        "data/registrations/additional.tsv.gz",
        "data/registrations/direct.tsv",
    ):
        for r in rows(f):
            primary, sec, run = (
                r["sample_accession"],
                r["secondary_sample_accession"],
                r.get("run_accession", ""),
            )
            if primary:
                for code in (sec, run, primary):
                    if code:
                        candidates[code].add(primary)
            if sec and run:
                secondary[run].add(sec)
    blocked = set()
    for run, options in secondary.items():
        if len(options) > 1:
            blocked.add(run)
        for code in options:
            candidates[run].update(candidates[code])
    for r in rows("data/registrations/assemblies.tsv"):
        if r["biosample"] and r["status"] != "suppressed":
            candidates[r["accession"]].add(r["biosample"])
    expanded = {k: next(iter(v)) for k, v in candidates.items() if len(v) == 1 and k not in blocked}
    raw, legacy, updated = [{s: {} for s in studies} for _ in range(3)]
    for s, entries in metadata.items():
        for tip, r in entries.items():
            accession = r.get("accession", "")
            value = accession or r.get("data_source", "").lstrip("$")
            if s == "onekp":
                tokens = {tip[4:]} if tip[4:] in labels else set()
            elif re.fullmatch(r"[EDS]RR\d+(_[EDS]RR\d+)*", value):
                tokens = set(value.split("_"))
            elif (
                r.get("source", "").lower() == "onekp" and re.fullmatch("[A-Z]{4}", value)
            ) or re.fullmatch(r"GC[FA]_\d{9}\.\d+", value):
                tokens = {value}
            else:
                tokens = set()
            raw[s][tip] = tokens
            prior = {old.get(k, k) for k in tokens}
            if (
                not prior
                and accession in old
                and re.fullmatch(r"(?:SAM(?:N|D|EA)|[DES]RS)\d+", accession)
            ):
                prior = {old[accession]}
            legacy[s][tip] = prior
            direct = prior or (
                {accession} if re.fullmatch(r"(?:SAM(?:N|D|EA)|[DES]RS)\d+", accession) else set()
            )
            updated[s][tip] = {expanded.get(k, k) for k in direct}
    strict = {}
    for stage, source, extent in [
        ("legacy", legacy, "data/extent"),
        ("expanded", updated, "data/registrations/expanded/extent"),
    ]:
        units = list(rows(Path(extent) / "units.tsv.gz"))
        adj = defaultdict(set)
        for s, t in combinations(studies, 2):
            for x, y in unique_pairs(source[s], source[t], True).items():
                adj[s, x].add((t, y))
                adj[t, y].add((s, x))
        seen = set()
        for r in units:
            group = frozenset((s, r[s]) for s in studies if r[s])
            require(not group & seen, "repeated unit")
            seen.update(group)
            for k in group:
                clique = all(adj[v] == (adj[k] | {k}) - {v} for v in adj[k]) and len(
                    {x for x, y in adj[k]}
                ) == len(adj[k])
                require(group == ({k} | adj[k] if clique else {k}), ("unit mismatch", stage, k))
        require(seen == {(s, x) for s in studies for x in source[s]}, "missing unit")
        strict[stage] = {s: {r["kew4"]: r[s] for r in units if r["kew4"] and r[s]} for s in studies[1:]}
    literal = unique_pairs(raw["kew4"], raw["nuclear"], True)
    ident = {
        s: t
        for s, t in literal.items()
        if strict["expanded"]["nuclear"].get(s) == t
        and all(re.fullmatch(r"[DES]RR\d+", v) for v in raw["kew4"][s])
    }
    pairs = {}
    for s in studies[1:]:
        pairs[s, "overlap"] = unique_pairs(updated["kew4"], updated[s], False)
        pairs[s, "same_unit"] = strict["expanded"][s]
        pairs[s, "legacy"] = unique_pairs(legacy["kew4"], legacy[s], False)
    pairs["nuclear", "literal_runs"] = ident
    print("Registration counts:", {s + "-" + k: len(p) for (s, k), p in pairs.items()})
    print("Legacy original four-side counts:", {s: len(p) for s, p in strict["legacy"].items()})
    return pairs, strict, metadata


def sources():
    studies = ("kew4", "nuclear", "chen", "onekp")
    paths = {s: Path("data/kew4" if s == "kew4" else "data/genetic") / (s + ".tsv.gz") for s in studies}
    topologies = {s: Topology(path) for s, path in paths.items()}
    pairs, strict, metadata = source_links(studies, paths)
    for s, t in topologies.items():
        require(set(t.tips) == set(metadata[s]), "tip roster")
    require(topologies["kew4"].tips == [f"k4-s{k:05}" for k in range(1, 20476)], "anchor ordinals")
    return topologies, pairs, strict, metadata


def ids(tree, register):
    return {k: digest(register[s] for s in tree.members[k]) for k in tree.parent if not tree.labels[k]}


def matrix_check(topos, pairs, earlier, current, cand, measures):
    I = Path("study/g23/inputs")
    anchor = topos["kew4"]
    listed = defaultdict(dict)
    for r in rows(I / "matching.tsv.gz"):
        key = r["peer"], r["policy"]
        x = anchor.tips[int(r["left"]) - 1]
        y = topos[key[0]].tips[int(r["right"]) - 1]
        require(y == r["peer_sample"] and x not in listed[key], "numeric label")
        listed[key][x] = y
    require(listed == {k: v for k, v in pairs.items() if k[1] != "legacy"}, "material correspondence")
    cols = ("x", "z", "y", "exclude")
    arms = {
        r["test"]: tuple(frozenset(anchor.tips[int(z) - 1] for z in r[k].split(",") if z) for k in cols)
        for r in rows(I / "matrix.tsv.gz")
    }
    bykey = defaultdict(list)
    for r in rows(I / "comparisons.tsv.gz"):
        bykey[r["peer"], r["policy"], r["node"]].append(r)
    witness = {
        (r["peer"], r["policy"], r["node"]): r
        for r in rows("docs/research/145-disagreements.tsv")
        if r["status"] == "conflict"
    }
    tests = Counter()
    primary = Counter()
    for (s, rule), links in pairs.items():
        tree, ledger = (current, measures) if rule == "legacy" else (earlier, cand)
        check = topos[s].projected(links)
        U = frozenset(links)
        for k, r in ledger.items():
            if rule not in ("legacy", "overlap") and r["local"] == "0":
                continue
            A = U.intersection(tree.members[k])
            state, conflicts = check(A)
            if rule in ("legacy", "overlap"):
                require(state == r["tree_" + s], ("tree position", k, s, state, r["tree_" + s]))
                if rule == "legacy" or r["local"] == "0":
                    continue
            key = s, rule, k
            covered = set()
            for b in bykey.pop(key, []):
                x, z, y, omit = arms.pop(b["test"])
                if b["kind"] == "three":
                    v = witness.pop(key)
                    require(
                        [x, z, y] == [frozenset([v["sample_" + arm]]) for arm in cols[:3]], "witness"
                    )
                    require(
                        b["witness"] == v["branch"] and b["witness"] in b["projected"].split(","),
                        "witness branch",
                    )
                    (B,) = [B for B, ch in conflicts.items() if b["witness"] in ch]
                    require(
                        omit == A.union(B) - x - z - y and x <= A & B and z <= A - B and y <= B - A,
                        "witness regions",
                    )
                else:
                    B = x | y
                    require(
                        x | z == A
                        and x == A & B
                        and z == A - B
                        and y == B - A
                        and not omit
                        and B not in covered,
                        "arm identity",
                    )
                    covered.add(B)
                    if rule != "overlap":
                        primary[s, rule] += 1
                require(
                    set(b["projected"].split(",")) == conflicts[B] and b["branch"] in conflicts[B],
                    "collapsed path",
                )
                require(int(b["n"]) == len(U) and int(b["d"]) == len(U - A - B), "quartet denominator")
                require(
                    [len(v) for v in (x, z, y)] == [int(b[label]) for label in cols[:3]],
                    "regional sizes",
                )
                tests[b["kind"]] += 1
            require(set(conflicts) == covered, ("missing or excess rivals", key))
    require(not witness and not arms and not bykey, "uncovered matrix")
    print("All crossings and witnesses:", dict(tests))
    print("Primary tests:", dict(primary))


def branch_review(path, topos, pairs, strict, metadata, earlier, current, cand, measures):
    K = "nuclear"
    cols = ("z24", "z24retained", "z24cut", "z24raw")
    controls = {r["node"]: r for r in rows("study/g23/controls.tsv")}
    direct = {r["node"]: r for r in rows("study/g23/results/decisions.tsv.gz")}
    past = {r["node"]: r for r in rows("study/g11/decisions.tsv.gz")}
    focus = {k for k, c in controls.items() if c["prior_genetic"] == "1" and c["main"] == "supports"}
    original = topos["kew4"].projected({s: s for s in topos["kew4"].tips})
    peer = {rule: topos[K].projected(p) for (s, rule), p in pairs.items() if s == K}
    prior_link = {r["previous"]: r for r in rows("study/g11/comparison.tsv")}
    by_group = {frozenset(current.members[k]): k for k in past}
    tests = defaultdict(list)
    panels = {
        (r["test"], r["side"]): r
        for r in rows("study/g23/results/evidence.tsv.gz")
        if r["profile"] == "main"
    }
    for c in rows("study/g23/results/comparisons.tsv.gz"):
        if c["node"] in focus and c["primary"] == "1":
            require(c["peer"] == K, "unexpected source among 31")
            tests[c["node"]].append(c)
    sets = defaultdict(set)
    out = []
    for k in sorted(focus):
        group = frozenset(earlier.members[k])
        j = by_group.get(group, "")
        links = prior_link[k]
        require(
            j == links["node"] and direct[k]["challenged"] == "1" and links["g23"] == "supports",
            "membership match",
        )
        old = past.get(j, {})
        g = measures.get(j, {})
        if j:
            require(old["previous"] == k and old["id"] == cand[k]["id"], "clade ID")
        check_halves = all(c["first"] == c["second"] == "supports" for c in tests[k])
        check_locus = old.get("locus_review") == "1"
        check_original = old.get("original_rule") == "1"
        require(
            check_halves == (links["g23_halves"] == "supports")
            and check_locus == (links["locus_review"] == "1")
            and check_original == (links["original_rule"] == "1"),
            "cross-reference",
        )
        for field, yes in [
            ("all", True),
            ("present", j),
            ("locus", check_locus),
            ("halves", check_halves),
            ("both", check_locus and check_halves),
        ]:
            if yes:
                sets[field].add(k)
        states = {}
        B = {}
        for rule, f in peer.items():
            state, chains = f(group & pairs[K, rule].keys())
            states[rule] = state
            B[rule] = set().union(*chains.values())
        status, rivals = original(group)
        bA = earlier.neighbourhood(k)
        bB = current.neighbourhood(j) if j else (None, None)
        same_sides = bA == bB
        both = check_halves and check_locus
        nunit = sum(c["policy"] == "same_unit" for c in tests[k])
        nruns = sum(c["policy"] == "literal_runs" for c in tests[k])
        lines = [panels[c["test"], s] for c in tests[k] for s in ("left", "right")]
        out.append(
            {
                "node": k,
                "id": cand[k]["id"],
                "g11": j,
                "halves": int(check_halves),
                "locus": int(check_locus),
                "both": int(both),
                "original": int(check_original),
                "g11_confirmation": old.get("corroborating", ""),
                "z24_main": g.get("z24", ""),
                "z24_peer_all": int(all(g.get(c) == "ab" for c in cols)),
                "g11_train0": g.get("train0", ""),
                "g11_train1": g.get("train1", ""),
                "children_match": int(bA[0] == bB[0]) if j else "",
                "sister_match": int(bA[1] == bB[1]) if j else "",
                "same_neighbourhood": int(same_sides) if j else "",
                "kew4": status,
                "kew4_rivals": len(rivals),
                "g11_peer_topology": states["legacy"],
                "g23_peer_topology": states["overlap"],
                "g23_same_unit": states["same_unit"],
                "g23_same_runs": states["literal_runs"],
                "original_pairs": len(group & strict["legacy"][K].keys()),
                "expanded_pairs": len(group & strict["expanded"][K].keys()),
                "nunit": nunit,
                "nruns": nruns,
                "shared_rivals": len(B["same_unit"] & B["literal_runs"]),
                "min_loci": min(int(c["usable"]) for c in lines),
                "min_half_loci": min(int(c[h]) for c in lines for h in ("n0", "n1")),
                "min_xz": min(float(c["min_xz"]) for c in lines),
                "peer_component": controls[k]["by_branch"],
                "material_component": controls[k]["by_material"],
            }
        )
    with path.open("w", encoding="utf-8") as f:
        w = csv.DictWriter(f, list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    for k in ("all", "present", "locus", "halves", "both"):
        selected = [r for r in out if r["node"] in sets[k]]
        sums = {
            v: sum(int(r[v] or 0) for r in selected)
            for v in (
                "original",
                "z24_peer_all",
                "children_match",
                "sister_match",
                "same_neighbourhood",
                "nunit",
                "nruns",
                "shared_rivals",
            )
        }
        values = {
            v: dict(Counter(r[v] for r in selected))
            for v in ("kew4", "g11_peer_topology", "g23_same_runs")
        }
        minimums = {v: min(r[v] for r in selected) for v in ("min_loci", "min_half_loci", "min_xz")}
        clusters = {v: len({r[v] for r in selected}) for v in ("peer_component", "material_component")}
        print(k, len(selected), json.dumps({**sums, **values, **minimums, **clusters}, sort_keys=True))


def review(g11, out):
    topologies, pairs, strict, metadata = sources()
    earlier = Topology("data/inference/scores/candidate.tsv.gz")
    current = Topology(g11 / "scores/candidate.tsv.gz")
    originals = {r["sample"]: r["id"] for r in rows("data/reference/registry4.tsv.gz")}
    ledger = {r["node"]: r for r in rows("study/g23/inputs/candidates.tsv.gz")}
    measures = {r["node"]: r for r in rows("study/g11/measurements.tsv.gz")}
    for tree, rec, source in (
        (earlier, ledger, "study/g23/inputs/scaffold.tsv.gz"),
        (current, measures, "study/g11/tree.tsv.gz"),
    ):
        require(
            len(originals) == len(tree.tips) == 20475 and set(originals) == set(tree.tips), "anchor set"
        )
        stable = ids(tree, originals)
        require(
            set(stable) == set(rec) | {tree.root} and len(set(stable.values())) == len(stable),
            "clade identity",
        )
        for k, r in rec.items():
            require(
                r["id"] == stable[k] and len(tree.members[k]) == int(r["samples"]),
                "incorrect descendants",
            )
            if "split" in r:
                mask = sum(1 << (int(s[4:]) - 1) for s in tree.members[k])
                require(
                    hashlib.sha256(mask.to_bytes(2560, "little")).hexdigest() == r["split"],
                    "binary membership",
                )
        saved = Topology(source)
        require(tree.labels == saved.labels and tree.parent == saved.parent, "altered public tree")
        if tree is earlier:
            for r in rows(source):
                require(
                    r["id"] == (originals[r["sample"]] if r["sample"] else stable[r["node"]]), "Kew ID"
                )
                if r["sample"]:
                    require(int(r["left"]) == int(r["sample"][4:]), "Kew tip number")
    matrix_check(topologies, pairs, earlier, current, ledger, measures)
    branch_review(out, topologies, pairs, strict, metadata, earlier, current, ledger, measures)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--g11", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    a = parser.parse_args()
    review(a.g11, a.out)
