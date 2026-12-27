"""G24: adjudicate complete membership disagreements with Kew release 4.0.

Use only public artifacts. The original tree defines the alternatives, never
the direction of a vote. Alternate identities, panel votes and collapsed
projections remain distinct. Protocol: docs/research/147-kew-protocol.md.
"""

import argparse
import gzip
import json
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path

from . import ROOT
from .challenge import (
    CELL,
    PROFILES,
    ROOT23,
    build_tree,
    iter_trials,
    outcome,
    read_transcript,
)
from .systematics import check_file, dump, ensure, rows, tsv
from .systematics.extent import _write
from .systematics.tree import Index

ARCHIVE = ROOT / "study/g24"
VERSION = "g20261227.24"
PUBLIC = ROOT / "site/data/kew4.json.gz"
SCOPE = (
    ("kew4", "all"),
    ("nuclear", "same_unit"),
    ("nuclear", "literal_runs"),
    ("chen", "same_unit"),
    ("onekp", "same_unit"),
)
F = (1 << 20475) - 1
REGIONS = ("x", "z", "y", "d")
VIEWS = ("working", "strict")


def bits(members):
    while members:
        tip = members & -members
        yield tip.bit_length()
        members ^= tip


def group_key(groups):
    values = [",".join(map(str, bits(m))) for m in groups[:3]]
    return sha256("|".join(values).encode("ascii")).hexdigest(), values


class Clades:
    """Integer membership masks indexed by preorder. A tip has a single bit."""

    def __init__(self, records):
        self.names, self.children, self.masks = [], [], []
        ids = set()
        seen = 0
        for i, (name, parent, tip) in enumerate(records):
            ensure(0 <= parent < i if i else parent == -1, "root or parent index")
            ensure(name and name not in ids, "repeated clade")
            ids.add(name)
            self.names.append(name)
            self.children.append([])
            mask = 0
            if tip:
                ensure(1 <= tip <= 20475, "tip range")
                mask = 1 << (tip - 1)
                ensure(not mask & seen, "duplicate tip")
                seen |= mask
            self.masks.append(mask)
            if i:
                self.children[parent].append(i)
        for i in reversed(range(len(self.names))):
            children = self.children[i]
            if children:
                ensure(len(children) >= 2 and not self.masks[i], "bad internal group")
                for j in children:
                    self.masks[i] |= self.masks[j]
            ensure(self.masks[i], "empty subtree")
        ensure(self.masks and self.masks[0] == seen, "root coverage")

    def rivals(self, group):
        """Prune B if disjoint or B is a subset of A. Descend when A is inside B."""
        ensure(not group & ~self.masks[0] and group and group != self.masks[0], "bad focal group")
        shared, opponents = "", []
        todo = [0]
        while todo:
            j = todo.pop()
            b = self.masks[j]
            x = b & group
            if x == group:
                if b == group:
                    shared = self.names[j]
                    continue
            elif not x or x == b:
                continue
            else:
                opponents.append((self.names[j], (x, group ^ x, b ^ x, self.masks[0] ^ (group | b))))
            todo.extend(reversed(self.children[j]))
        ensure(not (shared and opponents), "incompatible membership and crossing")
        return shared, opponents


def sources():
    def tree():
        with gzip.open(PUBLIC, "rt", encoding="utf-8") as f:
            data = json.load(f)
        for p, name, sample, *_ in data["rows"]:
            n = int(sample[4:]) if sample else 0
            ensure(not sample or sample == f"k4-s{n:05d}", "Kew sample ID")
            yield name, p, n

    source = Clades(tree())
    scaffold = list(rows(ROOT23 / "inputs/scaffold.tsv.gz"))
    ordinals = {r["node"]: i for i, r in enumerate(scaffold)}
    anchor = Clades(
        (r["node"], ordinals[r["parent"]] if r["parent"] else -1, int(r["left"] or 0)) for r in scaffold
    )
    ensure(source.masks[0] == anchor.masks[0] == F, "wrong universe")
    for i, r in enumerate(scaffold):
        if r["sample"]:
            ensure(r["sample"] == f"k4-s{anchor.masks[i].bit_length():05d}", "G10 sample ID")
    return source, anchor, ordinals, scaffold


def registrations(*, start=ROOT23, expected=(20475, 8123, 7272, 56, 383)):
    registers = {key: [] for key in SCOPE}
    for n in range(1, 20476):
        registers[SCOPE[0]].append(
            {"peer": "kew4", "policy": "all", "left": n, "right": n, "peer_sample": f"k4-s{n:05d}"}
        )
    for r in rows(start / "inputs/matching.tsv.gz"):
        key = r["peer"], r["policy"]
        if key in registers:
            registers[key].append(r)
    masks = {}
    for key, entries in registers.items():
        left, right = ({int(e[k]) for e in entries} for k in ("left", "right"))
        ensure(
            len(left) == len(right) == len(entries) and min(left) > 0 and max(left) <= 20475,
            "not one-to-one",
        )
        masks[key] = sum(1 << (n - 1) for n in left)
    ensure([m.bit_count() for m in masks.values()] == list(expected), "registry drift")
    return registers, masks


def prior_queries(*, start=ROOT23):
    lookup = defaultdict(list)
    for r, data in zip(
        rows(start / "inputs/comparisons.tsv.gz"), rows(start / "inputs/matrix.tsv.gz"), strict=True
    ):
        ensure(data["test"] == r["test"], "misaligned G23 matrix")
        key = r["peer"], r["policy"]
        if key in SCOPE and r["kind"] == "all":
            ensure(not data["exclude"], "G23 partial selection")
            signature = sha256("|".join(data[k] for k in REGIONS[:3]).encode("ascii")).hexdigest()
            lookup[*key, signature].append(r["test"])
    return lookup


def prepare(*, start=ROOT23, registration=None):
    source, anchor, ordinals, scaffold = sources()
    registers, masks = registration if registration is not None else registrations(start=start)
    prior = prior_queries(start=start)
    census, crossings, projections, matrix, queries = [], [], [], [], []
    seen, active = {}, set()
    candidates = [r for r in rows(start / "inputs/candidates.tsv.gz") if r["local"] == "1"]
    ensure(len(candidates) == 11963, "G23 local scope")
    for c in candidates:
        node, label = c["node"], c["id"]
        group = anchor.masks[ordinals[node]]
        ensure(scaffold[ordinals[node]]["id"] == label, "G10 label drift")
        same, opponents = source.rivals(group)
        census.append(
            {
                "node": node,
                "id": label,
                "size": group.bit_count(),
                "shared": same,
                "status": "shared" if same else "crossed" if opponents else "compatible",
                "rivals": len(opponents),
            }
        )
        for branch, regions in opponents:
            relation = {"node": node, "id": label, "branch": branch}
            for key, mask in masks.items():
                peer, policy = key
                projected = tuple(u & mask for u in regions)
                sig, strings = group_key(projected)
                sizes = {k: v.bit_count() for k, v in zip(REGIONS, projected, strict=True)}
                ensure(sum(sizes.values()) == len(registers[key]), "incomplete projection")
                if key == SCOPE[0]:
                    crossings.append(dict(**relation, **sizes, signature=sig))
                missing = "".join(k for k in REGIONS if not sizes[k])
                test = ""
                if not missing:
                    ref = (*key, sig)
                    test = "g24-" + sha256(("|".join(ref)).encode("ascii")).hexdigest()[:20]
                    if test not in seen:
                        seen[test] = (*key, *projected)
                        active.add(key)
                        queries.append(
                            dict(
                                test=test,
                                peer=peer,
                                policy=policy,
                                n=len(registers[key]),
                                **sizes,
                                signature=sig,
                                prior=",".join(prior.get(ref, [])),
                            )
                        )
                        matrix.append(
                            {
                                "test": test,
                                "x": strings[0],
                                "z": strings[1],
                                "y": strings[2],
                                "exclude": "",
                            }
                        )
                    ensure(seen[test] == (*key, *projected), "G24 query collision")
                projections.append(
                    dict(
                        node=node,
                        branch=branch,
                        peer=peer,
                        policy=policy,
                        **sizes,
                        missing=missing,
                        test=test,
                    )
                )
    return {
        "census": census,
        "crossings": crossings,
        "projections": projections,
        "comparisons": queries,
        "matrix": matrix,
        "matching": [r for k in SCOPE if k in active for r in registers[k]],
    }


def deliver(out, tables, verify=False):
    if not verify:
        out.mkdir(parents=True, exist_ok=False)
    info = {}
    for name, content in tables.items():
        p = out / (name if isinstance(content, str) else name + ".tsv.gz")
        raw = (content if isinstance(content, str) else tsv(content)).encode()
        ensure(raw, "empty product " + name)
        if verify:
            current = gzip.decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes()
            ensure(current == raw, "mismatch " + p.name)
        elif p.suffix == ".gz":
            _write(p, raw.decode())
        else:
            p.write_bytes(raw)
        info[p.name] = {"sha256": sha256(raw).hexdigest(), "bytes": len(raw)}
    manifest = out / "manifest.json"
    if verify:
        ensure(json.loads(manifest.read_text()) == info, "manifest mismatch")
    else:
        manifest.write_text(dump(info), encoding="utf-8")
    return info


def verdict(primary, secondary=None):
    if secondary is not None:
        return outcome(primary, secondary)
    return {
        "xz": "supports",
        "xy": "counter",
        "yz": "counter",
        "mixed": "unresolved",
        "single": "insufficient",
        "missing": "insufficient",
    }[primary]


def assess(inputs, evidence):
    from .challenge import index_evidence

    panels = index_evidence(evidence)
    for q in rows(inputs / "comparisons.tsv.gz"):
        for profile in PROFILES if q["peer"] == "nuclear" else ("main",):
            key = q["test"]
            left = panels.pop((key, profile, "left"))
            right = None if q["peer"] == "kew4" else panels.pop((key, profile, "right"))
            if q["peer"] == "nuclear":
                ensure(
                    all(left[f] == right[f] for f in ("usable", "n0", "n1")), "paired counts disagree"
                )

            def results(field, left=left, right=right):
                return verdict(left[field], right[field] if right else None)

            yield {
                "test": key,
                "peer": q["peer"],
                "policy": q["policy"],
                "profile": profile,
                "prior": q["prior"],
                "a": left["vote"],
                "b": right["vote"] if right else "",
                "a_loci": left["usable"],
                "b_loci": right["usable"] if right else "",
                "verdict": results("vote"),
                "first": results("half0"),
                "second": results("half1"),
            }
    ensure(not panels, "unused evidence")


def aggregate(states):
    """No anti-evidence is not the same as positive support."""
    if not states:
        return "unavailable"
    if "counter" in states:
        return "counter"
    if all(s == "supports" for s in states):
        return "supports"
    if "unavailable" in states:
        return "unavailable"
    if all(s == "insufficient" for s in states):
        return "insufficient"
    return "open"


def combine(full, paired):
    """No empty pair coverage can advance a crossed clade to the strict set."""
    if "counter" in (full, paired):
        return "counter"
    if full == paired == "supports":
        return "supports"
    if full == "unavailable" or paired == "unavailable":
        return "unavailable"
    if full == "insufficient" or paired == "insufficient":
        return "insufficient"
    return "open"


CODES = ("full", "unit", "runs", "chen", "onekp")


def opponents(inputs, tests):
    lookup = {(r["test"], r["profile"]): r for r in tests}
    ensure(len(lookup) == len(tests), "repeated result key")
    refs = defaultdict(dict)
    for r in rows(inputs / "projections.tsv.gz"):
        bundle = refs[r["node"], r["branch"]]
        key = r["peer"], r["policy"]
        ensure(key not in bundle and bool(r["test"]) != bool(r["missing"]), "projection test")
        bundle[key] = r["test"]
    for r in rows(inputs / "crossings.tsv.gz"):
        groups = refs.pop((r["node"], r["branch"]))
        ensure(set(groups) == set(SCOPE), "incomplete scope")
        keys = {label: groups[k] for label, k in zip(CODES, SCOPE, strict=True)}
        summary = {}
        for k in PROFILES:
            values = {}
            for label, q in keys.items():
                if q:
                    values[label] = lookup[q, k if label in ("unit", "runs") else "main"]
            for part in ("verdict", "first", "second") if k == "main" else ("verdict",):
                f = values["full"][part] if "full" in values else "unavailable"
                p = aggregate([v[part] for code, v in values.items() if code != "full"])
                field = k if part == "verdict" else part
                if field == "main":
                    summary["full_verdict"] = f
                    summary["paired_verdict"] = p
                summary[field] = combine(f, p)
        yield dict(node=r["node"], branch=r["branch"], **keys, **summary)
    ensure(not refs, "unaccounted projections")


def all_support(checks, field):
    return int(bool(checks) and all(r[field] == "supports" for r in checks))


def adjudicate(g23, cross, checks, fit):
    """One record per full G10 group, including groups outside the G24 panel."""
    status = cross["status"] if cross else "outside"
    n = len(checks)
    ensure(
        (status == "crossed") == bool(checks) and n == int(cross["rivals"] if cross else 0),
        "bad rival count",
    )
    ensure(not fit or fit["id"] == g23["id"], "G11 membership mismatch")
    if not cross:
        ensure(g23["working"] == "0" and g23["challenged"] == "0", "outside prior selection")
    stats = Counter(r["main"] for r in checks)
    working = bool(int(g23["working"])) and not stats["counter"]
    proof = status == "shared" or all_support(checks, "main")
    strict = working and g23["challenged"] == "1" and proof
    if not cross:
        reason = "outside"
    elif g23["working"] != "1":
        reason = "previous_counter"
    elif not working:
        reason = "kew_challenge_counter"
    elif status == "shared":
        reason = "shared"
    elif proof:
        reason = "all_supported"
    elif not checks or stats["unavailable"]:
        reason = "projection_gap"
    else:
        reason = "inconclusive"
    projected = sum(r["paired_verdict"] != "unavailable" for r in checks)
    runs = sum(bool(r["runs"]) for r in checks)
    return {
        "node": g23["node"],
        "id": g23["id"],
        "kew": status,
        "kew_shared": cross["shared"] if cross else "",
        "g23_working": g23["working"],
        "g23_strict": g23["challenged"],
        "other_cross": g23["crossed"],
        "rivals": n,
        "projected": projected,
        "runs": runs,
        "all_runs": int(n > 0 and runs == n),
        "full_support": sum(r["full_verdict"] == "supports" for r in checks),
        "full_counter": sum(r["full_verdict"] == "counter" for r in checks),
        "peer_counter": sum(r["paired_verdict"] == "counter" for r in checks),
        "supports": stats["supports"],
        "counter": stats["counter"],
        "open": stats["open"],
        "unmeasured": stats["insufficient"],
        "unavailable": stats["unavailable"],
        "main": aggregate([r["main"] for r in checks]) if n else "not_tested",
        "raw_mask": aggregate([r["raw_mask"] for r in checks]) if n else "not_tested",
        "raw": aggregate([r["raw"] for r in checks]) if n else "not_tested",
        "halves": int(bool(all_support(checks, "first") and all_support(checks, "second"))),
        "g11": fit["node"] if fit else "",
        "g11_pass": fit["locus_review"] if fit else "",
        "reason": reason,
        "working": int(working),
        "strict": int(strict),
    }


def products(inputs, evidence, *, start=ROOT23, edition=VERSION):
    tests = list(assess(inputs, evidence))
    reports = list(opponents(inputs, tests))
    by_node = defaultdict(list)
    for r in reports:
        by_node[r["node"]].append(r)
    fits = {r["previous"]: r for r in rows(ROOT / "study/g11/decisions.tsv.gz") if r["previous"]}
    census = {r["node"]: r for r in rows(inputs / "census.tsv.gz")}
    decisions = []
    for r in rows(start / "results/decisions.tsv.gz"):
        node = r["node"]
        decisions.append(adjudicate(r, census.pop(node, None), by_node.pop(node, []), fits.get(node)))
    ensure(not by_node and not census and len(decisions) == 20473, "scope mismatch")
    ensure(all(d["strict"] <= d["working"] <= int(d["g23_working"]) for d in decisions), "bad nesting")
    tree = Index(
        {"id": r["node"], "parent": r["parent"], "sample": r["sample"], "label": r["id"]}
        for r in rows(start / "inputs/scaffold.tsv.gz")
    )
    result = {"evidence": evidence, "comparisons": tests, "checks": reports, "decisions": decisions}
    counts = {}
    for view in VIEWS:
        subset = [r for r in decisions if r[view]]
        selected = build_tree(tree, {r["node"] for r in subset})
        result[view] = [selected.records[k] for k in selected.pre]
        result[view + ".nwk"] = selected.newick()
        counts[view] = {
            "nonroot": len(subset),
            "kew_cross": sum(r["kew"] == "crossed" for r in subset),
            "other_cross": sum(int(r["other_cross"]) for r in subset),
            "both": sum(r["kew"] == "crossed" and r["other_cross"] == "1" for r in subset),
            "root_fan": len(selected.children[selected.root]),
            "largest_fan": max(map(len, selected.children.values())),
        }
    crossed = [d for d in decisions if d["kew"] == "crossed"]
    stats = {
        "version": edition,
        "universe": 20475,
        "scope": dict(Counter(r["kew"] for r in decisions)),
        "full_pairs": len(reports),
        "published_alternatives": len({r["branch"] for r in reports}),
        "projections": {k: sum(bool(r[k]) for r in reports) for k in CODES},
        "queries": {
            k: dict(
                Counter(
                    r["verdict"]
                    for r in tests
                    if r["profile"] == "main" and (r["peer"], r["policy"]) == s
                )
            )
            for k, s in zip(CODES, SCOPE, strict=True)
        },
        "repeated": sum(bool(r["prior"]) and r["profile"] == "main" for r in tests),
        "by_crossing": dict(Counter(r["main"] for r in reports)),
        "by_candidate": dict(Counter(r["main"] for r in crossed)),
        "reasons": dict(Counter(r["reason"] for r in decisions)),
        "treatments": counts,
    }
    stats["total_panel_loci"] = sum(int(r["loci"]) for r in evidence)
    stats["usable_panel_loci"] = sum(int(r["usable"]) for r in evidence)
    stats["coverage"] = {
        "no_projected_rivals": sum(r["projected"] == 0 for r in crossed),
        "partial": sum(0 < r["projected"] < r["rivals"] for r in crossed),
        "all_projected": sum(r["projected"] == r["rivals"] for r in crossed),
        "all_full_support": sum(r["full_support"] == r["rivals"] for r in crossed),
        "strict_runs": sum(r["strict"] and r["all_runs"] for r in crossed),
        "strict_halves": sum(r["strict"] and r["halves"] for r in crossed),
        "strict_g11": sum(r["strict"] and r["g11_pass"] == "1" for r in crossed),
        "strict_both": sum(r["strict"] and r["halves"] and r["g11_pass"] == "1" for r in crossed),
    }
    result["summary.json"] = dump(stats)
    return result


def match_prior(inputs, results, cells=None, previous=None, *, start=ROOT23):
    """Check every earlier question with the same arms, including duplicate references."""
    links = {
        r["test"]: r["prior"].split(",") for r in rows(inputs / "comparisons.tsv.gz") if r["prior"]
    }

    def index(folder):
        return {(r["test"], r["profile"], r["side"]): r for r in rows(folder / "evidence.tsv.gz")}

    old = index(start / "results")
    cur = index(results)
    for test, refs in links.items():
        for prior in refs:
            for profile in PROFILES:
                for side in ("left", "right"):
                    a = dict(cur[test, profile, side], test=prior)
                    ensure(a == old[prior, profile, side], "reused summaries disagree")
    total = 0
    if previous:
        ensure(cells, "supply --cells along with --previous")

        def load(directory, ledger):
            m = json.loads((directory / "trials.json").read_text())
            ensure(m["inputs"] == check_file(ledger / "manifest.json"), "trial ledger mismatch")
            return m

        current, before = load(cells, inputs), load(previous, start / "inputs")
        ensure(current["panels"] == before["panels"], "mismatched panel data")

        def key(t):
            return tuple(t[v] for v in ("peer", "policy", "profile", "side"))

        by_key = {key(t): t for t in before["trials"]}
        for t in current["trials"]:
            ids = {j: links[k] for j, k in enumerate(t["tests"]) if k in links}
            if not ids:
                continue
            b = by_key[key(t)]
            ensure(t["loci"] == b["loci"] and t["side"] == "pair", "unaligned panels")
            positions = {k: i for i, k in enumerate(b["tests"])}
            data = read_transcript(cells, t)
            former = read_transcript(previous, b)
            for j, group in ids.items():
                for prior in group:
                    for i in range(len(t["loci"])):
                        a0 = 2 * CELL.size * (i * len(t["tests"]) + j)
                        b0 = 2 * CELL.size * (i * len(b["tests"]) + positions[prior])
                        ensure(
                            data[a0 : a0 + 2 * CELL.size] == former[b0 : b0 + 2 * CELL.size],
                            "reused cells disagree",
                        )
                        total += 2
    print(
        "Repeated tests",
        len(links),
        "earlier rows",
        sum(map(len, links.values())),
        "per-locus rows checked",
        total,
    )


def build(root, cells=None, verify=False, previous=None):
    inputs, results = root / "inputs", root / "results"
    if not verify:
        ensure(not root.exists(), "choose a new directory for a new edition")
        ensure(cells, "need full transcripts to build")
    deliver(inputs, prepare(), verify)
    evidence = list(iter_trials(inputs, cells)) if cells else list(rows(results / "evidence.tsv.gz"))
    # Aggregate in the exact same interchange representation on build and replay.
    evidence = [{k: str(v) for k, v in r.items()} for r in evidence]
    output = products(inputs, evidence)
    deliver(results, output, verify)
    match_prior(inputs, results, cells, previous)
    print(output["summary.json"], end="")


def find(root, target):
    def table(group, name):
        return rows(root / group / (name + ".tsv.gz"))

    hit = [r for r in table("results", "decisions") if target in (r["id"], r["node"])]
    if not hit:
        alt = {r["node"] for r in table("inputs", "crossings") if target == r["branch"]}
        hit = [
            r for r in table("results", "decisions") if r["node"] in alt or r["kew_shared"] == target
        ]
    ensure(hit, "supply a G10, TIBO or Kew group ID")
    nodes = {r["node"] for r in hit}
    pairs = [r for r in table("inputs", "projections") if r["node"] in nodes]
    tests = {r["test"] for r in pairs if r["test"]}
    return {
        "version": VERSION,
        "decisions": hit,
        "projections": pairs,
        "rivals": [r for r in table("results", "checks") if r["node"] in nodes],
        "evidence": [r for r in table("results", "evidence") if r["test"] in tests],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ID", nargs="?")
    parser.add_argument("--root", type=Path, default=ARCHIVE)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument("--prepare", type=Path, metavar="NEW_INPUTS")
    actions.add_argument("--build", type=Path, metavar="NEW_EDITION")
    actions.add_argument("--verify", action="store_true")
    parser.add_argument("--cells", type=Path, help="G24 transcript directory")
    parser.add_argument("--previous", type=Path, help="also compare G23 transcripts")
    args = parser.parse_args()
    if args.prepare:
        print(dump(deliver(args.prepare, prepare())))
    elif args.build or args.verify:
        build(args.build or args.root, args.cells, args.verify, args.previous)
    elif args.ID:
        print(dump(find(args.root, args.ID)), end="")
    else:
        parser.print_help()


if __name__ == "__main__":
    main()
