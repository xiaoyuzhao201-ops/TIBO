"""Fixed-pair endpoint sensitivity for G4 or G5 (--ena). No inference or re-pairing."""
import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import io
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
FILE = ROOT / "data/reference/influence.tsv"
ENA_FILE = ROOT / "data/registry/influence.tsv"


def conflicts(inside, clusters):
    """Yield all three disjoint nonempty regions of every crossing."""
    for other in clusters:
        if not inside.isdisjoint(other) and not (inside <= other or other <= inside):
            yield (inside & other, inside - other, other - inside)


def singles(clauses):
    """Every allowed one-point mask, intersecting constraints from ALL trees."""
    result = None
    for regions in clauses:
        candidates = {next(iter(r)) for r in regions if len(r) == 1}
        result = candidates if result is None else result & candidates
    if result is None:
        raise ValueError("requires at least one crossing")
    return result


def testable(mask, checks):
    """Originally opposing comparisons must retain >=2 members and >=1 outsider."""
    return all(len(inside) - len(mask & inside) >= 2 and not outside <= mask
               for inside, outside in checks)


def minimum(clauses, checks=()):
    """One exact optimum or None. A branch removes a whole crossing region."""
    # Fixed pairing means restrictions cannot create new crossings. A feasible
    # superset must empty some region of each remaining crossing.
    ordered = sorted(clauses, key=lambda c: min(map(len, c)), reverse=True)

    @lru_cache(maxsize=None)
    def solve(mask):
        if not testable(mask, checks):
            return None
        for regions in ordered:
            if any(r <= mask for r in regions):
                continue
            best = None
            for region in sorted(regions, key=len):
                candidate = mask | region
                if best is not None and len(candidate) >= len(best):
                    continue
                result = solve(candidate)
                if result is not None and (best is None or len(result) < len(best)):
                    best = result
            return best
        return mask

    result = solve(frozenset())
    solve.cache_clear()
    return result


def labels(items):
    return ",".join(sorted(items))


def binary_distances(inside, universe, groups):
    """Independent minima for one resolved reference by cluster symmetric difference."""
    free = min(len(inside)-1, len(universe)-len(inside))
    strict = None
    for group in groups:
        n = len(group & inside)
        distance = len(inside)+len(group)-2*n
        free = min(free,distance)
        if n >= 2 and len(inside)+len(group)-n < len(universe):
            strict = distance if strict is None else min(strict,distance)
    return free, strict


def audit(ena=False):
    sys.path.insert(0, str(ROOT))
    if ena:
        from tibo.systematics.registry import Registered, registered_inputs
        args = registered_inputs()
        g = Registered(*args)
    else:
        from tibo.systematics.materials import Materials, inputs
        args = inputs()
        g = Materials(*args)
    trees, keys = args[:2]
    g.verify()
    base = trees["kew4"]
    # Encode ALL peer leaves in the same namespace (Kew IDs). Collapse
    # duplicate clusters caused by unmatched leaves, preserve their paths.
    comparisons = {}
    uses = defaultdict(list)
    for s, pairs in g.links.items():
        back = {b:a for a,b in pairs.items()}
        if len(back) != len(pairs):
            raise ValueError("non-injective projection")
        groups = defaultdict(list)
        tree = trees[s]
        for k in tree.pre:
            if tree.children[k]:
                group = frozenset(back[v] for v in tree.descendants(k) if v in back)
                if 1 < len(group) < len(pairs):
                    groups[group].append(k)
        comparisons[s] = frozenset(pairs), groups
        if len(groups) != len(pairs)-2:
            raise ValueError("induced comparison not fully resolved")
        for a,b in pairs.items():
            uses[a].append((s,labels(keys["kew4"][a] & keys[s][b])))
    expected = {(r["node"],r["peer"]):r["crossings"] for r in g.projections if r["crossings"]}
    for row in g.decisions:
        if row["decision"] != "identifier_conflict":
            continue
        k = row["node"]
        raw = frozenset(base.descendants(k))
        clauses, checks, peers, matched, counts = [], [], [], [], []
        for s,(universe, groups) in comparisons.items():
            x = raw & universe
            parts = list(conflicts(x, groups))
            if len(parts) != expected.get((k,s),0):
                raise ValueError("incomplete crossing set: " + k + "/" + s)
            if parts:
                peers.append(s)
                checks.append((x,universe-x))
                matched.append(str(len(x)))
                counts.append(str(len(parts)))
                clauses.extend(parts)
        one = singles(clauses)
        preserved = {x for x in one if testable({x},checks)}
        trivial = one - preserved
        optimum = minimum(clauses)
        informative = minimum(clauses, checks)
        if len(peers) == 1:
            distances = binary_distances(checks[0][0], *comparisons[peers[0]])
            if distances != (len(optimum), None if informative is None else len(informative)):
                raise ValueError("symmetric difference minima disagree: " + k)
        if bool(one) != (len(optimum)==1) or bool(preserved) != (informative is not None and len(informative)==1):
            raise ValueError("optimum disagrees with single masks")
        # Directly restrict both sets in all comparisons, including those
        # initially unopposed. Check every output witness without re-pairing.
        masks = [frozenset([x]) for x in sorted(one)] + [optimum]
        if informative is not None:
            masks.append(informative)
        for mask in set(masks):
            for s,(u,groups) in comparisons.items():
                x = (raw & u) - mask
                # Restriction to a binary tree yields exactly its surviving
                # nontrivial clusters. Trivial projections cannot cross.
                if 1 < len(x) < len(u)-len(u & mask) and not any(
                        len(y)-len(y & mask)==len(x) and x<=y for y in groups):
                    raise ValueError(f"witness fails: {k}/{s}")
        yield dict(node=k,id=row["id"],q1=row["q1"],kew_tips=len(raw),peer=",".join(peers),
                   matched=",".join(matched),crossings=",".join(counts),
                   single_all=labels(one),single_testable=labels(preserved),single_trivial=labels(trivial),
                   single_outside=labels(one-raw),
                   single_links=";".join(x+"="+",".join(s+":"+v for s,v in uses[x]) for x in sorted(one)),
                   min_mask=len(optimum),min_example=labels(optimum),
                   min_testable="NA" if informative is None else len(informative),
                   testable_example="" if informative is None else labels(informative))


def main(write, ena=False):
    path = ENA_FILE if ena else FILE
    records = list(audit(ena))
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer,delimiter="\t",fieldnames=list(records[0]),lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    payload = buffer.getvalue().encode()
    if write:
        path.write_bytes(payload)
    elif path.read_bytes() != payload:
        raise SystemExit("published influence table differs")
    print("branches", len(records), "crossings",
          sum(sum(map(int,r["crossings"].split(","))) for r in records))
    for col in ("single_all","single_testable","single_trivial","single_outside"):
        freq = Counter(x for r in records for x in r[col].split(",") if x)
        print(col, "branches, distinct tips, links",sum(bool(r[col]) for r in records),len(freq),sum(freq.values()))
        print("most frequent",freq.most_common(6))
    for col in ("min_mask","min_testable"):
        print(col,Counter(r[col] for r in records))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the frozen TSV instead of verifying")
    parser.add_argument("--ena", action="store_true", help="use G5 and data/registry/influence.tsv")
    options = parser.parse_args()
    main(options.write,options.ena)

