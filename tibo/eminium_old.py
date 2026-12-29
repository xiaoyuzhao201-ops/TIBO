"""G63. A run-registered historical control for an Eminium conflict. Released trees only."""

import argparse
import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from pathlib import Path

from .benchmark import deliver
from .early_decisions import source
from .early_kew import GENES, LABEL, RUN, originals, registered
from .historical_sources import DOMAINS
from .published_panels import numerical
from .quartet_rows import integers, leaves, parse_published, prune
from .seagrass_reference import CATALOG, STUDY
from .systematics import check_file, dump, ensure, rows

HOME = STUDY / "g63"
COUNT = HOME / "counts"
VERSION = "g20261227.63"
IDENTITY = STUDY / "older_kew/identity"
PROBE = "ERR7618832"
OTHER = "YMES"
OLD_T = "ERR2040757"
E = 22006
T = 253
X = frozenset((255, 260, 261, 262))
Y = frozenset((231, 232))
CODE = re.compile(r"(?<![a-zA-Z0-9])YMES(?![a-zA-Z0-9])")
COLORS = "ABCU"
JOINT = tuple(x + y for x in COLORS for y in COLORS)


def mapping(records):
    archived = {r["path"]: r for r in rows(STUDY / "maundia/sources.tsv")}
    register = records / "k2.1-sequence_manifest.txt"
    reference = records / "k2.1.tree"
    for p in (register, reference):
        ensure(check_file(p) == archived[p.name]["sha256"], "historical Kew source mismatch")
    with register.open(encoding="utf-8-sig", newline="") as f:
        notes = list(csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE))
    ids = [n["Sequence_ID"].strip() for n in notes]
    occupancy = Counter(x for q in ids for x in RUN.findall(q) + CODE.findall(q))
    codebook = {
        r["identifier"]: r
        for r in rows(IDENTITY / "audit.tsv.gz")
        if r["version"] == "2.1" and r["identifier"] in (PROBE, OTHER)
    }
    extra = {}
    tips = LABEL.findall(reference.read_text(encoding="utf-8-sig"))
    for code, num, repo, kind, i in (
        (PROBE, 3250, "INSDC", "Read", E),
        (OTHER, 9399, "oneKP", "Transcript", T),
    ):
        q = codebook[code]
        physical = [x for x in tips if code in RUN.findall(x) + CODE.findall(x)]
        ensure(
            len(physical) == 1
            and physical[0].endswith("_" + code)
            and sha256(physical[0].encode()).hexdigest() == q["leaf_sha256"],
            "Kew terminal identity",
        )
        ensure(
            ids[num - 1] == code
            and occupancy[code] == 1
            and q["row"] == str(num)
            and q["terminal"] == "unique"
            and q["reused"] == q["duplicate_set"] == q["correction_list"] == "0"
            and (notes[num - 1]["Repository_name"], notes[num - 1]["Sequence_type"])
            == (repo, kind),
            "wrong 2.1 occurrence",
        )
        extra[code] = i, q["leaf_sha256"]
    ensure(occupancy[OLD_T] == 0, "a newly available literal run requires another design")
    index = {r[0]: r for r in json.loads(gzip.decompress(CATALOG.read_bytes()))["rows"]}
    candidates = {r["record"]: r for r in rows(STUDY / "voucher2/incidence.tsv.gz")}
    units = {
        r["unit"]: r["records"].split(",")
        for r in rows(source(STUDY / "g28/results", "units.tsv.gz"))
    }
    e = "tbubbdab3d5f01568cf441b"
    t = "tbuf8473715781a38cf67ec"
    targets = []
    for rec, num, member, code in (
        ("tbm002004", 9131, e, PROBE),
        ("tbm005792", 9134, t, OLD_T),
        ("tbm015165", 253, t, OLD_T),
        ("tbm014877", 584, t, "ERS1829819"),
    ):
        row = index[rec]
        old = candidates[rec]
        ensure(
            rec in units[member]
            and old["tip"] == str(num)
            and row[10] == code
            and (row[1], row[3]) == (old["sample"], old["study"]),
            "target registration mismatch",
        )
        if rec == "tbm014877":
            ensure(row[1] == "1kp-YMES", "wrong non-run proxy")
        targets.append(
            dict(
                record=rec,
                unit=member,
                study=row[3],
                sample=row[1],
                tip=num,
                source=code,
                code=OTHER if row[1] == "1kp-YMES" else "",
                k21={"ERR7618832": 3250, "ERS1829819": 9399}.get(code, ""),
            )
        )
    z = {
        int(r["right"]): int(r["left"])
        for r in rows(source(DOMAINS, "matching.tsv.gz"))
        if r["policy"] == "literal_runs" and r["peer"] == "nuclear"
    }
    o = registered()["2.1"]
    correction = {
        int(r["left"])
        for r in rows(IDENTITY / "accepted.tsv.gz")
        if r["version"] == "2.1" and r["correction_list"] == "1"
    }
    literal = {i for i, h in o.values()} & set(z.values())
    ensure(
        len(z) == len(set(z.values())) == 7273
        and 9131 not in z
        and z[9134] == T
        and literal & set(range(231, 264)) == X | Y
        and len(literal) == 5819
        and len(correction) == 37
        and correction <= literal - X - Y,
        "direct alignment",
    )
    left = {code: pair for code, pair in o.items() if pair[0] in literal}
    right = {str(n).encode(): i for n, i in z.items() if i in literal}
    right.update({b"9131": E, b"9134": T})
    return left | extra, right, literal, correction, targets


def arms(literal):
    groups = defaultdict(set)
    kids = defaultdict(list)
    up = {}
    for r in rows(source(DOMAINS, "scaffold.tsv.gz")):
        p, v = r["parent"], r["node"]
        up[v] = p
        kids[p].append(v)
        if r["left"]:
            groups[v].add(int(r["left"]))
    for v in reversed(up):
        groups[up[v]].update(groups[v])
    for v in ("i10-n00468", "i10-n00474", "i10-n00496"):
        l, r = kids[v]
        (c,) = (w for w in kids[up[v]] if w != v)
        for proxy in (False, True):
            sample = literal | ({T} if proxy else set())
            for question in ("O", "I"):
                parts = (
                    (groups[v], groups[c], groups[""] - groups[up[v]])
                    if question == "O"
                    else (groups[l], groups[r], groups[c])
                )
                if v == "i10-n00468" and not proxy and question == "O":
                    ensure(
                        tuple(k & literal for k in parts) == (X, Y, literal - X - Y),
                        "00468/O arms changed",
                    )
                fields = ("A", "C", "D") if question == "O" else ("L", "R", "C")
                missing = [f for f, g in zip(fields, parts, strict=True) if not g & sample]
                ensure(
                    bool(missing) != ((v, question) == ("i10-n00468", "O")),
                    "new possible historical test",
                )
                yield dict(
                    node=v,
                    question=question,
                    proxy=int(proxy),
                    order=",".join(fields),
                    sizes=",".join(str(len(g & sample)) for g in parts),
                    missing=",".join(missing),
                )


def old_tree(raw, mapping):
    text = raw.decode("utf-8-sig").strip()
    tips = LABEL.findall(text)
    ids = [RUN.findall(label) + CODE.findall(label) for label in tips]
    occupied = Counter(t for group in ids for t in group)
    slots = {}
    changed = []
    for i, (tag, group) in enumerate(zip(tips, ids, strict=True), 1):
        if len(group) != 1:
            continue
        x = group[0]
        if x not in mapping or occupied[x] != 1 or not tag.endswith("_" + x):
            continue
        k, h = mapping[x]
        slots[str(i)] = k
        if sha256(tag.encode()).hexdigest() != h:
            changed.append(k)
    ensure(
        occupied[PROBE] <= 1 and occupied[OTHER] <= 1 and not ({E, T} & set(changed)),
        "unresolved target identity",
    )
    ids = iter(map(str, range(1, len(tips) + 1)))
    numbered = LABEL.sub(lambda _: next(ids), text)
    full, tipset, _ = parse_published(numbered)
    tree = prune(full, slots)
    ensure(len(slots) == len(leaves(tree)) and len(tipset) == len(tips), "different Kew projection")
    return tree, changed


def masks(tree, inside, sister, exterior, focus=E):
    """Reroot on e. Relative to the A/C fork each exterior belongs to exactly one sector."""
    graph = defaultdict(list)

    def link(t):
        if isinstance(t, int):
            return t
        v = -len(graph) - 1
        graph[v] = []
        for c in t:
            u = link(c)
            graph[v].append(u)
            graph[u].append(v)
        return v

    link(tree)
    ensure(
        focus in graph
        and len(graph[focus]) == 1
        and inside.isdisjoint(sister | exterior)
        and not sister & exterior
        and focus not in inside | sister | exterior,
        "non-disjoint arms",
    )
    order = [focus]
    parent = {focus: None}
    for v in order:
        for w in graph[v]:
            if w != parent[v]:
                ensure(w not in parent, "cycle in local tree")
                order.append(w)
                parent[w] = v
    below = {}
    for v in reversed(order):
        net = 1 << v if v in exterior else 0
        for w in graph[v]:
            if w != parent[v]:
                net |= below[w]
        below[v] = net
    full = below[focus]
    ensure(full.bit_count() == len(exterior), "lost outside arm")

    def branch(u):
        seen = {}
        while u != focus:
            seen[parent[u]] = u
            u = parent[u]
        return seen

    ancestors = {i: branch(i) for i in inside | sister}
    result = {}
    for x, c in product(sorted(inside), sorted(sister)):
        a, b = ancestors[x], ancestors[c]
        ancestor = next(n for n in a if n in b)
        left = below[a[ancestor]]
        right = below[b[ancestor]]
        other = full ^ below[ancestor]
        star = below[ancestor] ^ (left | right)
        entry = (right, left, other, star)
        ensure(
            sum(z.bit_count() for z in entry) == len(exterior) and not left & right,
            "ambiguous quartet sectors",
        )
        result[x, c] = entry
    return result


def compare(kew, z24, domain, correction, base):
    visible = [leaves(t) for t in (kew, z24)]
    exterior = domain - X - Y
    diagrams = []
    for t, m in zip((kew, z24), visible, strict=True):
        a = m & (X | {T})
        c = m & Y
        d = m & exterior
        diagrams.append(masks(t, a, c, d) if E in m and a and c and d else {})
    for policy in ("all", "omit"):
        allowed = exterior if policy == "all" else exterior - correction
        for view, tips in zip(
            ("kew", "z24", "paired"), (*visible, visible[0] & visible[1]), strict=True
        ):
            outside = tips & allowed
            volume = len(outside)
            bits = sum(1 << i for i in outside)
            fields = base | dict(policy=policy, view=view)
            ids = sorted(tips & X)
            js = sorted(tips & Y)
            yield (
                "coverage",
                fields
                | dict(
                    e=int(E in tips),
                    proxy=int(T in tips),
                    a=len(ids),
                    c=len(js),
                    d=volume,
                    refs=",".join(map(str, ids + js)),
                    outside_sha256=sha256(
                        str(bits.to_bytes(2560, "little").hex()).encode()
                    ).hexdigest(),
                ),
            )
            if E not in tips or not js or not volume:
                continue
            for i, j in product(ids + ([T] if T in tips else []), js):
                data = fields | dict(a=i, c=j)
                if view == "paired":
                    first, second = [d[i, j] for d in diagrams]
                    cell = [(a & b & bits).bit_count() for a, b in product(first, second)]
                    ensure(
                        sum(cell) == volume
                        and all(
                            sum(cell[4 * k : 4 * k + 4]) == (bits & first[k]).bit_count()
                            and sum(cell[k::4]) == (bits & second[k]).bit_count()
                            for k in range(4)
                        ),
                        "joint tree disagreement",
                    )
                    yield "joint", data | dict(zip(JOINT, cell, strict=True))
                else:
                    vec = diagrams[int(view == "z24")][i, j]
                    cell = [(a & bits).bit_count() for a in vec]
                    ensure(sum(cell) == volume, "missing four-leaf cell")
                    yield "own", data | dict(zip(COLORS, cell, strict=True))


def calculate(records, early, trees):
    registered_old, z, core, adjusted, material = mapping(records)
    old = originals()
    files = []
    out = defaultdict(list)
    out["material"] = material
    out["arms"] = list(arms(core))
    other = {k: int(n) for n, k in z.items()}
    for code, (i, h) in sorted(registered_old.items()):
        out["mapping"].append(
            dict(
                tip=i,
                kew=code,
                kew_leaf_sha256=h,
                z24=other[i],
                corrected=int(i in adjusted),
                type="extra" if i == E else "code" if i == T else "literal",
            )
        )
    for j, ((gene, raw), name) in enumerate(zip(numerical(trees, "z24-loci"), GENES, strict=True)):
        ensure(gene == name, "different gene identifier")
        src = old.get(("2.1", gene))
        tree = None
        changes = []
        if src:
            text = (early / ("2.1-" + gene + ".tree")).read_bytes()
            ensure(
                sha256(text).hexdigest() == src["sha256"] and len(text) == int(src["bytes"]),
                "old tree checksum",
            )
            tree, changes = old_tree(text, registered_old)
        base = dict(position=j, locus=gene, kew_file=int(bool(src)))
        files.append(
            base
            | dict(
                kew=src["sha256"] if src else "",
                z24=sha256(raw).hexdigest(),
                changed=",".join(map(str, sorted(changes))),
            )
        )
        for table, line in compare(tree, integers(raw, z), core, adjusted, base):
            out[table].append(line)
        if j % 100 == 0:
            print(j, gene, flush=True)
    out["files"] = files
    return dict(out) | {
        "summary.json": dump(
            dict(
                version=VERSION,
                rows={k: len(v) for k, v in out.items()},
                literal=len(core),
                corrections=len(adjusted),
            )
        )
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--records", type=Path, required=True)
    p.add_argument("--early", type=Path, required=True)
    p.add_argument("--trees", type=Path, required=True)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    print(deliver(a.out or COUNT, calculate(a.records, a.early, a.trees), not a.out))
