"""G27. Re-evaluate all decisions under one documented registration correction.

The G23/G24/G25 identifiers are local to the stage and edition, by design.
Every reuse is checked against the ordered four regions and paired tips.
"""

from collections import defaultdict
from hashlib import sha256

from . import ROOT
from . import benchmark as b
from . import challenge as c
from . import exterior as e
from .systematics import dump, ensure, rows
from .systematics.compare import signature
from .systematics.corroboration import REDUCTIONS, TESTS, criterion

VERSION = "g20261227.27"
HOME = ROOT / "study/g27"
BEFORE = {"g23": c.ROOT23, "g24": b.ARCHIVE, "g25": e.G25}
COLUMNS = (*TESTS["nuclear"], *REDUCTIONS)
STAGES = ("g23", "g24", "g25")
REVISION = (20475, 8124, 7273, 56, 383)
L, R = 4369, 9468
EXTRA = 1 << (L - 1)
BYTES = (20475 + 7) // 8
ROLES = ("x", "z", "y", "d")


def tab(folder, name):
    return rows(folder / (name + ".tsv.gz"))


def scope(name):
    return tab(HOME / "scope/ledgers", name)


def encode(bits):
    return sha256(b"".join(n.to_bytes(BYTES, "little") for n in bits)).hexdigest()


def index(text):
    mask = 0
    prev = 0
    if text:
        for s in text.split(","):
            n = int(s)
            ensure(prev < n <= 20475, "unrecognised, unsorted or duplicate tip")
            mask |= 1 << (n - 1)
            prev = n
    return mask


def grouped_matching():
    """Add one documented pairing, including the separate overlap diagnostic."""
    groups = defaultdict(list)
    for row in tab(c.ROOT23 / "inputs", "matching"):
        groups[row["peer"], row["policy"]].append(row)
    delta = list(rows(ROOT / "study/voucher2/matching_delta.tsv"))
    ensure(len(delta) == 2 and {x["policy"] for x in delta} == c.MAIN, "unexpected voucher changes")
    for row in [*delta, dict(delta[0], policy="overlap")]:
        key = row["peer"], row["policy"]
        ensure(
            (row["peer"], row["left"], row["right"], row["peer_sample"])
            == ("nuclear", str(L), str(R), "s31858"),
            "unexpected alignment",
        )
        groups[key].append(row)
    sizes = {(u["peer"], u["policy"]): int(u["new_count"]) for u in scope("registration")}
    ensure(groups.keys() == sizes.keys(), "incomplete matching policies")
    for key, items in groups.items():
        items.sort(key=lambda x: int(x["left"]))
        ensure(
            len(items)
            == sizes[key]
            == len({x["left"] for x in items})
            == len({x["right"] for x in items}),
            "pairing must be one to one",
        )
    return groups


def screening(row):
    states = {row["tree_" + peer] for peer in c.PEERS}
    gate = row["gate"]
    local = gate == "candidate"
    result = criterion({"local_gate": gate, "retained": local and "conflict" not in states}, row)
    status = (
        gate
        if not local
        else (
            "identifier_conflict"
            if "conflict" in states
            else "retained_shared"
            if "shared" in states
            else "retained_local"
        )
    )
    return {"screen": status, **{k: str(v) for k, v in result.items()}}


class Publication:
    """Project the published tree and report every branch of a contracted chain."""

    def __init__(self, key, matching):
        tree = e.Layers.published(key[0], matching)
        self.root = tree.names[0]
        self.members = tree.members
        self.all = tree.members[self.root]
        self.children = defaultdict(list)
        for node in tree.names[1:]:
            self.children[tree.parents[node]].append(node)
        self.displayed = set(tree.members.values())

    def classify(self, anchor):
        a = anchor & self.all
        if a.bit_count() < 2 or a == self.all:
            return "unassessed", {}
        if a in self.displayed:
            return "shared", {}
        hit = defaultdict(list)
        todo = [self.root]
        while todo:
            node = todo.pop()
            value = self.members[node]
            common = a & value
            if common == 0 or common == value:
                continue
            if common != a:
                hit[value].append(node)
            todo.extend(self.children[node])
        # Projected_splits in G23 scans children before their parents.
        groups = {
            chain[-1]: (tuple(reversed(chain)), e.partition(a, v, self.all)) for v, chain in hit.items()
        }
        return "conflict" if hit else "compatible", groups


def initial():
    old = c.ROOT23 / "inputs"
    c.check_manifest(old)
    matching = grouped_matching()
    candidates = list(tab(old, "candidates"))
    scaffold = list(tab(old, "scaffold"))
    A = e.Layers(
        (r["node"], r["parent"], 1 << (int(r["left"]) - 1) if r["left"] else 0) for r in scaffold
    )
    # The two inputs are reconstructed independently. Compare every ordered
    # branch and witness below, including controls not used as votes.
    expected = {q["prior_test"]: q for q in scope("g23")}
    comparisons = list(tab(old, "comparisons"))
    matrices = list(tab(old, "matrix"))
    by_key = defaultdict(list)
    for r, m in zip(comparisons, matrices, strict=True):
        ensure(r["test"] == m["test"], "mismatched scope indices")
        by_key[r["peer"], r["policy"]].append((r, m))
    changes = []
    for key, links in matching.items():
        tree = Publication(key, links)
        pressed = {}
        for r in candidates:
            if key[1] != "overlap" and r["local"] != "1":
                continue
            status, opponents = tree.classify(A.members[r["node"]])
            if key[1] == "overlap":
                name = "tree_" + key[0]
                if r[name] != status:
                    changes.append(
                        {"node": r["node"], "local": r["local"], "before": r[name], "after": status}
                    )
                    r[name] = status
            if r["local"] == "1":
                for branch, pair in opponents.items():
                    pressed[r["node"], branch] = pair
        complete = set()
        for r, m in by_key[key]:
            test = r["test"]
            trial = expected.pop(test)
            path = r["node"], r["branch"]
            chain, bits = pressed[path]
            ensure(r["projected"] == ",".join(chain) == trial["projected"], "changed opponent")
            ensure("g23-" + signature([*key, *path, r["kind"]]) == test, "bad test ID")
            xyz = tuple(index(m[k]) for k in ROLES[:3])
            if r["kind"] == "all":
                ensure(
                    xyz == bits[:3] and not m["exclude"] and not r["witness"] and path not in complete,
                    "full arms",
                )
                complete.add(path)
            else:
                ensure(
                    r["kind"] == "three" and r["witness"] in chain and path in complete,
                    "missing witness",
                )
                ensure(
                    all(x.bit_count() == 1 and x & y for x, y in zip(xyz, bits[:3], strict=True)),
                    "different triple",
                )
                ensure(index(m["exclude"]) == sum(bits[:3]) - sum(xyz), "wrong excluded arms")
            parts = (*xyz, bits[3])
            r.update(n=str(tree.all.bit_count()), d=str(bits[3].bit_count()))
            ensure(
                all(str(n.bit_count()) == r[k] == trial[k] for k, n in zip(ROLES, parts, strict=True))
                and all(r[k] == trial[k] for k in ("node", "branch", "peer", "policy", "kind")),
                "scope sizes",
            )
            ensure(encode(parts) == trial["scope_sha"], "different G23 member scope")
        ensure(pressed.keys() == complete, "missed counterpart")
    ensure(not expected and changes == list(scope("tree")), "different publication projection")
    new_cand = []
    for r, observed, before in zip(
        candidates, tab(HOME / "initial", "decisions"), tab(old, "candidates"), strict=True
    ):
        ensure((r["node"], r["id"]) == (observed["node"], observed["id"]), "initial order")
        ensure(all(r[k] == observed["old_" + k] for k in COLUMNS), "different old panel")
        ensure(all(before[k] == v for k, v in screening(before).items()), "prior screening mismatch")
        r.update({k: observed[k] for k in COLUMNS})
        r.update(screening(r))
        new_cand.append(r)
    return {
        "matrix": matrices,
        "matching": [r for a in matching.values() for r in a],
        "comparisons": comparisons,
        "candidates": new_cand,
        "scaffold": scaffold,
    }


def ledger(items, fields):
    result = {}
    for r in items:
        key = tuple(r[k] for k in fields.split())
        ensure(key not in result, "duplicate ledger key")
        result[key] = r
    return result


def project(root):
    """Rebuild all full Kew comparisons, including projections with empty regions."""
    start = root / "g23"
    registration = b.registrations(start=start, expected=REVISION)
    inputs = b.prepare(start=start, registration=registration)
    expected = ledger(scope("g24"), "node branch peer policy")
    _, universes = registration
    official, anchor, ordinals, _ = b.sources()
    branches = dict(zip(official.names, official.masks, strict=True))
    for r in inputs["projections"]:
        n, branch, peer, policy = (r[k] for k in ("node", "branch", "peer", "policy"))
        check = expected.pop((n, branch, peer, policy))
        parts = e.partition(anchor.masks[ordinals[n]], branches[branch], universes[peer, policy])
        ensure(
            encode(parts) == check["scope_sha"] and check["missing"] == r["missing"],
            "G24 scope differs",
        )
        ensure(
            all(int(check[k]) == r[k] == v.bit_count() for k, v in zip(ROLES, parts, strict=True)),
            "Kew projection sizes",
        )
    ensure(not expected, "missing G24 comparison")
    return inputs


def near(root):
    """Rebuild both ancestor-based near sets and every control before any recount."""
    start, reference = root / "g23", root / "g24"
    registration = b.registrations(start=start, expected=REVISION)
    inputs = e.prepare(start=start, reference=reference, registration=registration)
    old = ledger(scope("g25"), "origin node branch peer policy")
    changed = {r["prior_g25"]: r["projected_g25"] for r in scope("queries")}
    for r in inputs["contexts"]:
        key = tuple(r[k] for k in ("origin", "node", "branch", "peer", "policy"))
        before = old.pop(key)
        for field in ("ancestor_a", "ancestor_b", "fresh_ancestor_a", "fresh_ancestor_b"):
            ensure(before[field] == r[field], "different chosen ancestor")
        for field in e.NAMES:
            ensure(changed[before["prior_" + field]] == r[field], "different nearest set")
    ensure(
        not old and len(changed) == len(set(changed.values())) == len(inputs["matrix"]),
        "different G25 scope",
    )
    return inputs


def stage_inputs(root, stage, verify=False):
    ensure(stage in STAGES, "unknown stage")
    tables = initial() if stage == "g23" else project(root) if stage == "g24" else near(root)
    b.deliver(root / stage / "inputs", tables, verify)


def strings(data):
    return [{k: str(v) for k, v in r.items()} for r in data]


def stage_results(root, stage, folders=None, verify=False):
    """A full replay uses all transcripts. A summary replay consumes the published rows."""
    ensure(stage in STAGES, "unknown stage")
    inputs, results = root / stage / "inputs", root / stage / "results"
    start, reference = root / "g23", root / "g24"
    cells = folders[stage] if folders is not None else None
    if stage == "g25":
        source = (start, reference)
        if cells:
            records = e.quantify(inputs, cells, [folders[k] for k in STAGES[:2]], origins=source)
            records = {k: strings(v) for k, v in records.items()}
        else:
            records = {k: list(tab(results, k)) for k in ("evidence", "controls")}
        output = e.products(
            inputs, records, start=start, reference=reference, edition=VERSION + "/" + stage
        )
    else:
        votes = strings(c.iter_trials(inputs, cells)) if cells else list(tab(results, "evidence"))
        if stage == "g24":
            output = b.products(inputs, votes, start=start, edition=VERSION + "/" + stage)
        else:
            decisions, tests, trees = c.tables(inputs, votes)
            stats = c.stats(decisions, tests, trees)
            stats.update(
                version=VERSION + "/" + stage,
                total_panel_loci=sum(int(r["loci"]) for r in votes),
                usable_panel_loci=sum(int(r["usable"]) for r in votes),
            )
            output = {
                "evidence": votes,
                "decisions": decisions,
                "comparisons": tests,
                "summary.json": dump(stats),
            }
            for name, tree in trees.items():
                output[name] = [tree.records[k] for k in tree.pre]
                output[name + ".nwk"] = tree.newick()
    b.deliver(results, output, verify)
    if stage == "g24":
        b.match_prior(inputs, results, cells, folders["g23"] if folders else None, start=start)
    print(output["summary.json"], flush=True)
