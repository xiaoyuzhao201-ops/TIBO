"""G56. Reconstruct individually maximal G44 choices from G40 and G41 demands."""

import gzip
from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256

from .boundary_input import STUDY
from .boundary_logic import Framework, requirements
from .sensitivity_results import PANELS, block_source
from .systematics import ensure, rows

VERSION = "g20261227.56"
RESULTS = STUDY / "g56/results"
G44 = STUDY / "g44/results"


def archived(file):
    (record,) = (r for r in rows(G44 / "manifest.tsv") if r["file"] == file)
    path = G44 / file
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    ensure(sha256(raw).hexdigest() == record["sha256"], "changed G44 " + file)
    ensure(raw.count(b"\n") == int(record["rows"]) + 1, "G44 table size")
    return rows(path)


def describe(frame, atom):
    return "/".join(frame.literals(atom))


def parse(frame, labels):
    if not labels:
        return frozenset()
    terms = set()
    for name in labels.split(","):
        node, block, sign = name.split("/")
        pair = frame.id[node, block], sign
        ensure(sign in ("in", "out") and pair not in terms, "invalid G44 request")
        terms.add(pair)
    return frozenset(terms)


@dataclass(frozen=True)
class Option:
    panel: str
    plan: int
    kept: frozenset  # Only the endpoints of the union graph require explicit checks.
    dropped: frozenset
    maximum: bool
    domain: str

    @property
    def key(self):
        return self.panel, self.plan


def enumerate_choices(terms, adjacency):
    """Decide a high-degree vertex, requiring a neighbor if the vertex is excluded."""
    mandatory = frozenset(v for v in terms if not (adjacency[v] & terms))
    pending = terms - mandatory
    if not pending:
        yield mandatory
        return
    x = min(pending, key=lambda v: (-len(adjacency[v] & pending), v))
    rest = pending - {x}
    for keep in enumerate_choices(rest - adjacency[x], adjacency):
        yield mandatory | {x} | keep
    for keep in enumerate_choices(rest, adjacency):
        if keep & adjacency[x]:
            yield mandatory | keep


def maximal(choices, terms, adjacency):
    for option in choices:
        ensure(option.kept == terms - option.dropped and option.dropped <= terms, "wrong terms")
        ensure(all(not (adjacency[r] & option.kept) for r in option.kept), "conflicting plan")
        ensure(all(adjacency[r] & option.kept for r in option.dropped), "non-maximal plan")
    ensure(choices and len({r.kept for r in choices}) == len(choices), "missing or repeated plan")
    ensure(
        {r.kept for r in choices} == set(enumerate_choices(terms, adjacency)), "incomplete family"
    )
    largest = max(len(r.kept) for r in choices)
    ensure(all(r.maximum == (len(r.kept) == largest) for r in choices), "wrong maximum flag")


class Plans:
    def __init__(self, design, layer):
        self.frame = frame = Framework(design, layer)
        raw = {
            p: frozenset(frame.demands(requirements(block_source(p))[layer])["split"])
            for p in PANELS
        }
        self.raw = raw
        self.union = frozenset.union(*raw.values())
        self.graph = frame.closure.clash(self.union)
        self.adjacency = adj = defaultdict(set)
        for a, b in self.graph:
            adj[a].add(b)
            adj[b].add(a)
        self.active = {p: frozenset(adj.keys() & demands) for p, demands in raw.items()}
        self.local_conflicts = {
            p: {pair for pair in self.graph if set(pair) <= self.active[p]} for p in PANELS
        }
        self.held = {
            p: frozenset(lit for pair in edges for lit in pair)
            for p, edges in self.local_conflicts.items()
        }
        self.deferred = frozenset.union(*(raw[p] - self.held[p] for p in PANELS))
        self.base = frame.closure.solve(self.deferred)
        ensure(self.base.feasible, "combined original G41 deferrals disagree with TEL 170")
        self.check_edges(layer)
        self.choices = self.read_options(layer)
        self.locations = self.read_locations(layer)

    def check_edges(self, layer):
        expected = set()
        for p, pairs in self.local_conflicts.items():
            for pair in pairs:
                expected.add((p, *sorted(describe(self.frame, r) for r in pair)))
        for r in archived("edges.tsv.gz"):
            if r["layer"] == layer and r["scope"] == "split":
                labels = [
                    "/".join(r[pre + k] for k in ("node", "block", "action"))
                    for pre in ("", "other_")
                ]
                expected.remove((r["panel"], *sorted(labels)))
        ensure(not expected, "G44 conflict coverage")

    def read_options(self, layer):
        split = {
            (r["panel"], r["dropped"]): r for r in archived("split.tsv") if r["layer"] == layer
        }
        grouped = {p: [] for p in PANELS}
        for r in archived("plans.tsv.gz"):
            if r["layer"] != layer:
                continue
            p = r["panel"]
            old = split.pop((p, r["dropped"]))
            dropped = parse(self.frame, r["dropped"])
            ensure(
                dropped <= self.held[p] and int(old["retained"]) == len(self.raw[p]) - len(dropped),
                "G44 retained count",
            )
            grouped[p].append(
                Option(
                    p,
                    int(r["plan"]),
                    self.active[p] - dropped,
                    dropped,
                    bool(int(old["maximum"])),
                    r["domain"],
                )
            )
        ensure(not split, "missing G44 choices")
        for p, choices in grouped.items():
            choices.sort(key=lambda r: r.plan)
            ensure([r.plan for r in choices] == list(range(len(choices))), "G44 indices")
            maximal(choices, self.active[p], self.adjacency)
        return grouped

    def read_locations(self, layer):
        domains = defaultdict(dict)
        known = {r.domain for group in self.choices.values() for r in group}
        for r in archived("locations.tsv.gz"):
            if r["layer"] == layer and r["scope"] == "split":
                b = r["block"]
                options = frozenset(r["locations"].split(","))
                prior = frozenset(r["deferred_locations"].split(","))
                ensure(
                    options <= prior
                    and "" not in options
                    and len(options) == int(r["n"])
                    and set(r["units"].split(",")) == self.frame.d.blocks[b],
                    "G44 local options",
                )
                ensure(domains[r["domain"]].setdefault(b, options) == options, "domain alias")
        ensure(
            set(domains) == known and all(len(v) == 48 for v in domains.values()),
            "G44 local coverage",
        )
        return dict(domains)

    def retained(self, choices):
        return frozenset.union(*(self.raw[r.panel] - r.dropped for r in choices))

    def origins(self, atom):
        return ",".join(p for p in PANELS if atom in self.raw[p])
