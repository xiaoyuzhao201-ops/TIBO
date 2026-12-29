"""G57. Recover every focal projection and enumerate coupled attachment domains."""

from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import product
from math import prod

from study.g40.constraints.audit import baseline
from study.g40.constraints.history import LAYERS, Universe, check, read, sign
from study.g40.constraints.solver import admissible
from study.g41.constraints.audit import FOCUS
from study.g42.independent.positions import project
from study.g49.independent.logic import NO, YES
from study.g54.independent.delta import Series
from study.g54.independent.merge import convert
from tibo.study_removal_focus import induced


@dataclass(slots=True)
class Family:
    representative: str
    shape: object
    unique: dict
    stages: tuple
    regions: list
    joint: int
    tried: int

    @property
    def total(self):
        return sum(region.total for region in self.regions)


def chains_of(shape):
    chain = {None: frozenset()}
    for k in shape.nodes:
        chain[k] = chain[shape.parent[k]] | {k}
    return chain


def divide(shape, chains):
    """Branch on actual locations, quotienting only by the same stage memberships."""
    stages = []
    involved = set()
    for k in shape.nodes:
        free = shape.high[k] - shape.low[k]
        bands = [
            free.intersection(v)
            for _, v in shape.bands[k].bands
            if not free.isdisjoint(v)
        ]
        if len(bands) > 1:
            stages.append(k)
            involved.update(free)
    rows = []
    blocks = sorted(involved)
    for b in blocks:
        classes = defaultdict(list)
        for p in shape.choices[b]:
            classes[tuple(k for k in stages if k in chains[p])].append(p)
        rows.append(
            [(included, tuple(options)) for included, options in classes.items()]
        )
    regions = []
    attempted = 0
    for pattern in product(*rows):
        attempted += 1
        assignment = dict(zip(blocks, pattern))
        if not all(
            admissible(
                shape.bands[k],
                shape.low[k].union(
                    b for b, (inside, _) in assignment.items() if k in inside
                ),
            )
            for k in stages
        ):
            continue
        choices = shape.choices.copy()
        for b, (_, options) in assignment.items():
            common = frozenset.intersection(*(chains[p] for p in options))
            check(chains[options[0]] == common, "mandatory attachment missing")
            choices[b] = options
        restricted = replace(shape, choices=choices)
        restricted.check_assignment({b: v[0] for b, v in choices.items()})
        regions.append(restricted)
    check(regions, "no legal arrangement")
    for b, owners in shape.choices.items():
        check(
            {p for r in regions for p in r.choices[b]} == set(owners),
            "unattainable option",
        )
    return (
        tuple(stages),
        regions,
        prod(len(shape.choices[b]) for b in blocks),
        attempted,
    )


class Projection:
    def __init__(self, whole, template, series):
        self.whole, self.base, self.series = whole, template, series
        self.chain = chains_of(template)
        self.desc = set(template.nodes[1:])
        self.optional = whole.frame.choices[FOCUS]
        self.positions = [
            i for i, (k, b) in enumerate(series.variables) if k in self.desc
        ]
        # Strict descendants never use optional additions to the G29 root.
        # Verify separation in the original unconstrained layer as well.
        check(
            all(
                whole.frame.targets[k].high <= whole.frame.targets[FOCUS].low
                and (
                    whole.frame.parent[k] == FOCUS or whole.frame.parent[k] in self.desc
                )
                for k in self.desc
            ),
            "uncertified local separation",
        )
        self.blocks = whole.frame.targets[FOCUS].low
        check(self.blocks == template.blocks.keys(), "G42 fixed members")
        self.units = whole.members(FOCUS, self.blocks)[1]
        self.root = sign("a29-", self.units)
        check(len(self.units) == 362, "wrong root size")

    def key(self, raw):
        check(
            all(raw[i] != YES for i, b in self.series.index[FOCUS]),
            "root forced larger",
        )
        return bytes(raw[i] for i in self.positions)

    def geometry(self, key, rep, policy):
        high, low = {FOCUS: self.blocks}, {FOCUS: self.blocks}
        for k in self.desc:
            t = self.whole.frame.targets[k]
            low[k], high[k] = set(t.low), set(t.high)
        for i, flag in zip(self.positions, key, strict=True):
            k, b = self.series.variables[i]
            if flag == YES:
                low[k].add(b)
            if flag == NO:
                high[k].remove(b)
        low = {k: frozenset(v) for k, v in low.items()}
        high = {k: frozenset(v) for k, v in high.items()}
        options = {}
        for b in self.base.blocks:
            required = frozenset(k for k in self.base.nodes if b in low[k])
            allowed = frozenset(k for k in self.base.nodes if b in high[k])
            options[b] = tuple(
                k for k in self.base.nodes if required <= self.chain[k] <= allowed
            )
            permitted = options[b]
            check(
                permitted
                and self.chain[permitted[0]] == required
                and frozenset.union(*(self.chain[k] for k in permitted)) == allowed,
                "position projection does not reach bounds",
            )
        shape = replace(self.base, policy=policy, low=low, high=high, choices=options)
        if not rep:
            check(
                options == self.base.choices
                and low == self.base.low
                and high == self.base.high,
                "G42 initial discrepancy",
            )
        nodes = {self.root: self.units}
        for k in self.base.nodes[1:]:
            if low[k] == high[k]:
                group = self.whole.members(k, low[k])[1]
                code = sign("a29-", group)
                check(group < self.units and code not in nodes, "unique duplicate")
                nodes[code] = group
        unique = induced(self.units, nodes)
        stages, parts, joint, tried = divide(shape, self.chain)
        return Family(rep, shape, unique, stages, parts, joint, tried)


def recover(study):
    u = Universe(study)
    anchors, before, deltas = convert(u)
    exterior = {
        r["anchor"]
        for r in read(study / "g54/scores/anchors.tsv.gz")
        if not r["panels"]
    }
    reference = {
        (r["layer"], r["anchor"]): tuple(r.values())[3:]
        for r in read(study / "g54/independent/solutions.tsv.gz")
        if r["policy"] == "split"
    }
    for layer in LAYERS:
        whole = baseline(u, layer)[0]
        template = project(whole, "g40", layer, study / "g40/scores/blocks.tsv.gz")
        edits = deltas[layer, "split"]
        series = Series(whole, before[layer], edits, "split")
        projection = Projection(whole, template, series)
        seen, classes = {}, {}
        index = []
        for a in anchors:
            flips = frozenset(edits.get(a, ()))
            if flips not in seen:
                row, raw, _added, edges = series.derive(flips)
                key = projection.key(raw)
                policy = "split_deferred" if edges else "split"
                if key not in classes:
                    classes[key] = projection.geometry(key, a, policy)
                seen[flips] = tuple(map(str, row)), key, policy
            row, key, policy = seen[flips]
            check(reference.pop((layer, a)) == row, "G54 solution differs")
            family = classes[key]
            if a in exterior:
                check(
                    not family.representative and not flips,
                    "altered empty intervention",
                )
            index.append(
                (
                    layer,
                    a,
                    int(policy == "split"),
                    1,
                    policy,
                    family.representative,
                    family.total,
                )
            )
        print(
            layer,
            "local signatures",
            len(classes),
            "crossed",
            sum(bool(f.stages) for f in classes.values()),
            flush=True,
        )
        yield layer, index, list(classes.values())
    check(not reference, "unused G54 solutions")
