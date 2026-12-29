"""G48. Check domain algebra against the G42 independent frame and G44 locations."""

import gzip
from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
from math import prod
from pathlib import Path

from study.g45.independent.gray import require
from tibo.early_decisions import source
from tibo.systematics import rows

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
G42 = STUDY / "g42/independent/structure"
G44 = STUDY / "g44/results"
DOMAINS = HERE.parent / "domains"


def old_inputs(folder, names):
    result = {}
    for r in rows(folder / "manifest.tsv"):
        if r["file"].split(".")[0] not in names:
            continue
        file = folder / r["file"]
        data = file.read_bytes()
        if file.suffix == ".gz":
            data = gzip.decompress(data)
        require(
            sha256(data).hexdigest() == r["sha256"] and data.count(b"\n") == int(r["rows"]) + 1,
            "old structure hash",
        )
        result[file.name.split(".")[0]] = list(rows(file))
    return result


def group(values):
    by_case = defaultdict(list)
    for r in values:
        by_case[r["panel"], r["layer"]].append(r)
    return by_case


@dataclass
class Layout:
    parent: dict
    anchors: dict
    blocks: dict
    options: dict

    @property
    def root(self):
        return next(iter(self.parent))

    def check(self):
        found = set()
        for node, p in self.parent.items():
            require((not p and not found) or p in found, "invalid topological order")
            found.add(node)
        require(self.options.keys() == self.blocks.keys(), "blocks differ")
        names = set(self.anchors)
        require(set(self.anchors.values()) <= found, "unknown anchor positions")
        for b, units in self.blocks.items():
            require(
                units and len(set(units)) == len(units) and names.isdisjoint(units),
                "duplicate terminal",
            )
            names.update(units)
            choices = self.options[b]
            require(
                choices and len(choices) == len(set(choices)) and set(choices) <= found,
                "invalid owner",
            )
        return names


def local_domains(space, registered, locations, local, plans):
    """Reconstruct the two unions and the uncovered set, without trusting G48 counts."""
    total = prod(map(len, space.options.values()))
    grouped = defaultdict(dict)
    differing = set()
    for r in locations:
        b = r["block"]
        old = set(space.options[b])
        current = set(r["locations"].split(","))
        require(
            b not in grouped[r["domain"]]
            and set(r["units"].split(",")) == set(space.blocks[b])
            and set(r["deferred_locations"].split(",")) == old
            and len(old) == int(r["deferred_n"])
            and current <= old
            and len(current) == int(r["n"]),
            "G44 positions",
        )
        grouped[r["domain"]][b] = current
        if current != old:
            differing.add(b)
    require(
        len(differing) <= 1 and all(g.keys() == space.options.keys() for g in grouped.values()),
        "more than one axis of restriction or incomplete G44 source",
    )
    pivot = next(iter(differing), "")
    full = set(space.options[pivot]) if pivot else {"*"}
    per_point = total // len(full)
    selections = {k: (g[pivot] if pivot else full) for k, g in grouped.items()}
    families = defaultdict(set)
    counts = Counter()
    highest = max(int(r["retained"]) for r in plans)
    require(len({r["plan"] for r in plans}) == len(plans), "duplicate plan")
    for r in plans:
        label = r["domain"]
        require(
            len(selections[label]) * per_point == int(r["placements"])
            and int(r["maximum"]) == int(int(r["retained"]) == highest),
            "inconsistent maximal plan",
        )
        counts["maximal", label] += 1
        if r["maximum"] == "1":
            counts["maximum", label] += 1
    for r in local:
        k, d = r["family"], r["domain"]
        require(
            counts.pop((k, d)) == int(r["plans"])
            and int(r["positions"]) == len(selections[d]) * per_point,
            "plan count or projection",
        )
        families[k].update(selections[d])
    require(not counts and families["maximum"] <= families["maximal"] <= full, "incomplete family")
    selections.update(
        deferred=full,
        maximal_union=families["maximal"],
        maximum_union=families["maximum"],
        gap=full - families["maximal"],
    )
    require(
        len(registered) == len(selections)
        and {r["domain"] for r in registered} == selections.keys(),
        "unexpected G48 sets",
    )
    for r in registered:
        chosen = selections[r["domain"]]
        require(
            r["block"] == pivot
            and set(filter(None, r["owners"].split(","))) == chosen
            and int(r["n"]) == len(chosen)
            and int(r["placements"]) == per_point * len(chosen),
            "incorrect union, complement, or subgroup",
        )
    return pivot, {r["domain"]: selections[r["domain"]] for r in registered if int(r["placements"])}


def cases():
    data = old_inputs(G42, ("targets", "anchors", "blocks", "summary"))
    previous = old_inputs(G44, ("locations", "local", "split", "plans"))
    targets = group(data["targets"])
    anchors = group(data["anchors"])
    blocks = group(data["blocks"])
    frames = group(rows(source(DOMAINS, "domains.tsv.gz")))
    plans = group(rows(source(DOMAINS, "plans.tsv.gz")))
    choices = {(r["panel"], r["layer"], r["plan"]): r for r in previous["plans"]}
    constraints = {(r["panel"], r["layer"], r["dropped"]): r for r in previous["split"]}
    require(len(choices) == len(constraints) == 206, "choice count")
    for k, items in plans.items():
        for r in items:
            x = choices.pop((*k, r["plan"]))
            y = constraints.pop((*k, x["dropped"]))
            require(
                x["domain"] == r["domain"]
                and y["maximum"] == r["maximum"]
                and y["retained"] == r["retained"],
                "incorrect mapping to G44",
            )
    require(not choices and not constraints, "unused G44 choice")
    positions = group(r for r in previous["locations"] if r["scope"] == "split")
    local = group(r for r in previous["local"] if r["scope"] == "split")
    require(len(data["summary"]) == 12 and sum(map(len, frames.values())) == 66, "domain coverage")
    for s in data["summary"]:
        key = s["panel"], s["layer"]
        standard = blocks.pop(key)
        space = Layout(
            {r["node"]: r["parent"] for r in targets.pop(key)},
            {r["unit"]: r["parent"] for r in anchors.pop(key)},
            {r["block"]: tuple(r["units"].split(",")) for r in standard},
            {r["block"]: tuple(r["locations"].split(",")) for r in standard},
        )
        require(
            len(space.check()) == 362
            and len(space.anchors) == 301
            and len(space.options) == 48
            and len(space.parent) == int(s["targets"])
            and int(s["placements"]) == prod(map(len, space.options.values())),
            "G42 dimension",
        )
        pivot, groups = local_domains(
            space, frames.pop(key), positions.pop(key), local.pop(key), plans.pop(key)
        )
        yield key, space, pivot, groups
    require(
        not (frames or plans or targets or anchors or blocks or positions or local), "unused inputs"
    )
