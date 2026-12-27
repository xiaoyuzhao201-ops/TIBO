"""The same 30,770 publication records in two registrations and 18 historical trees.

A record is an observation in a study, not a name. A tbu identifies a complete
unit of publication records. A tbg identifies a complete set of records on a
tree. Reusing a short identifier always requires checking the underlying set.
"""

import argparse
import csv
import gzip
import json
from collections import defaultdict
from functools import cached_property
from hashlib import sha256

from . import ROOT
from .systematics import dump, ensure, rows
from .systematics.compare import signature
from .systematics.tree import Index

ARCHIVE = ROOT / "study/registry/inputs"
G23 = ROOT / "study/g23"
REGISTRATIONS = ("previous", "expanded")
FITS = ("extent", "strict", "conditional", "compatible", "bundled", "guarded", "combined", "joint")
VIEWS = tuple(f"{p}_{f}" for p in REGISTRATIONS for f in FITS) + ("expanded_stable", "expanded_tested")
EXPECTED = (
    5800,
    3676,
    3968,
    5862,
    4366,
    4366,
    6595,
    7149,
    6199,
    3876,
    4020,
    6252,
    4355,
    4355,
    6970,
    7610,
    2952,
    1011,
)


def verify_files(path, keys):
    """Check the exact allowlist and the contents, independent of gzip headers."""
    manifest = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
    ensure(set(manifest) == set(keys), "archive manifest entries")
    for name, item in manifest.items():
        data = (path / name).read_bytes()
        if name.endswith(".gz"):
            data = gzip.decompress(data)
        ensure(
            item == {"bytes": len(data), "sha256": sha256(data).hexdigest()}, "content differs: " + name
        )


def wide_rows(path):
    previous = csv.field_size_limit()
    try:
        csv.field_size_limit(max(1 << 20, previous))
        return list(rows(path))
    finally:
        csv.field_size_limit(previous)


def hierarchy(root, units, groups):
    """Build the unique rooted hierarchy of the given full clades, up to sibling order."""
    owner = dict.fromkeys(units, root)
    ensure(len(owner) > 1 and root not in groups and root not in owner, "bad universe")
    yield {"id": root, "parent": "", "sample": ""}
    for k in sorted(groups, key=lambda x: (-len(groups[x]), x)):
        tips = groups[k]
        ensure(k not in owner and 1 < len(tips) < len(owner), "not a proper clade")
        parent = owner[next(iter(tips))]
        ensure(all(owner.get(u) == parent for u in tips), "incompatible or invalid clades")
        ensure(parent == root or len(groups[parent]) > len(tips), "duplicate clade")
        yield {"id": k, "parent": parent, "sample": ""}
        for u in tips:
            owner[u] = k
    for u in sorted(owner):
        yield {"id": u, "parent": owner[u], "sample": u}


class Registration:
    def __init__(self, name, records):
        self.name = name
        units = defaultdict(list)
        anchors = {}
        self.unit = {}
        for r in records:
            rid, u = r["record"], r[name]
            ensure(rid not in self.unit, "record assigned twice")
            self.unit[rid] = u
            units[u].append(rid)
            if r["study"] == "kew4":
                ensure(u not in anchors, "two Kew anchors in one unit")
                anchors[u] = rid
        self.units = {k: frozenset(v) for k, v in units.items()}
        self.anchor = anchors
        self.extra = frozenset(self.units.keys() - anchors.keys())
        self.base = frozenset(anchors.values())
        self.root = "tbg" + signature(self.unit)
        ensure(all("tbu" + signature(v) == k for k, v in self.units.items()), "invalid unit ID")

    def expand(self, units):
        return frozenset(r for u in units for r in self.units[u])

    def touched(self, records):
        return frozenset(self.unit[k] for k in records)

    def exact(self, records):
        units = self.touched(records)
        ensure(self.expand(units) == records, "records split a unit")
        return units

    def split(self, records, units=None):
        if units is None:
            units = self.touched(records)
        return sorted(u for u in units if not self.units[u] <= records)

    def obstruction(self, records):
        units = self.touched(records)
        broken = self.split(records, units)
        if broken:
            first = broken[0]
            return {
                "status": "split_unit",
                "count": len(broken),
                "unit": first,
                "inside": sorted(records & self.units[first]),
                "outside": sorted(self.units[first] - records),
            }
        return {"status": "one_unit" if len(units) == 1 else "representable", "units": len(units)}

    def inspect(self, tree, records):
        result = self.obstruction(records)
        if result["status"] != "representable":
            return result
        units = self.touched(records)
        ancestor = tree.mrca(units)
        result.update(mrca=ancestor, extra_units=tree.n(ancestor) - len(units))
        if result["extra_units"] == 0:
            ensure(self.expand(tree.descendants(ancestor)) == records, "unequal complete group")
            return dict(result, status="exact")
        for branch in tree.children[ancestor]:
            below = frozenset(tree.descendants(branch))
            if units & below and below - units:
                return dict(
                    result,
                    status="crossing",
                    branch=branch,
                    intersection=min(units & below),
                    target_only=min(units - below),
                    other_only=min(below - units),
                )
        return dict(result, status="compatible")


class Registry:
    def __init__(self, path=ARCHIVE):
        verify_files(path, {"records.tsv.gz", "clades.tsv.gz", "sources.tsv"})
        self.path = path
        lines = list(rows(path / "records.tsv.gz"))
        self.records = {r["record"]: r for r in lines}
        self.samples = {r["sample"]: r["record"] for r in lines}
        ensure(len(self.records) == len(self.samples) == len(lines) == 30770, "record universe")
        self.registrations = {p: Registration(p, lines) for p in REGISTRATIONS}
        self.anchors = self.registrations["expanded"].base
        self.root = self.registrations["expanded"].root
        units = {}
        for n, p in zip((22729, 22006), REGISTRATIONS, strict=True):
            reg = self.registrations[p]
            ensure(
                len(reg.units) == n and reg.base == self.anchors and len(reg.base) == 20475, "partition"
            )
            for u, v in reg.units.items():
                ensure(units.setdefault(u, v) == v, "unit ID collision")
                ensure(
                    len(v) == len({self.records[i]["study"] for i in v}), "non-unique in-study identity"
                )
        self.units = units
        self.groups = {}
        self.views = {k: [] for k in VIEWS}
        self.positions = {}
        clean = {str(int(k[3:])): k for k in self.records}
        ensure(len(clean) == len(self.records), "invalid stable record numbers")
        for r in wide_rows(path / "clades.tsv.gz"):
            k = r["id"]
            ordered = tuple(clean[i] for i in r["records"].split(","))
            values = frozenset(ordered)
            ensure(
                k not in self.groups
                and k == "tbg" + signature(values)
                and tuple(sorted(values)) == ordered,
                "record set or identifier differs",
            )
            self.groups[k] = values
            views = tuple(r["views"].split(","))
            ensure(views == tuple(v for v in VIEWS if v in views), "unordered or unknown views")
            for v in views:
                self.views[v].append(k)
            self.positions[k] = views
        ensure(
            len(self.groups) == 8843 and tuple(map(len, self.views.values())) == EXPECTED,
            "historical coverage",
        )

    def registration(self, view):
        ensure(view in self.views, "unknown view")
        return self.registrations[view.split("_", 1)[0]]

    def tree(self, view):
        reg = self.registration(view)
        groups = {k: reg.exact(self.groups[k]) for k in self.views[view]}
        return Index(hierarchy(self.root, reg.units, groups))

    @cached_property
    def older_support(self):
        # Recover G22 both from the G10 scaffold using the original Kew record IDs.
        keep = {r["node"] for r in rows(G23 / "inputs/candidates.tsv.gz") if r["both"] == "1"}
        displayed = Index(
            {"id": r["node"], "parent": r["parent"], "sample": r["id"] if r["sample"] else ""}
            for r in rows(G23 / "inputs/scaffold.tsv.gz")
        )
        ensure(self.anchors == displayed.leaf.keys(), "different anchor tips")
        return {frozenset(displayed.descendants(k)) for k in keep}

    def verify(self):
        stable = set.intersection(*(set(self.views[k]) for k in VIEWS[:16]))
        tested = {k for k in stable if self.groups[k] & self.anchors in self.older_support}
        ensure(
            stable == set(self.views["expanded_stable"])
            and tested == set(self.views["expanded_tested"]),
            "stable subsets",
        )
        for v in VIEWS:
            tree = self.tree(v)
            reg = self.registration(v)
            ensure(tree.leaf.keys() == reg.units.keys(), "not all units present")
            for k in self.views[v]:
                ensure(reg.expand(tree.descendants(k)) == self.groups[k], "wrong record set")
        with gzip.open(ROOT / "site/data/catalog.json.gz", "rt", encoding="utf-8") as stream:
            old = json.load(stream)["rows"]
        seen = set()
        for record, sample, unit, study, *_ in old:
            item = self.records[record]
            ensure(
                record not in seen
                and (item["sample"], item["expanded"], item["study"]) == (sample, unit, study),
                "source sample differs",
            )
            seen.add(record)
        ensure(seen == self.records.keys(), "missing samples")
        for p in REGISTRATIONS:
            print(
                p,
                len(self.registrations[p].units),
                "units",
                len(self.registrations[p].extra),
                "additional",
            )
        print(
            "Verified",
            len(self.records),
            "records",
            len(self.groups),
            "full clades",
            len(self.views),
            "trees",
        )

    def find(self, key, view=None, members=False):
        key = self.samples.get(key, key)
        if key in self.groups:
            scope = self.groups[key]
        elif key in self.units:
            scope = self.units[key]
        else:
            ensure(key in self.records, "supply a tbm, tbu, study sample or tbg")
            scope = frozenset([key])
        out = {"query": key, "size": len(scope), "kew": len(scope & self.anchors)}
        if members or len(scope) <= 12:
            out["members"] = [self.records[x] for x in sorted(scope)]
        if key in self.groups:
            out["views"] = {
                name: self.registration(name).inspect(self.tree(name), scope)
                for name in ([view] if view else VIEWS)
            }
        else:
            out["registration"] = {
                p: [{"unit": u, "records": sorted(reg.units[u])} for u in sorted(reg.touched(scope))]
                for p, reg in self.registrations.items()
            }
        return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--view", choices=VIEWS)
    ap.add_argument("--members", action="store_true")
    ap.add_argument("ID", nargs="?")
    args = ap.parse_args()
    reg = Registry()
    if args.verify:
        reg.verify()
    if args.ID:
        print(dump(reg.find(args.ID, args.view, args.members)), end="")
    elif args.view:
        print(reg.tree(args.view).newick())
    elif not args.verify:
        ap.print_help()


if __name__ == "__main__":
    main()
