"""Generate TEL material sets and scoped trees from the public tables."""

from collections import defaultdict

from .registry import VIEWS, Registration, hierarchy
from .study_validation import RECORD, checksum, signature
from .systematics.tree import Index
from .validate import require

POLICIES = ("previous", "expanded", "scoped")
VOUCHER = {"tbm009489", "tbm019281"}
LEVELS = ("working", "strict")


def tags(text):
    return set(text.split(",")) if text else set()


def records(raw):
    return [f"tbm{int(i):06d}" for i in raw.split(",")]


def _declare(doc, number, key, **fields):
    doc["classifications"].append(
        dict(id="class." + key, study=f"plan.g{number}", evidence=[f"ev16.g{number}"], **fields)
    )


def register(doc, files):
    lines = list(files.read("tel16.records"))
    by = {r["record"]: r for r in lines}
    subjects = {(r["study"], r["sample"]) for r in lines}
    require(
        len(lines) == len(subjects) == len(by) == 30770 and all(RECORD.fullmatch(x) for x in by),
        "publication record universe",
    )
    for original, line in zip(files.read("registry.inputs.records"), lines, strict=True):
        require(
            original == {k: v for k, v in line.items() if k != "scoped"}, "registration source mismatch"
        )
    units = {}
    regs = {}
    predecessor = None
    for name, g, n in zip(POLICIES, (18, 20, 27), (22729, 22006, 22005), strict=True):
        reg = Registration(name, lines)
        regs[name] = reg
        require(len(reg.base) == 20475 and len(reg.units) == n, "unexpected registration extent")
        for k, raw in reg.units.items():
            require(
                raw == units.setdefault(k, raw) and len(raw) == len({by[i]["study"] for i in raw}),
                "unit collision or duplicate within-study membership",
            )
        entry = {
            "id": "reg." + name,
            "evidence": [f"ev16.g{g}"],
            "policy": name,
            "reference": "kew4",
            "table": "file.tel16.records",
            "unitColumn": name,
            "recordCount": len(by),
            "anchorCount": len(reg.base),
            "unitCount": len(reg.units),
            "universe": signature(by),
            "anchors": signature(reg.base),
            "partition": checksum(sorted(reg.unit.items())),
        }
        if predecessor:
            entry["predecessor"] = predecessor
        predecessor = entry["id"]
        doc["registrations"].append(entry)
    require(
        {k for k, r in by.items() if r["expanded"] != r["scoped"]} == VOUCHER
        and regs["scoped"].units[by["tbm009489"]["scoped"]] == VOUCHER,
        "incorrect direct-run correction",
    )
    kept = set()
    for item in files.read("g28.results.units"):
        u = item["unit"]
        require(
            u not in kept
            and sorted(regs["scoped"].units[u]) == item["records"].split(",")
            and regs["scoped"].anchor.get(u, "") == item["anchor"],
            "incomplete unit projection",
        )
        kept.add(u)
    require(kept == regs["scoped"].units.keys(), "omitted material unit")
    return regs, by


def historical_groups(files, reg):
    """Recover the group universe without using site labels or any local archive."""
    values = {}
    appearances = defaultdict(set)
    for source in ("registry.inputs.clades", "g27.extent.results.extra"):
        for row in files.read(source):
            key = row["id"]
            r = records(row["records"])
            require(
                r == sorted(set(r))
                and set(r) <= reg.unit.keys()
                and key == "tbg" + signature(r)[:20]
                and key not in values,
                "historical clade signature",
            )
            values[key] = frozenset(r)
            for view in tags(row.get("views", "")):
                appearances[view].add(key)
    require(len(values) == 8929 and appearances.keys() == set(VIEWS), "old tree coverage")
    info = {}
    for row in files.read("g27.extent.results.groups"):
        k = row["id"]
        require(
            signature(values[k]) == row["records_sha"]
            and len(values[k]) == int(row["n"])
            and tags(row["history"]) == {v for v in VIEWS if k in appearances[v]},
            "member ledger disagrees",
        )
        info[k] = row
    require(info.keys() == values.keys(), "missing historical group")
    return values, appearances, info


def historical_views(doc, files, regs, values, appearances, info):
    """Read each membership column under its own policy. Reconstruct rooted trees."""
    layers = defaultdict(set)
    for k, row in info.items():
        for level in LEVELS:
            old, fresh = (tags(row[level + "_" + part]) for part in ("old", "unique"))
            require(
                not old & fresh and old <= tags(row["history"]) and old | fresh <= set(VIEWS),
                "membership range",
            )
            for view in old | fresh:
                layers[view, level].add(k)
    counts = {(r["view"], r["layer"]): int(r["groups"]) for r in files.read("g27.extent.results.trees")}
    projected = {
        (r["view"], r["layer"]): int(r["full_branches"])
        for r in files.read("g26.results.summary")
        if r["policy"] == "projected"
    }
    for view in VIEWS:
        policy = view.split("_", 1)[0]
        reg = regs[policy]
        for level in ("history", *LEVELS):
            if level == "history":
                members = appearances[view]
                tag = view
                number = 18 if policy == "previous" else 21 if view == "expanded_joint" else 20
                table = "registry.inputs.clades"
                names = ["views"]
            else:
                members = layers[view, level]
                tag = f"g26.{view}.{level}"
                number = 26
                table = "g27.extent.results.groups"
                names = [level + "_" + part for part in ("old", "unique")]
                require(len(members) == projected[view, level], "G26 projected size")
            require(len(members) == counts[view, level], "historical tree size")
            clades = {k: reg.exact(values[k]) for k in members}
            tree = Index(hierarchy(reg.root, reg.units, clades))
            require(
                tree.leaf.keys() == reg.units.keys()
                and all(reg.expand(tree.descendants(k)) == values[k] for k in members),
                "invalid membership tree",
            )
            _declare(
                doc,
                number,
                tag,
                registration="reg." + policy,
                topology="file." + table,
                root=tree.root,
                terminals=len(tree.tips),
                groups=len(members),
                space="units",
                layer="historical" if level == "history" else level,
                window=view,
                membershipView=view,
                memberColumns=names,
            )


class Groups:
    def __init__(self, registries):
        self.regs = registries
        self.groups = {}
        self.trees = {}
        self.sources = {}
        self.projections = {}
        self.whole = {}

    def remember(self, k, raw, g):
        scope = k[:3]
        members = sorted(raw)
        sig = signature(members)
        reg = self.regs["scoped"]
        require(
            k == scope + sig[:20]
            and scope in {"tbc", "tbg"}
            and len(members) > 1
            and set(members) < (reg.base if scope == "tbc" else reg.unit.keys()),
            "bad declared group",
        )
        entry = self.groups.setdefault(
            k,
            {
                "id": k,
                "space": "anchors" if scope == "tbc" else "records",
                "signature": sig,
                "records": members,
                "evidence": [],
            },
        )
        require(entry["records"] == members, "group identifier collision")
        ev = f"ev16.g{g}"
        if ev not in entry["evidence"]:
            entry["evidence"].append(ev)

    def scaffold(self, files, by):
        data = list(files.read("g27.g23.inputs.scaffold"))
        require(data == list(files.read("g23.inputs.scaffold")), "scaffold changed during registration")
        self.sources = {r["node"]: r["id"] for r in data}
        self.tips = {int(r["left"]): r["id"] for r in data if r["left"]}
        tree = Index(
            {"id": r["node"], "parent": r["parent"], "sample": r["id"] if r["sample"] else ""}
            for r in data
        )
        require(
            tree.leaf.keys() == self.regs["scoped"].base and len(self.tips) == len(tree.tips),
            "wrong anchor scaffold",
        )
        for row in data:
            if row["sample"]:
                require(
                    by[row["id"]]["sample"] == row["sample"]
                    and row["sample"] == f"k4-s{int(row['left']):05d}",
                    "wrong scaffold tip",
                )
            else:
                require(
                    row["id"] == "tbc" + signature(tree.descendants(row["node"]))[:20],
                    "bad anchor signature",
                )
        self.anchor = tree


def topologies():
    """(plan, analysis window, ID, role, layer, coarser than, anchor projection of)"""
    for prefix in ("", "g27."):
        for n in (23, 24, 25):
            plan = 27 if prefix else n
            window = f"g{n}" if prefix else "primary"
            name = prefix + f"g{n}"
            for layer in ("working", "replicated", "challenged") if n == 23 else LEVELS:
                if n == 23:
                    before = {
                        "working": None,
                        "replicated": name + ".working",
                        "challenged": name + ".replicated",
                    }[layer]
                else:
                    level = "challenged" if n == 24 and layer == "strict" else layer
                    before = prefix + f"g{n - 1}.{level}"
                yield plan, window, name + "." + layer, name + ".results." + layer, layer, before, None
    for layer in LEVELS:
        yield 28, "joint", "g28." + layer, "g28.results." + layer, layer, None, "g27.g25." + layer
    for n, window in ((31, "s"), (31, "n"), (33, "mn")):
        for level in LEVELS:
            for whole in (False, True):
                stem = f"g{n}."
                sub = window + "." if n == 31 else ""
                suffix = ("whole." if whole else "") + level
                before = "g31.n." + suffix if n == 33 else ("g28." if whole else "g27.g25.") + level
                projected = stem + sub + level if whole else None
                yield (
                    n,
                    window,
                    stem + sub + suffix,
                    stem + "results." + (sub + suffix).replace(".", "_"),
                    level,
                    before,
                    projected,
                )


def classify(doc, files, groups):
    for n, window, key, table, level, before, projection in topologies():
        policy = "scoped" if n >= 27 else "expanded"
        reg = groups.regs[policy]
        tree = Index(files.read(table))
        root = reg.root if projection else "tbc" + signature(reg.base)[:20]
        require(
            tree.root == root
            and tree.leaf.keys() == (reg.units.keys() if projection else reg.base)
            and all(tip == k for tip, k in tree.leaf.items()),
            f"wrong topology extent {key}",
        )
        inside = set(tree.records) - set(tree.tips) - {root}
        extra = {}
        if projection:
            extra["projectionOf"] = "class." + projection
            matched = {}
            for k in inside:
                row = tree.records[k]
                target = row["target"]
                raw = reg.expand(tree.descendants(k))
                anchors = raw & reg.base
                require(
                    target in groups.trees[projection]
                    and groups.sources[row["source"]] == target
                    and k == "tbg" + signature(raw)[:20]
                    and target == "tbc" + signature(anchors)[:20]
                    and anchors == set(groups.anchor.descendants(row["source"]))
                    and target not in matched,
                    "invalid projection of full clade " + key,
                )
                require(groups.whole.setdefault(k, raw) == raw, "full group identifier collision")
                matched[target] = k
            groups.projections[key] = matched
        else:
            for k, row in tree.records.items():
                require(groups.sources[row["source"]] == k, "source node mismatch")
                if k in inside:
                    require(
                        set(tree.descendants(k)) == set(groups.anchor.descendants(row["source"])),
                        "changed candidate membership " + key,
                    )
        if before:
            extra["contractionOf"] = "class." + before
            require(inside <= groups.trees[before], "a contraction cannot create a new group")
        groups.trees[key] = inside
        _declare(
            doc,
            n,
            key,
            registration="reg." + policy,
            topology="file." + table,
            root=root,
            terminals=len(tree.tips),
            groups=len(inside),
            space="units" if projection else "anchors",
            layer=level,
            window=("g31." + window if n == 31 else window),
            **extra,
        )
    for prefix in ("g24", "g25", "g27.g24", "g27.g25", "g31.n", "g31.s", "g33"):
        require(
            groups.trees[prefix + ".strict"] <= groups.trees[prefix + ".working"],
            "strict group outside working",
        )


def transfers(doc, files, groups, values, appearances, info):
    """All splits, all crossings, all compatible placements and exact controls.

    The complete matrix, including repeated exact transfers, remains a bound
    resource. Construct the target tree per model and classify on its units.
    """
    old = groups.regs["previous"]
    new = groups.regs["expanded"]
    cuts = {k: new.split(raw) for k, raw in values.items()}
    blocked = set()
    for r in files.read("tel_registry.blocked"):
        k = r["group"]
        raw = values[k]
        old.exact(raw)
        groups.remember(k, raw, 20)
        require(
            k not in blocked
            and cuts[k]
            and cuts[k] == r["units"].split(",")
            and len(cuts[k]) == int(r["cuts"]),
            "wrong split list",
        )
        blocked.add(k)
        blockers = [
            {"unit": u, "inside": sorted(new.units[u] & raw), "outside": sorted(new.units[u] - raw)}
            for u in cuts[k]
        ]
        added = sum(len(new.base.intersection(u["outside"])) for u in blockers)
        derived = sum(
            len(tags(info[k][layer + "_" + part])) for layer in LEVELS for part in ("old", "unique")
        )
        historic = len(tags(info[k]["history"]))
        require(
            (added, historic, derived, len(raw), len(raw & old.base))
            == tuple(int(r[c]) for c in ("add_anchors", "history", "g26", "records", "anchors")),
            "incorrect split count",
        )
        doc["reidentifications"].append(
            {
                "id": "cut." + k,
                "evidence": ["ev16.g20", "ev16.g26"],
                "study": "plan.g20",
                "group": k,
                "original": "reg.previous",
                "target": "reg.expanded",
                "state": "split",
                "blockers": blockers,
                "addedAnchors": added,
                "olderViews": historic,
                "derivedViews": derived,
            }
        )
    require({k for k, v in cuts.items() if v} == blocked and len(blocked) == 226, "missing split unit")
    raw_rows = defaultdict(list)
    for r in files.read("registry.results.comparisons"):
        raw_rows[r["from"], r["to"], r["model"]].append(r)
    require(len(raw_rows) == 16, "missing transfer model")
    for (source, target, model), observed in sorted(raw_rows.items()):
        reg = groups.regs[target]
        n = 18 if target == "previous" else 20
        left = appearances[source + "_" + model]
        right = appearances[target + "_" + model]
        require(
            {r["group"] for r in observed} == left and len(left) == len(observed), "unexamined clade"
        )
        tree = Index(hierarchy(reg.root, reg.units, {k: reg.exact(values[k]) for k in right}))
        control = min(left & right)
        for r in observed:
            k = r["group"]
            raw = values[k]
            require(len(raw) == int(r["records"]), "changed clade size")
            if k in right:
                require(
                    r["status"] == "exact" and r["mrca"] == k and int(r["extra_units"]) == 0,
                    "lost shared membership",
                )
                if k != control:
                    continue
            else:
                result = reg.inspect(tree, raw)
                require(result["status"] == r["status"], "incorrect transfer status")
                if r["status"] == "split_unit":
                    require(
                        k in blocked
                        and int(r["count"]) == len(cuts[k])
                        and r["unit"] == cuts[k][0]
                        and tags(r["inside"]) == set(result["inside"])
                        and tags(r["outside"]) == set(result["outside"]),
                        "wrong split witness",
                    )
                    continue
                require(
                    result["mrca"] == r["mrca"] and result["extra_units"] == int(r["extra_units"]),
                    "changed complete ancestor",
                )
            fields = {}
            if r["status"] == "crossing":
                require(
                    all(
                        result[q] == r[q]
                        for q in ("branch", "intersection", "target_only", "other_only")
                    ),
                    "incorrect crossing witness",
                )
                fields = {
                    "common": r["intersection"],
                    "onlyGroup": r["target_only"],
                    "onlyOther": r["other_only"],
                    "opponent": r["branch"],
                }
            groups.remember(k, raw, n)
            doc["reidentifications"].append(
                dict(
                    id=f"transfer.{source}.{model}.{k}",
                    study=f"plan.g{n}",
                    evidence=["ev16.g18", "ev16.g20"],
                    group=k,
                    original="reg." + source,
                    target="reg." + target,
                    state=r["status"],
                    model=model,
                    **fields,
                )
            )


def assemble_groups(doc, files):
    regs, by = register(doc, files)
    groups = Groups(regs)
    values, appearances, info = historical_groups(files, regs["previous"])
    historical_views(doc, files, regs, values, appearances, info)
    transfers(doc, files, groups, values, appearances, info)
    groups.scaffold(files, by)
    classify(doc, files, groups)
    return groups
