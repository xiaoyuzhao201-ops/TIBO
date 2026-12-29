"""Query the public TEL release without a build, network access or a private database."""

import argparse
import json
from functools import cached_property
from pathlib import Path

from . import ROOT
from .kew_prior import expand
from .registry import Registration, hierarchy
from .schema import collections_for
from .study_challenges import decision_id
from .study_groups import records, tags
from .study_release import (
    EXPECTED,
    FOLDERS,
    PUBLIC,
    RESOURCE_TYPES,
    load_public,
    publish,
    stats,
    verify_package,
)
from .systematics.tree import Index
from .validate import require


class Ledger:
    def __init__(self, base=ROOT, release=PUBLIC):
        self.doc = load_public(base, release)
        self.files = RESOURCE_TYPES[release](base)
        self.index = {r["id"]: r for k in collections_for(self.doc["tel"]) for r in self.doc[k]}
        self.kinds = {r["id"]: k for k in collections_for(self.doc["tel"]) for r in self.doc[k]}
        self.decisions = {r["group"]: r for r in self.doc["branchDecisions"]}

    def rows(self, role):
        item = self.index["file." + role]
        require(item["file"] == self.files.files[role][0], "unexpected file role")
        data = self.files.read(role)
        head = next(data, None)
        try:
            require(self.files.scans[role] == item["digest"], "changed research table " + role)
            if head is not None:
                yield head
                yield from data
        finally:
            data.close()

    def row(self, key, fields):
        """Composite keys must be supplied in their declared order."""
        role = key.removeprefix("file.")
        source = self.index.get("file." + role)
        require(
            source and source.get("keys") and len(source["keys"]) == len(fields),
            "unknown table or wrong number of keys",
        )
        value = dict(zip(source["keys"], fields, strict=True))
        for row in self.rows(role):
            if all(row[k] == v for k, v in value.items()):
                return {
                    "file": source["file"],
                    "digest": source["digest"],
                    "key": value,
                    "row": row,
                }
        raise ValueError("row does not exist in " + role)

    @cached_property
    def materials(self):
        return {r["record"]: r for r in self.rows("tel16.records")}

    @cached_property
    def policies(self):
        return {
            r["policy"]: Registration(r["unitColumn"], self.materials.values())
            for r in self.doc["registrations"]
        }

    @cached_property
    def prior(self):
        return {
            r["id"]: records(r["records"])
            for role in ("registry.inputs.clades", "g27.extent.results.extra")
            for r in self.rows(role)
        }

    def material(self, key):
        result = {}
        for name, reg in self.policies.items():
            u = reg.unit.get(key, key)
            if u in reg.units:
                result[name] = {
                    "unit": u,
                    "anchor": reg.anchor.get(u),
                    "records": [self.materials[m] for m in sorted(reg.units[u])],
                }
        require(result, "unknown record or unit")
        return result

    def tree(self, view):
        name = "class." + view.removeprefix("class.")
        if name not in self.kinds and "plan.g40" in self.index:
            from .study_constraints_query import no_tree

            no_tree(self, name)
        require(self.kinds.get(name) == "classifications", "unknown classification")
        item = self.index[name]
        data = self.rows(item["topology"].removeprefix("file."))
        reg = self.policies[self.index[item["registration"]]["policy"]]
        if item["study"] == "plan.g41":
            from .study_sensitivity_views import membership_tree

            tree = Index(
                membership_tree(data, reg, self.index, item["layer"], item["membershipView"])
            )
            require(
                tree.root == item["root"]
                and len(tree.pre) == item["terminals"] + item["groups"] + 1,
                "incorrect G41 classification extent",
            )
        elif "membershipView" in item:
            clades = {
                r["id"]: reg.exact(frozenset(self.prior[r["id"]]))
                for r in data
                if any(item["membershipView"] in tags(r[col]) for col in item["memberColumns"])
            }
            tree = Index(hierarchy(item["root"], reg.units, clades))
        else:
            tree = Index(data)
        return item, tree, reg

    def locate(self, key, view, members):
        info, tree, reg = self.tree(view)
        result = {"classification": info}
        if key.startswith("tbm"):
            require(key in self.materials, "unknown material record")
            leaf = key if info["space"] == "anchors" else reg.unit[key]
            if leaf not in tree.leaf:
                result["state"] = "not_sampled"
                return result
            key = tree.leaf[leaf]
        if key in tree.records:
            result.update(state="displayed", path=tree.path(key), terminals=tree.n(key))
            if members:
                raw = tree.descendants(key)
                result["records"] = raw if info["space"] == "anchors" else sorted(reg.expand(raw))
        elif info["space"] == "anchors":
            require(key.startswith("tbc"), "an anchor tree requires tbm or tbc")
            raw = self.index.get(key, {}).get("records")
            if not raw:
                nodes = list(self.rows("g27.g23.inputs.scaffold"))
                match = next((r for r in nodes if r["id"] == key), None)
                if match:
                    source = Index(
                        {
                            "id": r["node"],
                            "parent": r["parent"],
                            "sample": r["id"] if r["sample"] else "",
                        }
                        for r in nodes
                    )
                    raw = source.descendants(match["node"])
            if raw:
                if set(raw) == reg.base:
                    return dict(result, state="root", path=[tree.root])
                ancestor = tree.mrca(raw)
                crossing = next(
                    (
                        k
                        for k in tree.children[ancestor]
                        if 0 < len(set(tree.descendants(k)).intersection(raw)) < tree.n(k)
                    ),
                    None,
                )
                result.update(state="crossing" if crossing else "compatible", ancestor=ancestor)
                if crossing:
                    result["opponent"] = crossing
            else:
                raise ValueError("anchor set not described in this document")
        elif key.startswith("tbc"):
            require("projectionOf" in info, "view does not define an anchor projection")
            # The coarser view inherits the universe, but its root carries no target ID.
            original = self.locate(key, info["projectionOf"], False)
            root = key == original["classification"]["root"]
            found = (
                tree.root
                if root
                else next((k for k, r in tree.records.items() if r.get("target") == key), None)
            )
            if found:
                result = self.locate(found, view, members)
                if root:
                    result["state"] = "root"
            else:
                result["state"] = "not_displayed"
                result["reason"] = (
                    "anchor_not_displayed"
                    if original["state"] != "displayed"
                    else "no_unique_extension"
                )
            result["target"] = key
            result["anchorView"] = {
                "classification": info["projectionOf"],
                "state": "root" if root else original["state"],
            }
            decision = self.decisions.get(key)
            if decision:
                extension = next(
                    (e for e in decision["extensions"] if e["layer"] == info["layer"]), None
                )
                if extension:
                    result["historicalExtension"] = {"study": "plan.g28", **extension}
                if info["study"] == "plan.g33":
                    result["anchorView"]["decision"] = decision["decision"]
        else:
            require(key.startswith(("tbg", "tbu")), "complete membership required")
            raw = self.index.get(key, {}).get("records")
            if not raw and key.startswith("tbu"):
                raw = next((r.units[key] for r in self.policies.values() if key in r.units), None)
            if not raw:
                raw = self.prior.get(key)
            require(raw, "unknown complete group")
            result["reidentification"] = reg.inspect(tree, frozenset(raw))
        return result

    def panel(self, key, gene, members):
        panel = self.index[key]
        entries = [
            r
            for r in self.rows("g33.inputs.cases")
            if key in (r[z] for z in ("base", "a", "b", "common"))
        ]
        result = {"panel": panel, "contexts": entries}
        if members:
            table = {int(r["left"]): r for r in self.rows("kew3_pair.pairs")}
            arms = expand(self.row("g33.inputs.matrix", [key])["row"], table.keys())
            result["arms"] = {
                z: [table[i]["record"] for i in sorted(ids)] for z, ids in arms.items()
            }
        transition = self.index.get("move." + key)
        if transition:
            result["transition"] = transition
            mapped = {r["runs"]: r["record"] for r in self.rows("kew3_pair.pairs")}
            first = transition["first"]
            result["firstWitness"] = {
                "locus": first["locus"],
                "records": {z: mapped[v] for z, v in zip("xzyd", first["runs"], strict=True)},
            }
        if gene is not None and (transition or self.doc["release"] == PUBLIC):
            require(transition, "no G34 transition on this test")
            result["matched"] = self.row("g34.inputs.matched", [key, gene])
            result["change"] = self.row("g34.results.loci", [key, gene])
        return result

    def decision(self, r, members):
        found = {"branch": r}
        if members:
            seen = {e[k] for e in r["extensions"] for k in ("low", "high") if k in e}
            found["members"] = {k: self.index[k]["records"] for k in [r["group"], *sorted(seen)]}
        found["counterexamples"] = [
            p for p in self.doc["quartetTransitions"] if r["id"] in p["claims"]
        ]
        for e in r["extensions"]:
            if "proof" in e:
                found.setdefault("certificates", {})[e["layer"]] = [
                    s
                    for s in self.rows("g28.independent.certificates")
                    if s["target"] == r["group"]
                    and s["level"] == e["layer"]
                    and s["condition"] == "2"
                ]
        found["earlier"] = {
            role: self.row(role, [r["node"]])["row"]
            for role in ("g27.g25.results.decisions", "g31.results.decisions")
        }
        return found

    def original(self, record):
        # Nodes contracted before G31 N were never G33 trial subjects.
        previous = {}
        for role in (
            "g23.results.decisions",
            "g24.results.decisions",
            "g25.results.decisions",
            "g27.g25.results.decisions",
            "g31.results.decisions",
        ):
            previous[role] = next((r for r in self.rows(role) if r["node"] == record["node"]), None)
        return {
            "scaffold": record,
            "earlier": previous,
            "state": "root" if not record["parent"] else "outside_g33_candidates",
        }

    def citation_chain(self, *items):
        seen = set()
        pending = [self.index[e]["source"] for item in items for e in item.get("evidence", ())]
        for item in items:
            if self.kinds.get(item.get("id")) == "sources":
                pending.append(item["id"])
            elif self.kinds.get(item.get("id")) == "evidence":
                pending.append(item["source"])
        while pending:
            k = pending.pop()
            if k not in seen:
                seen.add(k)
                pending.extend(self.index[k].get("dependsOn", ()))
        return [s for s in self.doc["sources"] if s["id"] in seen]

    def query(self, key, *, view=None, members=False, gene=None, where=(), sources=False):
        if gene is not None:
            require(
                gene
                and not (view or where)
                and self.kinds.get(key.removeprefix("move.")) == "quartetPanels",
                "--gene requires a G33 test ID and no --view or --row",
            )
        if where:
            result = self.row(key, where)
            if sources:
                if key.removeprefix("file.") in ("g40.results.paths", "g41.results.paths"):
                    from .study_constraints_query import origins

                    result["direct"] = origins(self, [result["row"]])
                result["sources"] = self.citation_chain(
                    self.index["file." + key.removeprefix("file.")]
                )
            return result
        if key.startswith("i10-n"):
            if decision_id(key) in self.index:
                key = self.index[decision_id(key)]["group"]
            else:
                original = self.row("g27.g23.inputs.scaffold", [key])["row"]
                if not view and not original["sample"]:
                    result = self.original(original)
                    if sources:
                        result["sources"] = self.citation_chain(
                            self.index["file.g27.g23.inputs.scaffold"],
                            *(self.index["file." + f] for f, s in result["earlier"].items() if s),
                        )
                    return result
                key = original["id"]
        if key.startswith("move."):
            require(self.kinds.get(key) == "quartetTransitions", "unknown transition record")
            key = self.index[key]["test"]
        if ":" in key and key not in self.index:
            source, sample = key.split(":", 1)
            matches = [
                k
                for k, v in self.materials.items()
                if (v["study"], v["sample"]) == (source, sample)
            ]
            require(len(matches) == 1, "provide the recorded study and exact sample code")
            key = matches[0]
        result = {}
        if view:
            result = self.locate(key, view, members)
        elif key.startswith(("tbm", "tbu")):
            result["registration"] = self.material(key)
        elif key in self.decisions or self.kinds.get(key) == "branchDecisions":
            r = self.decisions.get(key) or self.index[key]
            result = self.decision(r, members)
            key = r["id"]
        elif self.kinds.get(key) == "quartetPanels":
            result = self.panel(key, gene, members)
        elif key.startswith("tbg"):
            entry = self.index.get(key)
            raw = entry["records"] if entry else self.prior.get(key)
            require(raw, "unknown group")
            result = {
                "group": key,
                "recordCount": len(raw),
                "transfers": [e for e in self.doc["reidentifications"] if e["group"] == key],
                "targets": [
                    dict(node=r["node"], **e)
                    for r in self.doc["branchDecisions"]
                    for e in r["extensions"]
                    if key in (e.get("low"), e.get("high"))
                ],
            }
            if members:
                result["records"] = raw
        elif key in self.index:
            result = {"collection": self.kinds[key], "record": self.index[key]}
        else:
            raise ValueError("unknown key. Use an exact TEL ID, a G33 node or STUDY:SAMPLE")
        if self.doc["release"] != PUBLIC:
            from .study_followup_query import supplement

            extra = supplement(self, key, result, gene)
            if "plan.g40" in self.index:
                from .study_constraints_query import supplement as constraints

                extra.update(constraints(self, key, result, sources))
            if "plan.g41" in self.index:
                from .study_sensitivity_query import supplement as treatments

                extra.update(treatments(self, key, result))
            if "plan.g42" in self.index:
                from .study_positions_query import supplement as placements

                extra.update(placements(self, key, result))
            if "plan.g43" in self.index:
                from .study_conflicts_query import supplement as conflicts

                extra.update(conflicts(self, key, result))
            if extra:
                result["followup"] = extra
        if sources:
            items = [self.index[key]] if key in self.index else []
            items.extend(self.index[tag] for tag in result.get("followup", ()))
            if key.startswith(("tbm", "tbu")):
                items.append(self.index["file.tel16.records"])
            if key.startswith("tbg") and key not in self.index:
                items += [
                    self.index["file." + x]
                    for x in ("registry.inputs.clades", "g27.extent.results.extra")
                ]
            items.extend(result[k] for k in ("transition", "classification") if k in result)
            items.extend(result.get("counterexamples", ()))
            items.extend(result.get("transfers", ()))
            if "historicalExtension" in result:
                items.append(self.index["plan.g28"])
            result["sources"] = self.citation_chain(*items)
        return result

    def placements(self, panel, layer, treatment, root="0", cost="1:1", sources=False):
        from .study_positions_query import query

        return query(self, panel, layer, treatment, root, cost, sources)

    def choice(self, panel, layer, plan, sources=False):
        from .study_conflicts_query import choice

        return choice(self, panel, layer, plan, sources)

    def subset(self, layer, treatment, mask, root="0", cost="1:1", sources=False):
        from .study_conflicts_query import subset

        return subset(self, layer, treatment, mask, root, cost, sources)

    def histories(self, view, trait, coverage, root, cost):
        selected = self.doc["formProfiles" if trait == "author_form" else "historyProfiles"]
        values = [
            r
            for r in selected
            if r["view"] == view
            and r["traitCode"] == trait
            and r["coverage"] == coverage
            and (not root or root == r["root"])
            and (
                not cost
                or cost
                == (r["cost"] if "cost" in r else str(r["costGain"]) + ":" + str(r["costLoss"]))
            )
        ]
        require(values, "no profile with these conditions")
        return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "key", nargs="?", help="TEL ID, G33 node, ordered test, tbm, tbu, tbc, tbg or STUDY:SAMPLE"
    )
    parser.add_argument(
        "--base", type=Path, default=ROOT, help="A checkout containing the study directory"
    )
    parser.add_argument(
        "--release",
        choices=tuple(FOLDERS),
        default=PUBLIC,
        help="Use this research edition. The default remains %(default)s",
    )
    action = parser.add_mutually_exclusive_group()
    action.add_argument(
        "--check",
        action="store_true",
        help="Reconstruct and check every table and both serializations",
    )
    action.add_argument(
        "--generate", type=Path, help="Write the verified TEL encodings to a new directory"
    )
    action.add_argument("--views", action="store_true")
    action.add_argument("--history", help="G29 observation view, e.g. g27_working_linked")
    action.add_argument(
        "--placements",
        nargs=3,
        metavar=("PANEL", "LAYER", "TREATMENT"),
        help="G42 distribution, e.g. common strict native",
    )
    action.add_argument("--view", help="Inspect this material or clade in one of --views")
    action.add_argument(
        "--choice",
        nargs=3,
        metavar=("PANEL", "LAYER", "PLAN"),
        help="G44 maximal split plan, e.g. g40 working 0",
    )
    action.add_argument(
        "--subset",
        nargs=3,
        metavar=("LAYER", "TREATMENT", "MASK"),
        help="G45 subset of additional branches, e.g. strict native 0",
    )
    action.add_argument(
        "--row", nargs="+", help="Values for the compound key of the table named by KEY"
    )
    parser.add_argument("--trait", default="marine")
    parser.add_argument("--coverage", default="all")
    parser.add_argument("--root", choices=("free", "0", "1"))
    parser.add_argument("--cost")
    parser.add_argument("--gene", help="Locus on a G34 transition or any follow-up test")
    parser.add_argument(
        "--members", action="store_true", help="Include the actual raw record identifiers"
    )
    parser.add_argument("--sources", action="store_true")
    args = parser.parse_args()
    try:
        if args.check or args.generate:
            value = (
                verify_package(args.base, args.release)
                if args.check
                else publish(args.generate, args.base, args.release)
            )
        else:
            atlas = Ledger(args.base, args.release)
            if args.views:
                value = atlas.doc["classifications"]
            elif args.history:
                value = atlas.histories(
                    args.history, args.trait, args.coverage, args.root, args.cost
                )
            elif args.placements:
                require(
                    not args.key
                    and not args.gene
                    and not args.members
                    and args.trait == "marine"
                    and args.coverage == "all",
                    "--placements accepts a panel, layer, treatment, --root, --cost and --sources",
                )
                value = atlas.placements(
                    *args.placements, args.root or "0", args.cost or "1:1", args.sources
                )
            elif args.choice or args.subset:
                require(
                    not (args.key or args.gene or args.members)
                    and args.trait == "marine"
                    and args.coverage == "all",
                    "supply the three requested arguments and optionally --sources",
                )
                if args.choice:
                    require(not (args.root or args.cost), "G44 is independent of trait models")
                    panel, layer, plan = args.choice
                    value = atlas.choice(panel, layer, int(plan), args.sources)
                else:
                    layer, treatment, mask = args.subset
                    value = atlas.subset(
                        layer,
                        treatment,
                        int(mask),
                        args.root or "0",
                        args.cost or "1:1",
                        args.sources,
                    )
            elif args.key:
                value = atlas.query(
                    args.key,
                    view=args.view,
                    members=args.members,
                    gene=args.gene,
                    where=args.row,
                    sources=args.sources,
                )
            else:
                require(not (args.view or args.row or args.gene), "provide a key")
                value = stats(atlas.doc)
        print(
            json.dumps(
                {"release": args.release, "document": EXPECTED[args.release], "result": value},
                indent=2,
                ensure_ascii=False,
            )
        )
    except (ValueError, KeyError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
