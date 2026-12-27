"""Recompute the retained hierarchy from raw tables, without generated artifacts."""
from collections import defaultdict
from itertools import combinations
import unittest

from tibo.systematics import GEN, REF, rows
from tibo.systematics.classify import Classification


def accepted_keys():
    names = defaultdict(list)
    for row in rows(REF / "wcvp_names.tsv.gz"):
        names[row["taxon_name"]].append(row)
    quarantine = {r["wcvp_id"] for r in rows(REF.parent / "parent_audit.tsv")}
    keys = {}
    for name, entries in names.items():
        if len(entries) != 1 or len(name.split()) != 2:
            continue
        r = entries[0]
        wid = r["plant_name_id"]
        if (r["taxon_rank"] == "Species" and r["taxon_status"] == "Accepted"
                and r["accepted_plant_name_id"] == wid and wid not in quarantine):
            keys[name] = wid
    return keys


def projected(tree, labels, bits):
    """Accumulate masks by walking from each selected tip towards the root."""
    masks = defaultdict(int)
    for node, r in tree.items():
        bit = bits.get(labels.get(r["sample"]))
        if bit:
            while node:
                masks[node] |= bit
                node = tree[node]["parent"]
    return {node: mask for node, mask in masks.items() if 1 < mask.bit_count() < len(bits)}


class BackboneAudit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.result = Classification()

    def test_missing_labels_are_not_counterevidence(self):
        result = self.result
        self.assertEqual([result.summary[s]["flagged"] for s in ("nuclear", "plastid", "chen", "onekp")],
                         [2, 2, 19, 9])
        by_key = {(r["study"], r["field"], r["label"]): r for r in result.audit}
        root = by_key["onekp", "ref_clade", "Angiosperms"]
        self.assertEqual((root["status"], root["n"]), ("clade", 692))
        malpighiales = by_key["nuclear", "ref_order", "Malpighiales"]
        self.assertEqual((malpighiales["status"], malpighiales["unknown_extra"]), ("incomplete", 3))
        for field, expected in (("ref_family", 31), ("ref_order", 27)):
            cases = [r for r in result.audit if r["study"] == "onekp" and r["field"] == field and r["extra"]]
            self.assertEqual(len(cases), expected)
            for r in cases:
                self.assertEqual(r["unknown_extra"], r["extra"], r["label"])
                self.assertEqual(r["status"], "incomplete", r["label"])
                self.assertFalse(r["definite_crossing"], r["label"])

    def test_frozen_strict_projection_and_contraction(self):
        studies = ("nuclear", "plastid", "chen", "onekp")
        names = accepted_keys()
        exclusions = {r["sample"] for r in rows(REF / "check_samples.tsv")}
        labels, trees = {}, {}
        for study in studies:
            trees[study] = {r["id"]: r for r in rows(GEN / (study + ".tsv.gz"))}
            buckets = defaultdict(list)
            for r in rows(GEN / (study + "_samples.tsv.gz")):
                if r["sample"] not in exclusions and not r.get("possible_issues"):
                    if r["scientific_name"] in names:
                        buckets[names[r["scientific_name"]]].append(r["sample"])
            labels[study] = {v[0]: k for k, v in buckets.items() if len(v) == 1}

        result = self.result
        states = defaultdict(dict)
        for left, right in combinations(studies, 2):
            pair = left + "-" + right
            a, b = ({name: tip for tip, name in labels[s].items()} for s in (left, right))
            common = a.keys() & b.keys()
            actual = [(r["wcvp"], r["left"], r["right"]) for r in result.links if r["pair"] == pair]
            self.assertCountEqual(actual, [(k, a[k], b[k]) for k in common])
            bits = {k: 1 << i for i, k in enumerate(sorted(common))}
            x, y = (projected(trees[s], labels[s], bits) for s in (left, right))
            alternate = set(y.values())
            summary = next(r for r in result.comparisons if r["pair"] == pair and r["mode"] == "strict")
            self.assertEqual(summary["common"], len(set(x.values()) & alternate))
            if left == "nuclear":
                for node, mask in x.items():
                    if mask in alternate:
                        states[node][right] = "shared"
                    elif any(mask & other and mask & ~other and other & ~mask for other in alternate):
                        states[node][right] = "conflict"
                    else:
                        states[node][right] = "unresolved"

        source = trees["nuclear"]
        keep = {k for k, r in source.items() if r["sample"] or not r["parent"] or
                (float(r["q1"]) > 0.5 and "conflict" not in states[k].values())}
        self.assertEqual(len(keep), 9512 + 1 + 5174)
        for r in result.decisions:
            node = r["node"]
            self.assertEqual(bool(r["retained"]), node in keep)
            for other in studies[1:]:
                self.assertEqual(r[other], states[node].get(other, "unassessed"), (node, other))
        ids = {r["source_node"]: r["id"] for r in result.classification}
        self.assertEqual(ids.keys(), keep)
        for row in result.classification:
            ancestor = source[row["source_node"]]["parent"]
            while ancestor and ancestor not in keep:
                ancestor = source[ancestor]["parent"]
            self.assertEqual(row["parent"], ids.get(ancestor, ""))
