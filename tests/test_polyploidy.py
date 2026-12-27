"""Conservative transfer of published evidence. No name-based edge selection."""
from collections import Counter
import unittest

from tibo import ROOT
from tibo.markers import pedigree
from tibo.polyploidy import Published
from tibo.polyploidy_report import ancestry,map_branch
from tibo.research import citation,evidence
from tibo.systematics import DATA,GEN,rows
from tibo.systematics.tree import Index


class Polyploidy(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p=Published()

    def test_source_tree(self):
        p=self.p
        subset=Index(rows(GEN/"onekp.tsv.gz"))
        clades={frozenset(subset.descendants(k)):k for k in subset.pre}
        self.assertEqual(len(clades),1383)
        root=p.tree.mrca(set(subset.tips))
        self.assertEqual(set(p.tree.descendants(root)),set(subset.tips))
        descendants={frozenset(p.tree.descendants(k)):k for k in p.tree.pre}
        self.assertTrue(clades.keys()<=descendants.keys())
        self.assertEqual(len(p.tree.pre),2355)
        for m in p.markers:
            leaves=set(p.tree.descendants(m["node"]))
            hit=leaves.intersection(subset.tips)
            if m["scope"]=="within":
                self.assertEqual(m["one_kp"],clades[frozenset(leaves)])
            elif m["scope"]=="ancestral":
                self.assertEqual(hit,set(subset.tips))
            else:
                self.assertFalse(hit)

    def test_marker_index(self):
        p=self.p
        self.assertEqual(Counter(m["style"] for m in p.markers),dict(red=59,yellow=185,square=15))
        self.assertEqual(Counter(r["scope"] for r in p.events.values()),dict(within=182,ancestral=1,external=61))
        self.assertEqual(Counter(v["orthopipe_agreement"] for v in p.links.values()),
                         dict(exact=168,subset=23,partial=2,disjoint=51))
        for k,ev,links in (("SALAα","kp19.wgd.201","389,390"),("SPPOα","kp19.wgd.219","424,425")):
            detail=p.detail(k)
            self.assertEqual(detail["event"],ev)
            self.assertEqual(detail,p.detail(ev))
            self.assertEqual(detail["links"]["orthopipe_found"],links)
            self.assertEqual(detail["links"]["orthopipe_agreement"],"disjoint")
            self.assertEqual(len(detail["files"]),5)
            hits=[s for a in detail["analyses"].values() for s in a if s["explicit_for"]]
            self.assertEqual(bool(hits),k=="SALAα")
        with self.assertRaises(ValueError):
            p.detail("none")

    def test_same_branch(self):
        p=self.p
        counts=Counter(e["node"] for e in p.events.values())
        self.assertEqual(Counter(counts.values()),{1:232,2:6})
        paths=list(ancestry(p))
        self.assertEqual(len(paths),1178)
        self.assertEqual(sum(r["hypotheses"] for r in paths),sum(int(m["descendants"]) for m in p.events.values()))
        self.assertTrue(any("OLEUα+OLEUβ" in r["groups"] for r in paths))
        self.assertTrue(all(r["retention"]=="unknown" for r in paths))

    def test_restricted_positions(self):
        binary=Index(rows(ROOT/"tests/fixtures/toy/gene-reference.tsv"))
        fan=Index(rows(ROOT/"tests/fixtures/toy/tree.tsv"))
        links=dict(x="xX",y="yY",z="zZ")
        for target,members,expected in [(binary,"xy","equal_material"),(binary,"xz","crossing"),
                (binary,"xyz","no_context"),(binary,"w","unsampled"),(binary,"wx","singleton_remnant"),
                (binary,"wxy","single_position"),(fan,"xy","unresolved")]:
            self.assertEqual(map_branch(target,links,set(members))["status"],expected)
        self.assertEqual(map_branch(binary,dict(x="xX",z="zZ"),{"x"})["positions"],2)
        with self.assertRaises(ValueError):
            map_branch(binary,dict(x="xX",w="xX"),{"w"})


class Pedigree(unittest.TestCase):
    def test_local_coordinates(self):
        self.assertEqual((DATA/"pedigrees.tsv").read_bytes(),(ROOT/"docs/research/85-pedigrees.tsv").read_bytes())
        doc={k:[] for k in "sources evidence taxa references traits organisms observations states changes events".split()}
        pedigree(doc,citation,evidence)
        self.assertEqual([len(doc[k]) for k in ("events","changes","states","observations","organisms","references")],
                         [19,21,21,21,7,5])
        self.assertEqual({c["id"] for c in doc["changes"] if c["meaning"]=="observed"},{"ath.delta.815","ath.delta.816"})
        self.assertEqual({c["id"] for c in doc["changes"] if c["meaning"]=="inferred"},
                         {e["changes"][0] for e in doc["events"]})
        evidence_index={e["id"]:e for e in doc["evidence"]}
        obs={o["id"]:o for o in doc["observations"]}
        for event in doc["events"]:
            self.assertEqual(event["organisms"],[obs[event["observations"][0]]["material"]])
            self.assertEqual(event["knowledge"],"A")
            matches=[evidence_index[k]["records"][0]["equals"] for k in event["evidence"] if "records" in evidence_index[k]]
            self.assertEqual(len(matches),2)
            self.assertEqual(set(matches),{"238" if event["id"]=="ath.change" else event["id"].split(".")[-1]})
