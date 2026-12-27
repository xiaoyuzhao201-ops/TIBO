"""Adversarial cases for direct keys and cross-study placement, without the published tables."""
from unittest import TestCase

from tibo.casebridge import location
from tibo.systematics.genetic import indexed, match
from tibo.systematics.materials import identities
from tibo.systematics.tree import Index


class Keys(TestCase):
    def test_version_is_part_of_identity(self):
        a = identities("kew4", {"accession": "GCA_000441915.1"})
        self.assertEqual(a, {"assembly:GCA_000441915.1"})
        for other in ("GCA_000441915.2", "GCF_000441915.1", "GCA_000441915", "GCA_000441915.0"):
            self.assertFalse(a & identities("nuclear", {"accession": other}))
        self.assertFalse(identities("kew4", {"accession": "PRJNA4501", "voucher": "ERR11"}))

    def test_study_namespace_and_fallback(self):
        for source in ("OneKP", "onekp", "OneKp"):
            self.assertEqual(identities("kew4", {"source": source, "accession": "ABCD"}), {"onekp:ABCD"})
        self.assertFalse(identities("kew4", {"source": "ENA", "accession": "ABCD"}))
        self.assertEqual(identities("onekp", {"sample": "1kp-ABCD", "accession": "ERR123"}), {"onekp:ABCD"})
        self.assertFalse(identities("onekp", {"sample": "1kp-ABCD-1", "accession": "ERR123"}))
        self.assertEqual(identities("chen", {"data_source": "$SRR123"}), {"run:SRR123"})
        self.assertEqual(identities("kew4", {"accession": "ERR1_DRR2_ERR1"}), {"run:ERR1", "run:DRR2"})

    def test_ambiguity_must_be_removed_on_both_sides(self):
        a = {"x": {"e1","e2"}, "y": {"e2"}, "z": {"e3","e4"}, "w": {"e5"}, "blank": set()}
        b = {"p": {"e1"}, "q": {"e2"}, "r": {"e4"}, "s": {"e5"}}
        self.assertEqual(match(a,b), {"z":"r","w":"s"})
        self.assertEqual(match(b,a), {"r":"z","s":"w"})
        self.assertEqual(match(a,b,complete=True), {"w":"s"})
        self.assertEqual(a["x"], {"e1","e2"})

    def test_key_collisions(self):
        for bad in ([dict(k="")], [dict(k="x"),dict(k="x")]):
            with self.assertRaisesRegex(ValueError,"missing or duplicate"):
                indexed(bad,"k",lambda r:r["k"])


class Placement(TestCase):
    @classmethod
    def setUpClass(cls):
        # (((a,b),d),c,e) with d deliberately outside the paired set.
        cls.tree = Index(dict(id=k,parent=p,sample=s) for k,p,s in [
            ("r","",""),("v","r",""),("u","v",""),("a","u","a"),("b","u","b"),
            ("d","v","d"),("c","r","c"),("e","r","e")])
        cls.map = {"A":"a","B":"b","C":"c","E":"e"}

    def test_identical_projection_is_a_chain(self):
        self.assertEqual(location(self.tree,self.map,{"A","B"}), ("ambiguous_chain",["u","v"]))
        self.assertEqual(location(self.tree,{**self.map,"D":"d"},{"A","B"}), ("single_position",["u"]))
        self.assertEqual(location(self.tree,self.map,{"B"}), ("terminal_label",["b"]))
        self.assertEqual(location(self.tree,{"A":"a","C":"c"},{"A"}), ("ambiguous_chain",["a","u","v"]))

    def test_no_evidence_is_distinct_from_incompatibility(self):
        for group,status in [({"D"},"unsampled"),({"A","D"},"singleton_remnant"),
                             (set(self.map),"no_context"),({"A","C"},"crossing"),
                             ({"C","E"},"unresolved")]:
            self.assertEqual(location(self.tree,self.map,group), (status,[]))
