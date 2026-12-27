"""Semantic guardrails at TEL 0.2 system boundaries."""
import copy
from pathlib import Path
import tempfile
import unittest
from jsonschema import Draft202012Validator
from tibo import ROOT
from tibo.schema import SCHEMA, COLLECTIONS
from tibo.notation import encode,decode,read_document
from tibo.store import connect,ingest,export,trace,backup
from tibo.event_ops import EventAlgebra
from tibo.extended import run_model
from tibo.research import assemble_current,verify_resources,upgrade
from tibo.validate import validate,ordering,canonical

FIX=ROOT/"tests/fixtures"


def item(doc,kind,key):
    return next(r for r in doc[kind] if r["id"]==key)


class Modern(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixture=read_document(FIX/"modern.tel")

    def setUp(self):
        self.d=copy.deepcopy(self.fixture)

    def reject(self,message):
        with self.assertRaisesRegex(ValueError,message):
            validate(self.d)

    def test_both_codecs(self):
        Draft202012Validator.check_schema(SCHEMA)
        self.assertEqual((FIX/"modern.tel").read_text(),encode(self.d))
        self.d["sources"][0]["title"]="café # \u2028 # 中文 📖\n\t"
        self.assertEqual(decode(" # reader\r\n"+encode(self.d).replace("\n","\r\n")+"# end"),self.d)
        self.assertEqual(verify_resources(self.d),{"tree.demo":3,"table":3})
        with self.assertRaises(ValueError):
            decode(encode(self.d).replace("TEL 0.2.0","TEL 9.9.9"))

    def test_bad_lines(self):
        header="TEL 0.2.0 synthetic test.004\n"
        for wrong in ['sources xx {"x":1,"x":1}','events zz {"id":"zz"}',"evidence xx []","nonsense x {}",
                      'nodes aa {"a":NaN}', 'nodes', 'sources xx {']:
            with self.subTest(wrong=wrong),self.assertRaisesRegex(ValueError,'line 2'):
                decode(header+wrong)

    def test_legacy_roundtrip_and_migration(self):
        d=read_document(FIX/"synthetic.tel.json")
        self.assertEqual(d,decode(encode(d)))
        u=validate(upgrade(d,"test.004"))
        self.assertNotIn("traits",d)
        self.assertNotEqual(u["release"],d["release"])
        with self.assertRaises(ValueError):
            upgrade(d,d["release"])
        d["traits"]=[]
        with self.assertRaises(ValueError):
            validate(d)

    def test_posterior(self):
        q=run_model(self.d,"fit")
        self.assertAlmostEqual(q["nodes"]["root"][0],0.5)
        self.assertEqual(run_model(self.d,"cost")["cost"],1)
        item(self.d,"states","posterior")["value"]["weights"]={"off":0.7,"on":0.3}
        self.reject("posterior drift")

    def test_unknown_as_observed(self):
        item(self.d,"states","gap").update(status="observed")
        self.reject("unknown state")

    def test_missing_as_absent(self):
        item(self.d,"reconstructions","fit")["code"]["na"]=["off"]
        self.reject("missing observation")

    def test_bad_model(self):
        item(self.d,"reconstructions","cost")["costs"]=[[0,1],[1,1]]
        self.reject("transition costs")

    def test_organism_scope(self):
        self.d["populations"][0]["taxon"]="ty"
        self.reject("mixed population")

    def test_weights(self):
        item(self.d,"lineages","mixed")["parents"][0].pop("weight")
        self.reject("lineage weights")

    def test_inheritance_cycle(self):
        item(self.d,"lineages","aa")["parents"]=[dict(lineage="mixed",evidence=["test.line"])]
        self.reject("ancestry cycle")

    def test_concurrent_groups(self):
        rep,prior=ordering(["aa","bb","cc","dd"],[("aa","bb","simultaneous"),("cc","dd","simultaneous"),
                                               ("bb","cc","precedes")])
        self.assertIn(rep["aa"],prior[rep["dd"]])
        for link in ("precedes","unordered"):
            with self.assertRaises(ValueError):
                ordering(["aa","bb","cc"],[("aa","bb","simultaneous"),("bb","cc","precedes"),("cc","aa",link)])

    def test_homology(self):
        self.assertEqual(EventAlgebra(self.d).equivalence("delta","other.delta")["status"],"compatible")
        self.d["homologies"][0]["targetEnd"]=4
        self.reject("unequal exact spans")

    def test_uncertain_homology(self):
        self.d["homologies"][0]["mode"]="candidate"
        self.assertNotIn(EventAlgebra(self.d).equivalence("delta","other.delta")["status"],
                         ("compatible","equal_descriptor"))

    def test_unsafe_paths(self):
        for p in ("../x","/tmp/x","http://host","folder/../../a","C:\\x"):
            with self.subTest(path=p):
                self.d["matrices"][0]["file"]=p
                self.reject("unsafe resource")

    def test_resources_are_real_constraints(self):
        self.d["genealogies"][0]["treeDigest"]="a"*64
        validate(self.d)
        with self.assertRaisesRegex(ValueError,"digest mismatch"):
            verify_resources(self.d)

    def test_file_anchor(self):
        self.d["lineages"][-1]["anchor"]="other"
        with self.assertRaisesRegex(ValueError,"unknown lineage"):
            verify_resources(self.d)

    def test_projection_scope(self):
        self.d["projections"][0]["status"]="compatible"
        self.reject("name-only")

    def test_counterevidence(self):
        self.d["hypotheses"][0]["contrary"]=["test.line"]
        self.reject("counterevidence")

    def test_temporal(self):
        self.d["temporal"][0]["points"][0]["probability"]=0.9
        self.reject("time weights")

    def test_fossil_constraints(self):
        self.d["temporal"][1].update(older=1)
        self.reject("time bound semantics")

    def test_linked_backup(self):
        with tempfile.TemporaryDirectory() as temp:
            path=Path(temp)/"copy.sqlite"
            with connect(":memory:") as db:
                self.assertTrue(ingest(db,self.d))
                self.assertFalse(ingest(db,self.d))
                self.assertEqual(db.execute("select count(*) from state_assertions").fetchone()[0],5)
                self.assertEqual(db.execute("select count(*) from gene_trees").fetchone()[0],1)
                self.assertTrue(trace(db,"test.002","mixed"))
                backup(db,path)
            with connect(path) as db:
                self.assertEqual(export(db,"test.002"),self.d)


class Current(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d=assemble_current()

    def check_edit(self,kind,key,message,**change):
        d=copy.deepcopy(self.d)
        item(d,kind,key).update(change)
        with self.assertRaisesRegex(ValueError,message):
            validate(d)

    def test_resources(self):
        self.assertEqual(verify_resources(self.d)["gen.expanded"],20475)
        self.assertEqual(decode(encode(self.d)),self.d)
        self.assertEqual(len(self.d["temporal"]),200)
        self.assertEqual(len({r["subject"] for r in self.d["temporal"]}),193)

    def test_current_g7_representations(self):
        self.assertEqual(self.d["tel"],"0.15.0")
        self.assertEqual(item(self.d,"genealogies","gen.balanced")["nodeCount"],32604)
        self.assertEqual(item(self.d,"matrices","matrix.balanced")["sourceMatrix"],"matrix.kew4")
        self.assertIn("ev.g7.order",item(self.d,"hypotheses","hyp.joint.tbc95a9aab559872f7e2dc3")["contrary"])
        self.assertEqual(item(self.d,"metrics","restio.k.q1")["value"],0.989063)
        self.check_edit("matrices","matrix.ena","original complete",sourceMatrix="matrix.ena")
        self.check_edit("matrices","matrix.ena","occurrence register",digest="1"*64)
        self.check_edit("matrices","matrix.synthesis","original complete",sourceMatrix="matrix.chen")
        self.check_edit("reconstructions","soft.ena.main","binary transition",costs=[[0,0],[1,0]])

    def test_audit_trails(self):
        with connect(":memory:") as db:
            ingest(db,self.d)
            a=trace(db,self.d["release"],"inv0")
            self.assertTrue({"direct","projection","hypothesis","genealogy"}<={r["role"] for r in a})
            self.assertIn("descriptor",{r["role"] for r in trace(db,self.d["release"],"inv1")})
            self.assertTrue(all(r["basis"] and r["provenance_group"] for r in a))

    def test_citations(self):
        self.assertEqual(len([e for e in self.d["events"] if e["knowledge"]=="A"]),19)
        self.assertEqual(item(self.d,"changes","ath.delta")["end"],9373643)
        self.assertEqual(item(self.d,"events","willow.change")["knowledge"],"B")
        self.check_edit("changes","ath.delta","observation or unknown",meaning="observed")
        self.check_edit("changes","ath.delta","resolved reference",reference="willow.ref")

    def test_no_individual_promotion(self):
        self.check_edit("projections","inv.place","individual occurrence",event="willow.change")
        self.check_edit("projections","inv.place","individual occurrence",event="ath.change")

    def test_no_false_precision(self):
        self.check_edit("observations","rice.reads","exact proportions",sampled=dict(
            fractions={"base.t":.82,"base.c":.18},count=142,precision="exact",unit="reads"))
        self.check_edit("states","rice.fractions","frequency statement",value=dict(type="distribution",
            weights={"base.t":.8,"base.c":.2}))
        self.check_edit("states","rice.fractions","reconstruction provenance",status="reconstructed")

    def test_partial_l0(self):
        self.check_edit("structures","willow.report","a partial L0",events=["inv1"])
        self.check_edit("structures","d69","observed contrast",direction="polarized")
        self.check_edit("structures","willow.report","substitution width",size=dict(unit="bp",value=5,precision="reported"))

    def test_fossil_mrca(self):
        d=copy.deepcopy(self.d)
        d["temporal"][0]["calibration"]["samples"]=["s01033","s17123"]
        with self.assertRaisesRegex(ValueError,"fossil MRCA"):
            verify_resources(d)
