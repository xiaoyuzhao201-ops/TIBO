from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from tibo import ROOT
from tibo.forest import Forest
from tibo.janssens import add,audit,query
from tibo.notation import read_document,encode,decode
from tibo.research import upgrade,validate,linked,citation,evidence
from tibo.systematics import check_file,tsv


def record(k,p,s,b):
    return dict(id=k,parent=p,sample=s,block=b)


def base():
    return [record("aa","","","a"),record("ab","aa","","a"),record("ax","ab","x","a"),
            record("ay","ab","y","a"),record("az","aa","z","a"),record("bb","","","b"),
            record("bp","bb","p","b"),record("bq","bb","q","b")]


class ForestTest(unittest.TestCase):
    def test_interblock_is_undefined(self):
        t=Forest(base())
        self.assertEqual(t.mrca(["x","y"]),"ab")
        self.assertEqual(t.mrca(["x","y","z"]),"aa")
        self.assertEqual(t.path("ax"),["aa","ab","ax"])
        self.assertEqual(t.descendants("bb"),["p","q"])
        self.assertNotIn("bb",t.path("ax"))
        with self.assertRaisesRegex(ValueError,"between components"):
            t.mrca(["x","p"])
        with self.assertRaisesRegex(ValueError,"unknown"):
            t.mrca(["other"])

    def test_malformed_forest(self):
        for i,k,v in ((-1,"parent","ab"),(0,"parent","ax"),(1,"block",""),(3,"id","bb"),
                      (-1,"sample","x"),(4,"parent","ab"),(2,"parent","")):
            r=base()
            r[i][k]=v
            with self.subTest(change=(i,k,v)),self.assertRaises(ValueError):
                Forest(r)

    def test_restriction_cannot_replace_a_split(self):
        source=Forest(base())
        rows=base()[:5]
        full=Forest(rows)
        full.restriction(source)
        rows[2]["parent"],rows[4]["parent"]="aa","ab"
        with self.assertRaisesRegex(ValueError,"not in original"):
            Forest(rows).restriction(source)
        rows=[rows[0],rows[2],rows[3],rows[4]]
        for r in rows[1:]:
            r["parent"]="aa"
        Forest(rows).restriction(source)
        with self.assertRaisesRegex(ValueError,"changed terminal"):
            Forest(rows[:-1]).restriction(source)

    def test_tel_components(self):
        from tibo.forest import FORMAT
        d=upgrade(read_document(ROOT/"tests/fixtures/modern.tel"),"test.010.forest")
        f=dict(id="forest.test",title=d["genealogies"][0]["title"],scope="plastid",
               interpretation=d["genealogies"][0]["interpretation"],evidence=["test.line"],
               format=FORMAT,boundary="no_interblock_ancestry",blockCount=2,sampleCount=5,nodeCount=8)
        with TemporaryDirectory() as td:
            p=Path(td)
            raw=base()
            for group,body in [("tree",raw),("sample",[dict(sample=r["sample"],block=r["block"]) for r in raw if r["sample"]])]:
                file=p/(group+".tsv")
                file.write_text(tsv(body))
                f[group+"File"]=file.name
                f[group+"Digest"]=check_file(file)
            from shutil import copytree
            copytree(ROOT/"tests/fixtures/toy",p/"tests/fixtures/toy")
            d["genealogies"].append(f)
            validate(d)
            self.assertEqual(decode(encode(d)),d)
            self.assertEqual(linked(d,p)[0]["forest.test"][0].roots,{"a":"aa","b":"bb"})
            f["blockCount"]=1
            with self.assertRaisesRegex(ValueError,"component count"):
                linked(d,p)
            f["blockCount"]=2
            f["boundary"]="connect_by_label"
            with self.assertRaises(ValueError):
                validate(d)
            f["boundary"]="no_interblock_ancestry"
            d["tel"]="0.9.0"
            with self.assertRaises(ValueError):
                validate(d)


class SourceForest(unittest.TestCase):
    def test_all_component_restrictions(self):
        a,b,s,blocks,other=audit()
        self.assertEqual(len(a.roots),283)
        self.assertEqual((len(b.roots),len(b.tips)),(242,24191))
        self.assertEqual(sum(r["strict"]=="1" and r["constraint"]=="within_star" for r in other.values()),11065)

    def test_two_labels_no_between_component_mrca(self):
        self.assertEqual(query(["Zostera marina","j20-s00002"])["status"],"different_components")
        self.assertEqual(query(["Zostera marina","Zostera noltei"])["status"],"within_block")
