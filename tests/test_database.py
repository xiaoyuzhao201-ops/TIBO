import copy
import unittest
import tempfile
from pathlib import Path
from tibo import ROOT
from tibo.store import connect, ingest, export, backup
from tibo.validate import parse


class Storage(unittest.TestCase):
    def setUp(self):
        self.d = parse(ROOT/"tests/fixtures/synthetic.tel.json")

    def test_versioned_import(self):
        release = self.d["release"]
        with connect(":memory:") as db:
            self.assertTrue(ingest(db,self.d))
            self.assertFalse(ingest(db,self.d))
            self.assertEqual(export(db,release),self.d)
            self.assertEqual(db.execute("select count(*) from branches").fetchone()[0],3)
            self.assertEqual(db.execute("select count(distinct provenance_group) from evidence_lines").fetchone()[0],1)
            count = db.execute("select count(*) from objects").fetchone()[0]
            second = copy.deepcopy(self.d)
            second["taxa"][1]["latin"]="revised"
            with self.assertRaisesRegex(ValueError,"immutable"):
                ingest(db,second)
            second["release"]="test.002"
            ingest(db,second)
            self.assertEqual(db.execute("select count(*) from objects").fetchone()[0],count+1)
            self.assertEqual(db.execute("select id from scientific_diff where old_release=?",(release,)).fetchall(), [("ty",)])
            self.assertEqual(export(db,release),self.d)
            self.assertEqual(export(db,"test.002"),second)

    def test_migration_backup_restore(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/"saved.db"
            with connect(":memory:") as db:
                ingest(db,self.d)
                backup(db,path)
                with self.assertRaises(FileExistsError):
                    backup(db,path)
            with connect(path) as db:
                self.assertEqual(export(db,self.d["release"]),self.d)
                self.assertEqual(db.execute("pragma user_version").fetchone()[0],5)

    def test_wrong_database_left_untouched(self):
        import sqlite3
        for tag in (0,0x5449424F):
            with tempfile.TemporaryDirectory() as folder:
                p=Path(folder)/"index.sqlite"
                db=sqlite3.connect(p)
                db.execute(f"PRAGMA application_id={tag}")
                db.execute("create table unrelated(item)")
                db.commit()
                db.close()
                before=p.read_bytes()
                with self.assertRaisesRegex(ValueError,"not a TEL database"):
                    with connect(p):
                        self.fail("accepted wrong database")
                self.assertEqual(before,p.read_bytes())

    def test_corruption_detected(self):
        with connect(":memory:") as db:
            ingest(db,self.d)
            db.execute("UPDATE objects SET body='{}'")
            with self.assertRaisesRegex(ValueError, "checksum"):
                export(db,self.d["release"])

    def test_reference_graph_corruption(self):
        with connect(":memory:") as db:
            ingest(db,self.d)
            db.execute("DELETE FROM links")
            with self.assertRaisesRegex(ValueError,"reference graph mismatch"):
                export(db,self.d["release"])

    def test_reordered_members_detected(self):
        with connect(":memory:") as db:
            ingest(db,self.d)
            db.execute("UPDATE members SET ordinal=ordinal+1000 WHERE kind='taxa'")
            with self.assertRaisesRegex(ValueError,"member ordering"):
                export(db,self.d["release"])
