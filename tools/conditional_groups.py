"""Use only the projected pure groups that pass every specified comparison."""
from pathlib import Path
import argparse
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from extend_roster import stores,DATA,check_file,ensure,dump
from tibo.systematics.conditional import pooled


def publish(ext,ports,out,extent=None):
    results,evidence,table,report=pooled(ext,ports,extent)
    stores(out/"decisions.tsv.gz",results)
    stores(out/"evidence.tsv.gz",evidence)
    stores(out/"hierarchy.tsv.gz",table)
    (out/"summary.json").write_text(dump(report))
    print(report)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",type=int,choices=(10,11))
    p.add_argument("--ports",type=Path)
    p.add_argument("--extension",type=Path)
    p.add_argument("--output",type=Path)
    p.add_argument("--verify",type=Path)
    a=p.parse_args()
    name="g"+str(a.series)
    ext=a.extension or DATA/"extensions"/name
    ports=a.ports or DATA/"ports"/name
    with TemporaryDirectory() as d:
        out=a.output or Path(d)
        if a.output:
            out.mkdir(parents=True)
        publish(ext,ports,out)
        if not a.output:
            expected=a.verify or DATA/"conditional"/name
            ensure({x.name:check_file(x) for x in expected.iterdir()}=={x.name:check_file(x) for x in out.iterdir()},
                   "conditional classification differs")
            print("verified")
