"""Offline repeat of record resolution and placement or locus screens for the research supplement."""
import argparse
import gzip
from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from tibo.systematics import ensure
from tibo.systematics import registration_audit, corroboration
from tibo.systematics.registrations import DIR, extent_product


def content(path):
    opener = gzip.open if path.suffix==".gz" else open
    digest=sha256()
    with opener(path,"rb") as f:
        for part in iter(lambda:f.read(1024**2),b""):
            digest.update(part)
    return digest.hexdigest()


def manifest(directory):
    return {str(p.relative_to(directory)):content(p) for p in directory.rglob("*")
            if p.is_file() and not p.name.startswith(".")}


def compare(saved,new):
    old, computed=manifest(saved),manifest(new)
    changes=[k for k in sorted(old.keys()|computed.keys()) if old.get(k)!=computed.get(k)]
    ensure(old and not changes,f"changed {saved} {changes}")
    print(saved.name,len(old),"contents matched",flush=True)


def check(step):
    with TemporaryDirectory() as tmp:
        out=Path(tmp)/"trial"
        if step=="joint":
            sys.path.insert(0,str(Path(__file__).resolve().parent))
            from catalogue_pipeline import Combined,views,joint_groups,VERSION
            base=DIR/"expanded"
            c=Combined(base/"base/scores/candidate.tsv.gz",base/"positions",base/"mobile",
                       with_loci=False,extent=base/"extent")
            joint_groups.select(c,VERSION+".expanded",base/"base/hierarchy.tsv.gz",base,out,views(base))
            saved=base/"joint"
        elif step=="pairs":
            registration_audit.build(DIR,out)
            saved=DIR/"registry-eval"
        elif step=="votes":
            corroboration.build(output=out)
            saved=corroboration.FOLDER/"results"
        else:
            out.mkdir()
            extent_product(step,out,progress=print)
            saved=DIR/step/"extent"
        compare(saved,out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--step",action="append",choices=("pairs","votes","paftol","expanded","joint"))
    a=p.parse_args()
    for name in a.step or ("pairs","votes","joint"):
        print("checking",name,flush=True)
        check(name)
