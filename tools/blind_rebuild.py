"""Recreate G4 through G10 with no names, ranks, vouchers, taxonomic references or comparison tables present."""
import csv
import gzip
from hashlib import sha256
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def subset(tmp, path, fields):
    src = ROOT / "data" / path
    dst = tmp / "data" / path
    dst.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(src, "rt", encoding="utf-8", newline="") as fi, gzip.open(
            dst, "wt", encoding="utf-8", newline="") as fo:
        reader = csv.DictReader(fi, delimiter="\t")
        cols = [k for k in fields if k in reader.fieldnames]
        writer = csv.DictWriter(fo, cols, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in reader:
            writer.writerow({k: row[k] for k in cols})
        print(path, reader.line_num - 1, *cols, flush=True)


def replay():
    with tempfile.TemporaryDirectory(prefix="tibo-blind-") as td:
        tmp = Path(td)
        shutil.copytree(ROOT / "tibo", tmp / "tibo", ignore=shutil.ignore_patterns("__pycache__"))
        (tmp / "tools").mkdir()
        shutil.copyfile(ROOT / "tools/rebuild_materials.py", tmp / "tools/rebuild_materials.py")
        for study in ("kew4", "nuclear", "chen", "onekp"):
            base = ("kew4/" if study == "kew4" else "genetic/") + study
            subset(tmp, base + ".tsv.gz", ("id", "parent", "sample", "q1") if study == "kew4"
                   else ("id", "parent", "sample"))
            subset(tmp, base + "_samples.tsv.gz", ("sample",) if study == "onekp"
                   else ("sample", "accession", "data_source", "source"))
        subset(tmp, "reference/registry4.tsv.gz", ("sample", "id"))
        output = tmp / "new.tsv.gz"
        subprocess.run([sys.executable, "-I", "-B", "tools/rebuild_materials.py", "--output", str(output)],
                       cwd=tmp, stdout=subprocess.DEVNULL, check=True)
        actual = output.read_bytes()
        if actual != (ROOT / "data/genetic/material_hierarchy.tsv.gz").read_bytes():
            raise ValueError("G4 hierarchy differs after removing all labels")
        print("OK G4 identical, SHA-256", sha256(actual).hexdigest())
        reg=tmp/"data/registry"
        reg.mkdir()
        for name in ("ena.tsv","source.json"):
            shutil.copyfile(ROOT/"data/registry"/name, reg/name)
        subset(tmp,"genetic/onekp_samples.tsv.gz",("sample","accession"))
        shutil.copyfile(ROOT/"tools/rebuild_registered.py", tmp/"tools/rebuild_registered.py")
        output=tmp/"registered.tsv.gz"
        subprocess.run([sys.executable,"-I","-B","tools/rebuild_registered.py","--output",str(output)],
                       cwd=tmp, stdout=subprocess.DEVNULL, check=True)
        actual=output.read_bytes()
        if actual != (ROOT/"data/registry/hierarchy.tsv.gz").read_bytes():
            raise ValueError("G5 hierarchy differs after removing all labels")
        print("OK G5 identical, SHA-256",sha256(actual).hexdigest())
        subset(tmp,"loci/evidence.tsv.gz",("node","genes","q_ab","strict_mean","strict_after_any_one",
                                          "min_without_one","pooled_q_ab","decisive","gcf"))
        # Deliberately remove even the published Kew q1 column for G9.
        subset(tmp,"kew4/kew4.tsv.gz",("id","parent","sample"))
        output=tmp/"locus.tsv.gz"
        subprocess.run([sys.executable,"-I","-B","tools/rebuild_registered.py","--locus","--output",str(output)],
                       cwd=tmp,check=True,stdout=subprocess.DEVNULL)
        actual=output.read_bytes()
        if actual!=(ROOT/"data/loci/hierarchy.tsv.gz").read_bytes():
            raise ValueError("G9 differs without labels or Kew q1")
        print("OK G9 identical, SHA-256",sha256(actual).hexdigest())
        # G10 uses the coded candidate instead of a published species topology.
        (tmp/"data/kew4/kew4.tsv.gz").unlink()
        for file,cols in (
                ("scores/candidate",("id","parent","sample","q1")),
                ("scores/evidence",("node","genes","q_ab","strict_mean","strict_after_any_one",
                                    "min_without_one","pooled_q_ab","decisive","ab","gcf")),
                ("scores/starts",("start","node","edge","cells_sha256","same_arms","strict_after_any_one")),
                ("omissions/branches",("node","forced","conditional","absent","loo","halves","tenths"))):
            subset(tmp,"inference/"+file+".tsv.gz",cols)
        shutil.copyfile(ROOT/"tools/rebuild_inferred.py",tmp/"tools/rebuild_inferred.py")
        output=tmp/"inferred.tsv.gz"
        subprocess.run([sys.executable,"-I","-B","tools/rebuild_inferred.py","--output",str(output)],
                       cwd=tmp,check=True,stdout=subprocess.DEVNULL)
        actual=output.read_bytes()
        if actual!=(ROOT/"data/inference/hierarchy.tsv.gz").read_bytes():
            raise ValueError("G10 differs without labels or published species topology")
        print("OK G10 identical without published Kew species topology, SHA-256",sha256(actual).hexdigest())
        for study in ("kew4","nuclear","chen","onekp"):
            folder="kew4" if study=="kew4" else "genetic"
            subset(tmp,folder+"/"+study+".tsv.gz",("id","parent","sample","q1","pp1","wastral","LPP","lpp_percent"))
        subset(tmp,"genetic/registry.tsv.gz",("study","sample","id"))
        shutil.copyfile(ROOT/"tools/rebuild_synthesis.py",tmp/"tools/rebuild_synthesis.py")
        output=tmp/"synthesis"
        subprocess.run([sys.executable,"-I","-B","tools/rebuild_synthesis.py","--output",str(output)],
                       cwd=tmp, stdout=subprocess.DEVNULL, check=True)
        for file in ("hierarchy.tsv.gz","additions.tsv","summary.json"):
            actual=(output/file).read_bytes()
            if actual!=(ROOT/"data/synthesis"/file).read_bytes():
                raise ValueError("G6 differs after removing all labels: "+file)
            print("OK G6 identical",file,"SHA-256",sha256(actual).hexdigest())
        output=tmp/"balanced"
        subprocess.run([sys.executable,"-I","-B","tools/rebuild_synthesis.py","--balanced","--output",str(output)],
                       cwd=tmp, stdout=subprocess.DEVNULL, check=True)
        for file in ("hierarchy.tsv.gz","review.tsv","additions.tsv","summary.json"):
            actual=(output/file).read_bytes()
            if actual!=(ROOT/"data/balanced"/file).read_bytes():
                raise ValueError("G7 differs after removing all labels: "+file)
            print("OK G7 identical",file,"SHA-256",sha256(actual).hexdigest())
        shutil.copyfile(ROOT/"tools/rebuild_extent.py", tmp/"tools/rebuild_extent.py")
        focal = output/"hierarchy.tsv.gz"
        output = tmp/"extent"
        subprocess.run([sys.executable,"-I","-B","tools/rebuild_extent.py","--focal",str(focal),
                        "--output",str(output)],cwd=tmp,stdout=subprocess.DEVNULL,check=True)
        for file in ("hierarchy.tsv.gz","units.tsv.gz","bounds.tsv.gz","summary.json","roster.tsv.gz"):
            actual=(output/file).read_bytes()
            if actual != (ROOT/"data/extent"/file).read_bytes():
                raise ValueError("G8 differs after removing all labels: "+file)
            print("OK G8 identical",file,"SHA-256",sha256(actual).hexdigest())


if __name__ == "__main__":
    replay()
