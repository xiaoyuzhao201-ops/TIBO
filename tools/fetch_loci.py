"""Resume the fixed public Kew 4.0 Newick archive, outside the project.

Only gene-tree topologies and their annotations are requested. The list of
locus IDs and the origin are pinned. No sequence reads or alignment files.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
from pathlib import Path
import re
import subprocess
from tempfile import NamedTemporaryFile

BASE="https://sftp.kew.org/pub/paftol/releases/4.0/tree/gene/"
ROOT=Path(__file__).resolve().parents[1]
INPUT=ROOT/"data/loci"


def get(dest, locus, pinned):
    filename=locus+".tree"
    target=dest/filename
    temporary=None
    try:
        path=target
        if not target.exists():
            with NamedTemporaryFile(dir=dest,delete=False) as f:
                temporary=path=Path(f.name)
            subprocess.run(["curl","--proto","=https","--proto-redir","=https","--fail","--silent",
                            "--show-error","--location","--retry","2","--connect-timeout","20",
                            "--max-time","100","--output",str(path),BASE+filename],check=True)
        data=path.read_bytes()
        digest=sha256(data).hexdigest()
        if not data.strip().startswith(b"(") or not data.strip().endswith(b";") or data.count(b"(")!=data.count(b")"):
            raise ValueError("incomplete Newick")
        if pinned and digest!=pinned[locus]:
            raise ValueError("source changed, leaving pinned files untouched")
        if temporary:
            if target.exists():
                raise FileExistsError(target)
            temporary.rename(target)
        return locus, len(data), digest
    except (OSError, ValueError,subprocess.CalledProcessError) as e:
        return locus, 0, str(e)
    finally:
        if temporary:
            temporary.unlink(missing_ok=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path,help="pre-existing local archive folder")
    args=p.parse_args()
    dest=args.folder.resolve()
    if not dest.is_dir() or dest.is_relative_to(ROOT):
        p.error("choose an existing external archive directory")
    ids=(INPUT/"genes.txt").read_text().splitlines()
    if len(set(ids))!=353 or len(ids)!=353 or not all(re.fullmatch("[0-9]+",x) for x in ids):
        p.error("invalid locus list")
    fixed={}
    if (INPUT/"manifest.tsv").exists():
        with (INPUT/"manifest.tsv").open() as f:
            fixed={r["locus"]:r["sha256"] for r in csv.DictReader(f,delimiter="\t")}
        if fixed.keys()!=set(ids):
            p.error("incomplete checksum list")
    errors=[]
    with ThreadPoolExecutor(2) as workers:
        for x,size,h in workers.map(lambda x:get(dest,x,fixed),ids):
            print(x,size,h,flush=True)
            if not size:
                errors.append(x)
    if errors:
        raise SystemExit("Incomplete loci: "+",".join(errors))
