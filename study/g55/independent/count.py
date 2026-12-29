"""G55. Independently enumerate all nonroot internal G10 nodes outside the G50 set."""

import argparse
import gzip
import tempfile
from hashlib import sha256
from pathlib import Path

from study.g50.independent.count import compile_cpp, count, require
from tibo.early_decisions import source

HERE = Path(__file__).resolve().parent
EXPECTED = {"z24-loci": 406650352, "onekp-loci": 18472960, "chen-loci": 2484360}


def run(trees=None, out=None):
    path = HERE / "ledger.tsv.gz"
    if trees:
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "challenge"
            compile_cpp("challenge", exe)
            body = count(trees, exe, expected=EXPECTED, complement=True)
        if out is not None:
            with out.open("xb") as f:
                f.write(gzip.compress(body, mtime=0))
        else:
            require(gzip.decompress(path.read_bytes()) == body, "G55 new ledger differs")
    else:
        require(out is None, "need numerical loci")
        body = gzip.decompress(path.read_bytes())
        print("Comparing archived digests only.")
    require(
        body == gzip.decompress(source(HERE.parent / "counts", "ledger.tsv.gz").read_bytes()),
        "G55 primary differs",
    )
    print(sha256(body).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--trees", type=Path)
    p.add_argument("--out", type=Path)
    run(**vars(p.parse_args()))
