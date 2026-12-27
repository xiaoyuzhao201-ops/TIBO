"""Build G8 without taxon labels. By default compare with the archived results."""
import argparse
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tibo.systematics import check_file, ensure
from tibo.systematics.extent import DIR, OUTPUTS, generate


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="create a new immutable candidate directory")
    parser.add_argument("--focal", type=Path, help="freshly reproduced G7 hierarchy")
    args = parser.parse_args()
    with TemporaryDirectory() as temporary:
        dest = args.output or Path(temporary)
        if args.output:
            dest.mkdir()
        print(generate(dest, lambda *s: print(*s, flush=True), focal=args.focal))
        for f in OUTPUTS:
            digest = check_file(dest/f)
            if not args.output:
                ensure(digest == check_file(DIR/f), "G8 drift in "+f)
            print("OK G8", f, digest)
