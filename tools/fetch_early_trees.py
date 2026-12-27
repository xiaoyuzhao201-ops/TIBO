"""Download only the 698 published Kew 1.1 and 2.1 numeric tree sources in G36."""

import argparse
from hashlib import sha256
from pathlib import Path
from tempfile import NamedTemporaryFile
from time import sleep
from urllib.error import URLError
from urllib.request import Request, urlopen

from tibo.early_kew import originals
from tibo.systematics import ensure


def check(data, row):
    ensure(
        len(data) == int(row["bytes"]) and sha256(data).hexdigest() == row["sha256"],
        "unexpected tree file for " + row["url"],
    )


def obtain(folder, row, *, offline=False, fetch=urlopen):
    target = folder / (row["release"] + "-" + row["gene"] + ".tree")
    if target.exists():
        check(target.read_bytes(), row)
        return 0
    ensure(not offline, "missing " + target.name)
    request = Request(
        row["url"], headers={"User-Agent": "TIBO/1.0 (https://github.com/xiaoyuzhao201-ops/TIBO)"}
    )
    for attempt in range(4):
        try:
            with fetch(request, timeout=60) as response:
                ensure(response.url == row["url"], "source redirected")
                data = response.read(int(row["bytes"]) + 1)
            break
        except (TimeoutError, URLError, ConnectionError):
            if attempt >= 3:
                raise
            sleep(2**attempt)
    check(data, row)
    with NamedTemporaryFile(dir=folder) as tmp:
        tmp.write(data)
        tmp.flush()
        target.hardlink_to(tmp.name)
    return 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--offline", action="store_true", help="only check the stored files")
    args = parser.parse_args()
    sources = originals()
    if not args.offline:
        args.folder.mkdir(parents=True, exist_ok=True)
    downloaded = 0
    for i, row in enumerate(sources.values(), 1):
        downloaded += obtain(args.folder, row, offline=args.offline)
        if i % 25 == 0 or i == len(sources):
            print(f"{i}/{len(sources)} verified, {downloaded} downloaded", flush=True)


if __name__ == "__main__":
    main()
