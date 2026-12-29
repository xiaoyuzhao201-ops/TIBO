"""Generate deterministic numeric tables, or compare their decompressed bytes."""

from contextlib import ExitStack
from gzip import GzipFile
from hashlib import sha256
from pathlib import Path

from .history import check


def digest(path):
    source = GzipFile(path, "rb") if path.suffix == ".gz" else path.open("rb")
    h = sha256()
    with source:
        for chunk in iter(lambda: source.read(1024**2), b""):
            h.update(chunk)
    return h.hexdigest()


def destination(path):
    if path is None:
        return
    path.mkdir(exist_ok=True, parents=True)
    check(not any(path.iterdir()), ("output directory must be empty", path))


class Tables:
    def __init__(self, directory, output=None, omitted=()):
        self.omitted = frozenset(omitted)
        check("manifest.tsv" not in self.omitted, "manifest must be kept")
        self.directory = Path(directory)
        self.output = output
        self.manifest = []

    def table(self, name, header, rows):
        columns = header.split()
        h = sha256()
        n = 0
        store = name not in self.omitted
        with ExitStack() as stack:
            if store and self.output is not None:
                f = stack.enter_context((self.output / name).open("xb"))
                if name.endswith(".gz"):
                    f = stack.enter_context(
                        GzipFile(
                            filename="", fileobj=f, mode="wb", compresslevel=6, mtime=0
                        )
                    )

            def write(row):
                check(len(row) == len(columns), (name, "length", row))
                data = ("\t".join(map(str, row)) + "\n").encode("ascii")
                check(
                    data.count(b"\t") == len(columns) - 1
                    and data.count(b"\n") == 1
                    and b"\r" not in data,
                    ("invalid TSV", row),
                )
                h.update(data)
                if store and self.output is not None:
                    f.write(data)

            write(columns)
            for row in rows:
                write(row)
                n += 1
        if self.output is None and (store or (self.directory / name).exists()):
            check(
                digest(self.directory / name) == h.hexdigest(), ("table mismatch", name)
            )
        print(name, n, flush=True)
        self.manifest.append((name, n, h.hexdigest()))
