"""Physical resources for the linked-studies-1 research release.

The external inventory is fixed in the code, independently of any TEL payload.
Only the inventory selects filenames. A document can never initiate a path read.
"""

import csv
import gzip
import io
from contextlib import contextmanager
from hashlib import sha256
from operator import itemgetter
from pathlib import Path

from .study_validation import safe_path
from .validate import require

INVENTORY = "study/tel16/bindings.tsv"
INVENTORY_HASH = "8b850a4f7433db20c747b613d3f9ddfa79b64e321331523f6e15e955e771da89"
MAX_BYTES = 72 * 1024**2


def resolved(base, relative):
    path = Path(base).resolve(strict=True)
    for part in safe_path(relative).parts:
        path = path / part
        require(not path.is_symlink(), "unexpected symbolic link in research path")
    require(path.is_file(), "missing research file " + relative)
    return path


def fetch(base, name):
    path = resolved(base, name)
    opener = gzip.open if name.endswith(".gz") else open
    with opener(path, "rb") as stream:
        data = stream.read(MAX_BYTES + 1)
    require(0 < len(data) <= MAX_BYTES, "research table size out of range")
    return data


@contextmanager
def reader(data):
    original = csv.field_size_limit()
    try:
        csv.field_size_limit(max(1 << 22, original))
        with io.TextIOWrapper(io.BytesIO(data), encoding="utf-8-sig", newline="") as text:
            yield csv.reader(text, delimiter="\t", strict=True)
    finally:
        csv.field_size_limit(original)


def dimensions(data, keys, name):
    with reader(data) as stream:
        header = next(stream, [])
        require(
            header and len(header) == len(set(header)) and all(c.strip() for c in header),
            f"{name} ambiguous header",
        )
        require(
            keys and len(keys) == len(set(keys)) and set(keys) <= set(header), f"{name} invalid keys"
        )
        key = itemgetter(*(header.index(col) for col in keys))
        seen = set()
        for i, fields in enumerate(stream, 2):
            if len(fields) != len(header):
                raise ValueError(f"{name} wrong number of columns in record {i}")
            identity = key(fields)
            if identity in seen:
                raise ValueError(f"{name} duplicate compound key at record {i}")
            seen.add(identity)
        return header, len(seen)


class Resources:
    def __init__(self, base):
        self.base = Path(base)
        raw = fetch(self.base, INVENTORY)
        require(sha256(raw).hexdigest() == INVENTORY_HASH, "research inventory changed")
        self.files = {}
        self.plans = {}
        with reader(raw) as stream:
            require(next(stream) == ["role", "file", "plans", "keys"], "inventory header")
            for role, path, plans, keys in stream:
                require(role not in self.files, "duplicate table role")
                self.files[role] = (path, keys.split(","))
                self.plans[role] = plans.split(",")
        self.scans = {}

    def load(self, role):
        name, _ = self.files[role]
        raw = fetch(self.base, name)
        digest = sha256(raw).hexdigest()
        require(digest == self.scans.setdefault(role, digest), "changed during read " + name)
        return raw

    def read(self, role):
        with reader(self.load(role)) as stream:
            cols = next(stream)
            for fields in stream:
                yield dict(zip(cols, fields, strict=True))

    def describe(self, role):
        path, keys = self.files[role]
        data = self.load(role)
        cols, n = dimensions(data, keys, path)
        return {
            "id": "file." + role,
            "evidence": ["ev16." + s.removeprefix("plan.") for s in self.plans[role]],
            "file": path,
            "media": "tsv",
            "compression": "gzip" if path.endswith(".gz") else "plain",
            "digestOf": "uncompressed_bytes",
            "digest": self.scans[role],
            "bytes": len(data),
            "rowCount": n,
            "columns": cols,
            "keys": keys,
        }

    def declarations(self):
        return [self.describe(k) for k in self.files]
