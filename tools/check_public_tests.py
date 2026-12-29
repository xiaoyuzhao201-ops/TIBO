"""Run the source checkout's tests without assuming access to the local collection.

Only the named historical tests with a missing documented input are excluded.
The standard unittest discovery entry point is unchanged for full audits.
"""

import csv
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def leaves(suite):
    for test in suite:
        if isinstance(test, unittest.TestSuite):
            yield from leaves(test)
        else:
            yield test


def collect():
    sys.path.insert(0, str(ROOT))
    discovery = unittest.defaultTestLoader.discover(str(ROOT / "tests"))
    with (ROOT / "tests/collection_inputs.tsv").open(encoding="utf-8") as records:
        dependencies = {}
        for r in csv.DictReader(records, delimiter="\t"):
            name = r["suite"]
            path = Path(r["required_input"])
            if name in dependencies or path.parts[0] != "data" or ".." in path.parts:
                raise ValueError(r)
            dependencies[name] = path
    missing = set(dependencies)
    selected = unittest.TestSuite()
    excluded = []
    for t in leaves(discovery):
        name = t.id()
        cls = name.rsplit(".", 1)[0]
        key = name if name in dependencies else cls
        missing.discard(key)
        if key in dependencies and not (ROOT / dependencies[key]).is_file():
            excluded.append((name, dependencies[key]))
            continue
        selected.addTest(t)
    if missing:
        raise ValueError(f"Unrecognized collection tests {sorted(missing)}")
    return selected, excluded


if __name__ == "__main__":
    if Path.cwd() != ROOT:
        raise SystemExit("Run from the repository root")
    selected, excluded = collect()
    for name, path in excluded:
        print(f"Collection only  {name}  {path}")
    print(
        f"Selected {selected.countTestCases()} tests. Excluded {len(excluded)} missing-input cases.",
        flush=True,
    )
    if "--list" in sys.argv[1:]:
        for t in leaves(selected):
            print(t.id())
    else:
        result = unittest.TextTestRunner(
            verbosity=2 if "-v" in sys.argv[1:] else 1
        ).run(selected)
        raise SystemExit(not result.wasSuccessful())
