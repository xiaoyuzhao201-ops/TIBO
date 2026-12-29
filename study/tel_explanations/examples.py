"""Emit selected cases with exact keys and direct citations. Do not overwrite snapshots."""

import json
import sys
from pathlib import Path

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from tibo.study_explain import Explanations
from tibo.study_windows import WINDOWS
from tibo.study_release import EXPECTED


CASES = {
    "infeasible": "joint strict 7 tbm015165 i10-n09963",
    "two_memberships": "joint strict 6 tbm021496 i10-n09963",
    "control": "joint strict 7 control i10-n09963",
    "missing_arms": "quartet 2.1 z24-loci i10-n00496 b49855e3ed099d2c17476 tbm002004",
    "original_failed": "quartet 2.1 z24-loci i10-n02923 b2e10813dc4f2518755a0 tbm001601",
    "retest_failed": "quartet 2.1 z24-contracted i10-n08258 b5e0c163e91f7a5816aac tbm008235",
    "no_observations": "panel 1.1 z24-loci",
    "measured_zero": "panel 2.1 z24-loci",
    "missing_file": "site 2.1 i10-n02923 b2e10813dc4f2518755a0 tbm001601 8521 133",
    "missing_tip": "site 2.1 i10-n02923 b2e10813dc4f2518755a0 tbm001601 8521 0",
    "unresolved": "site 2.1 i10-n08415 bec33aea327491eb49449 tbm006456 8081 7",
    "root_tie": "root free 1",
    "empty_intersection": "rate li23 drop.li23-s32",
    "untestable": "rate li23 same_source",
    "counterfactual": "rate li23 counterfactual_Ruppia",
    "open_interval": "rate p21 full",
}


def build(atlas):
    examples = {}
    sources = {}
    evidence = {}
    for name, request in CASES.items():
        result = atlas.explain(*request.split())
        for table in result["basis"]:
            for eid in table["evidence"]:
                sid = atlas.book.index[eid]["source"]
                evidence[eid] = sid
                sources[sid] = atlas.book.index[sid]
        examples[name] = {k: result[k] for k in ("argv", "facts", "basis")}
    return dict(release=WINDOWS, document=EXPECTED[WINDOWS], examples=examples,
                evidence=evidence, direct_sources=sources)


if __name__ == "__main__":
    print(json.dumps(build(Explanations()), ensure_ascii=False, indent=2))
