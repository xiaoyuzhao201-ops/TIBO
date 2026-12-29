"""TEL 0.16 linked research. Retain the evidence, never promote a conditional fit."""

from hashlib import sha256

from . import ROOT
from .study_conflicts import CONFLICTS, ConflictResources
from .study_files import fetch
from .study_followup import inherit, link, register
from .validate import require

FOLDER = "study/tel_conditions"
INVENTORY = FOLDER + "/bindings.tsv"
INVENTORY_HASH = "70f72aafff8256e83d4492fe54144130d9948ecf9b9fd41f2f0ffab14b01f83c"
CONDITIONS = "p20261229.1"
VERSIONS = {f"g{i}": f"g20261227.{i}" for i in range(46, 64)}


class ConditionResources(ConflictResources):
    def __init__(self, base=ROOT):
        super().__init__(base)
        self.extend(INVENTORY, INVENTORY_HASH)


def normalized_requests(base=ROOT):
    """G46 matrix() emits panel masks and then profile indices under overlapping names."""
    raw = fetch(base, "study/g46/results/requests.tsv.gz")
    require(
        sha256(raw).hexdigest() == "2090d9d54f84b9413b1fe33ef125a81a68102a263b31a6889e9ef3fbd85e5412",
        "changed G46 request matrix",
    )
    header, body = raw.split(b"\n", 1)
    cols = header.split(b"\t")
    return b"\t".join(
        cols[:5] + [b"mask_" + c for c in cols[5:11]] + [b"profiles_" + c for c in cols[11:]]
    ) + b"\n" + body


def extend_conditions(parent, files):
    from .study_conditions_plans import PLANS, REUSED
    from .study_conditions_checks import check

    doc = inherit(parent, CONFLICTS, CONDITIONS)
    register(doc, files, INVENTORY, PLANS, REUSED, VERSIONS)
    require(files.load("g46.normalized.requests") == normalized_requests(files.base),
            "G46 view differs beyond column labels")
    check(files)
    return link(doc, parent, "linked.conditions")
