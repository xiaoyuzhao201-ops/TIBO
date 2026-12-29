"""G39. Recover one frozen G10 partition from descendants, G28 blocks and G29's actual subset."""

from collections import defaultdict

from . import ROOT
from .systematics import ensure, rows
from .systematics.compare import signature
from .systematics.tree import Index

STUDY = ROOT / "study"
HOME = STUDY / "g39"
AUDIT = HOME / "independent"
G28 = STUDY / "g28/results"
G27 = STUDY / "g27/g23/inputs"
NODE = "i10-n00065"
LAYERS = ("working", "strict")
PRIMARY = ("z24-loci", "onekp-loci", "chen-loci")
PANELS = (
    *PRIMARY[:2],
    "z24-raw",
    "z24-contracted",
    "z24-retained",
    "z24-literal",
    "onekp-uncontracted",
)
PEERS = {"z24": "nuclear", "onekp": "onekp", "chen": "chen"}
LIMITS = {"nuclear": 9524, "onekp": 1178, "chen": 95}  # Includes uncoloured external tips.


def peer(panel):
    return PEERS[panel.partition("-")[0]]


def base(panel):
    return "z24-loci" if panel == "z24-literal" else panel


def scaffold(kew):
    def nodes():
        for r in rows(G27 / "scaffold.tsv.gz"):
            if r["sample"]:
                ensure(kew[int(r["left"])] == r["id"], "G10 record does not match G28")
            yield {"id": r["node"], "parent": r["parent"], "sample": r["id"] if r["sample"] else ""}

    t = Index(nodes())
    ensure(set(t.tips) == set(kew.values()) and len(t.pre) == 40949, "G10 backbone")
    return t


def block_chain(claim, sets, block):
    """Verify each original interval, including any zero-width bands at the ends."""
    intervals = [tuple(sets[k] for k in pair.split("/")) for pair in claim["bands"].split(",")]
    low = end = intervals[0][0]
    steps = []
    for left, right in intervals:
        ensure(left == end and left <= right, "broken chain")
        delta = right - left
        keys = {block[u] for u in delta}
        ensure({u for u, b in block.items() if b in keys} == delta, "partial optional block")
        if keys:
            steps.append(keys)
        end = right
    ensure(1 + sum((1 << len(s)) - 1 for s in steps) == int(claim["ways"]), "G28 cardinality")
    # Only this focal node may use the independent-block closed form below.
    ensure(len(steps) == 1, "G39 needs exactly one positive-width interval")
    return low, end - low


class Design:
    def __init__(self):
        catalogue = {r["record"]: r for r in rows(STUDY / "voucher2/incidence.tsv.gz")}
        self.records, self.blocks, self.sampling = {}, {}, {}
        assigned, references, kew = {}, defaultdict(dict), {}
        for r in rows(G28 / "units.tsv.gz"):
            u, members = r["unit"], r["records"].split(",")
            ensure(u == "tbu" + signature(members) and u not in self.records, "G28 unit")
            self.records[u] = members
            tips = {}
            for m in members:
                item = catalogue[m]
                s, tip = item["study"], int(item["tip"])
                ensure(
                    m not in assigned and s not in tips, "duplicated record or study within unit"
                )
                tips[s] = m, tip
                assigned[m] = u
            if r["anchor"]:
                a, k = tips.pop("kew4")
                ensure(a == r["anchor"] and k not in kew and not r["block"], "anchor mismatch")
                kew[k] = a
                for s, (_, tip) in tips.items():
                    references[s, "same_unit"][a] = tip
            else:
                ensure("kew4" not in tips and r["block"], "extra unit with a Kew anchor")
                self.blocks[u] = r["block"]
                self.sampling[u] = tips
        ensure(
            len(assigned) == len(catalogue) == 30770 and len(self.records) == 22005,
            "missing records",
        )
        ensure(len(kew) == 20475 and len(self.blocks) == 1530, "registration scope")
        seen = defaultdict(dict)
        for r in rows(G27 / "matching.tsv.gz"):
            s, policy = r["peer"], r["policy"]
            if policy not in ("literal_runs", "same_unit"):
                continue
            a, tip = kew[int(r["left"])], int(r["right"])
            ensure(
                references[s, "same_unit"].get(a) == tip and a not in seen[s, policy], "G27 edge"
            )
            seen[s, policy][a] = tip
        ensure(all(seen[k] == v for k, v in references.items()), "incomplete registration")
        references["nuclear", "literal_runs"] = seen["nuclear", "literal_runs"]
        self.references = references
        self.tree = t = scaffold(kew)
        selected = {
            r["unit"]
            for r in rows(STUDY / "g29/trees/nodes.tsv.gz")
            if r["view"] == "g28_working" and r["unit"]
        }
        core = {assigned[a] for a in t.descendants(NODE)}
        ensure(len(core) == 301 and len(selected) == 362 and core <= selected, "G29 subset")
        self.low = selected
        self.options = {}
        self.claims = {r["layer"]: r for r in rows(G28 / "claims.tsv.gz") if r["node"] == NODE}
        sets = {
            r["key"]: set(filter(None, r["units"].split(","))) for r in rows(G28 / "sets.tsv.gz")
        }
        for layer in LAYERS:
            c = self.claims[layer]
            present = [
                r["id"] for r in rows(STUDY / f"g37/results/{layer}.tsv.gz") if r["source"] == NODE
            ]
            ensure(present == [c["target"]] and c["status"] == "many", "G37 retention")
            fixed, options = block_chain(c, sets, self.blocks)
            ensure(core | fixed == selected and not options & selected, "G29 and G28 differ")
            for name, bound, units in (
                ("low", "min", selected),
                ("high", "max", selected | options),
            ):
                ensure(
                    self.group(units) == c[name] and int(c[bound + "_units"]) == len(units),
                    "G28 boundary",
                )
            self.options[layer] = options
        ensure(self.options["working"] < self.options["strict"], "G28 optional members")
        self.floating = sorted(set.union(*self.options.values()))
        ensure(not self.samples("chen-loci"), "unexpected Chen candidate")
        ensure(
            all("chen" not in self.sampling[u] or u in selected for u in self.blocks),
            "Chen outside base",
        )

    def group(self, units):
        return "tbg" + signature(r for u in units for r in self.records[u])

    def samples(self, panel):
        name = peer(panel)
        return {u: self.sampling[u][name] for u in self.floating if name in self.sampling[u]}

    def zones(self, panel):
        t = self.tree
        policy = "literal_runs" if panel == "z24-literal" else "same_unit"
        ref = self.references[peer(panel), policy]

        def tips(node):
            return {ref[a] for a in t.descendants(node) if a in ref}

        path = t.path(NODE)
        left, right = map(tips, t.children[NODE])
        rings = []
        for k in reversed(path[1:]):
            (sibling,) = (x for x in t.children[t.parent[k]] if x != k)
            rings.append(tips(sibling))
        c, *outer = rings
        d = set().union(*outer)
        near = [z for z in rings if z]
        ensure(
            len(ref) == len(left | right | c | d) == sum(map(len, (left, right, c, d))),
            "anchor overlap",
        )
        if not self.samples(panel):
            ensure(panel == "chen-loci" and not c and not d, "empty panel")
            return left, right, c, d, set()
        ensure(len(near) >= 2 and near[0] == c, "C* needs a separate I question")
        return left, right, c, d, near[1]

    def questions(self, panel):
        left, right, c, d, dstar = self.zones(panel)
        a = left | right
        # Colours are in order of the partner of e for A, B and C.
        questions = {"O": (a, c, d), "I": (c, left, right), "Ostar": (a, c, dstar)}
        if peer(panel) == "onekp":
            ensure(left == {579, 584} and not right, "unexpected OneKP partition")
            questions.update(O579=({579}, c, d), O584=({584}, c, d), Iprojected=(c, {579}, {584}))
        return questions
