"""Independent G77 audit: raw G28 bands and empirical restoration from one added unknown."""

import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
sys.path.insert(0, str(STUDY.parent))
from study.g40.constraints.audit import baseline
from study.g40.constraints.history import Universe, check, read
from study.g41.constraints.audit import FOCUS
from study.g42.independent.positions import project as template
from study.g42.independent.scores import ROOTS, select
from study.g57.independent.geometry import chains_of
from study.g62.independent import canonical, pareto
from study.g62.independent.slices import restrict
from study.g66.independent.check import effects, project
from tibo.marine_projection import coding


def verify_domains(labels, domains):
    u = Universe(STUDY)
    _, claims, edits = effects(u)
    for layer in ("working", "strict"):
        whole = baseline(u, layer)[0]
        frame = whole.frame
        model = template(whole, "g40", layer, STUDY / "g40/scores/blocks.tsv.gz")
        chain = chains_of(model)
        variables = set(frame.variables())
        raw = {
            (k, b, "in" if i == 1 else "out"): project(w)
            for (k, b), row in claims.items()
            if (k, b) in variables
            for i, w in row.items()
            if i in (1, 2)
        }
        for r in labels:
            if r["layer"] != layer:
                continue
            mask = int(r["mask"])
            changed = raw.copy()
            for (k, b), a, i, old, new in edits:
                if a == r["reference"] and (k, b) in variables:
                    changed[k, b, "in" if i == 1 else "out"] = new
            requests = {
                term
                for term, v in changed.items()
                if any(x and mask & (1 << j) for j, x in enumerate(v))
            }
            hard = frame.solve(requests)
            conflicts = set().union(*hard.conflicts)
            check(
                (len(hard.conflicts), len(conflicts)) == (int(r["conflicts"]), int(r["deferred"])),
                "different conflict set",
            )
            constrained = frame.solve(
                (requests - conflicts) | {(FOCUS, b, "out") for b in frame.choices[FOCUS]}
            )
            low, high = constrained.lower, constrained.upper
            check(
                not constrained.conflicts and low[FOCUS] == high[FOCUS] == model.blocks.keys(),
                "root",
            )
            for k in model.nodes:
                free = high[k] - low[k]
                check(
                    sum(not free.isdisjoint(band) for _, band in frame.targets[k].bands) <= 1,
                    "coupled domains",
                )
            for b in model.blocks:
                lo = {k for k in model.nodes if b in low[k]}
                hi = {k for k in model.nodes if b in high[k]}
                valid = {k for k in model.nodes if lo <= chain[k] <= hi}
                check(valid == domains[r["profile"]][b], "different projection")
            print("verified", r["node"], mask, r["omit"], r["profile"], flush=True)


def hard(n, attached, payload, direct):
    terms = direct + tuple(m for b in attached for m in payload[b])
    out = []
    for side in (0, 1):
        points = ((0, 0),)
        for child in terms:
            points = pareto.supported((g + x, l + y) for g, l in points for x, y in child[side])
        out.append(points)
    if n != FOCUS:
        a, b = out
        out = [
            pareto.supported(a + tuple((g + 1, l) for g, l in b)),
            pareto.supported(b + tuple((g, l + 1) for g, l in a)),
        ]
    return ((tuple(out), 1),)


def reduced(shape, d, obs, excluded):
    parent, anchors, blocks, _ = shape
    blocks = {b: v for b, v in blocks.items() if b not in excluded}
    opts = {b: frozenset(d[b]) for b in blocks}
    data = parent, anchors, blocks, {0: opts}
    output = {}
    for measure in ("placements", "pairs", "trees"):
        if measure == "placements":
            result = dict(pareto.solve(parent, anchors, blocks, opts, obs, hard)[0])
        else:
            result = (canonical if measure == "trees" else pareto).result(data, obs)
        for root in ROOTS:
            dist = Counter()
            for profile, n in result.items():
                dist[select(profile)[root, "1:1"]] += n
            output[measure, root] = dist
    return output


def verify_counts(domains, obs):
    expected = defaultdict(Counter)
    for r in read(HERE / "results/spectrum.tsv"):
        expected[r["profile"], r["measure"], r["root"]][int(r["score"]), r["optima"]] = int(
            r["count"]
        )
    frames = {l: v for (p, l, rep), v in pareto.data() if p == "g40" and not rep}
    for tag, d in domains.items():
        shape = frames["strict" if tag in ("d4", "d5") else "working"]
        hidden = sorted(
            b for b, us in shape[2].items() if len(us) == 1 and us[0] not in obs and FOCUS in d[b]
        )
        check(len(hidden) in (2, 19), "unexpected neutral members")
        a = reduced(shape, d, obs, set(hidden))
        b = reduced(shape, d, obs, set(hidden[1:])) if hidden else None
        for (measure, root), raw in a.items():
            if hidden:
                # Infer slot count from two literal runs. No stem evaluation or preset slot total.
                one = b[measure, root]
                slots, rem = divmod(sum(one.values()), sum(raw.values()))
                check(not rem and slots > 0, "invalid first insertion")
                if measure == "placements":
                    raw = Counter({key: n * slots ** len(hidden) for key, n in raw.items()})
                else:
                    unchanged = Counter({key: n * (slots - 1) for key, n in raw.items()})
                    check(unchanged <= one, "original root mass")
                    stem = one - unchanged
                    moved = stem
                    live = slots - 1
                    for j in range(1, len(hidden)):
                        moved = Counter(
                            {k: v * (slots + 2 * j) for k, v in moved.items()}
                        ) + Counter({k: v * live for k, v in stem.items()})
                        live *= slots + 2 * j - 1
                        unchanged = Counter(
                            {k: v * (slots + 2 * j - 1) for k, v in unchanged.items()}
                        )
                    raw = unchanged + moved
            check(raw == expected.pop((tag, measure, root)), f"disagreement {tag} {measure} {root}")
        print("counted", tag, flush=True)
    check(not expected, "missing histograms")


def verify_local(domains, obs):
    shape = next(v for (p, l, rep), v in pareto.data() if p == "g40" and l == "strict" and not rep)
    expected = defaultdict(set)
    for r in read(HERE / "local/spectrum.tsv"):
        if r["measure"] == "trees":
            expected[r["treatment"], r["other_blocks"], r["owners"]].add(
                (int(r["score"]), r["optima"])
            )
    parent, anchors, blocks, _ = shape
    # One retained free neutral leaf realizes both root alternatives. Duplicate identities
    # change multiplicity, but cannot add new root states or optimal vectors.
    for (treatment, tag, locations), support in expected.items():
        z = "b4fda7ac4cfa051839859"
        states = obs.copy()
        if treatment == "hide_one":
            del states[blocks[z][0]]
        domain = {**domains[tag], z: set(locations.split(","))}
        neutral = sorted(
            b
            for b, us in blocks.items()
            if len(us) == 1 and us[0] not in states and FOCUS in domain[b]
        )
        real = {b: v for b, v in blocks.items() if b not in neutral[1:]}
        opts = {b: frozenset(domain[b]) for b in real}
        weights = pareto.result((parent, anchors, real, {0: opts}), states)
        check({select(pair)["0", "1:1"] for pair in weights} == support, "local count support")
    print("local supports", len(expected))


if __name__ == "__main__":
    labels = list(read(HERE / "results/cases.tsv"))
    domains = defaultdict(dict)
    for row in read(HERE / "results/domains.tsv"):
        domains[row["profile"]][row["block"]] = set(row["owners"].split(","))
    if "--scores" not in sys.argv and "--local" not in sys.argv:
        verify_domains(labels, domains)
    source = next((Path(x) for x in sys.argv[1:] if not x.startswith("--")), None)
    with restrict(1, 1, True):
        obs = coding(source)
        if "--local" not in sys.argv:
            verify_counts(domains, obs)
        verify_local(domains, obs)
