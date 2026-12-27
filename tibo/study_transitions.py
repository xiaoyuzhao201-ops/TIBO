"""The G34 matched transitions, with links to every original G33 opponent."""

from collections import defaultdict
from math import prod

from .kew_shifts import avg, directed, measures, minus_one
from .kew_transitions import FLAGS, LABELS, TABLE, margins, movements
from .study_challenges import decision_id
from .study_panels import SIDES
from .validate import require
from .window_counts import exact


def fraction(f):
    return {"numerator": str(f.numerator), "denominator": str(f.denominator)}


def first_witness(r, arms, runs, loci):
    keys = "xzyd"
    ids = {k: int(r[k]) for k in keys}
    require(
        all(
            mask & (1 << (ids[k] - 1)) and r[k + "_run"] == runs[ids[k]]
            for k, mask in zip(keys, arms, strict=True)
        ),
        "misidentified witness",
    )
    first = next((gene, tab) for gene, tab in loci if movements(tab)["switched"])
    cell = 4 * LABELS.index(r["left"]) + LABELS.index(r["right"])
    require(r["gene"] == first[0] and first[1][cell], "incorrect first resolved switch")
    return dict(
        locus=r["gene"],
        **ids,
        left=r["left"],
        right=r["right"],
        leftTree=r["left_tree"],
        rightTree=r["right_tree"],
        runs=[runs[ids[k]] for k in keys],
    )


def assemble_transitions(doc, files, arms, runs):
    selected = {
        r["test"]: r
        for r in files.read("g33.results.contrasts")
        if int(r["primary"]) and any(int(r[k]) for k in FLAGS)
    }
    subjects = defaultdict(set)
    links = set()
    for r in files.read("g33.inputs.cases"):
        for zone in ("base", "a", "b"):
            if r[zone] in selected:
                links.add((r["node"], r["strict"], r["published"], r["b_sha256"], zone, r[zone]))
                subjects[r[zone]].add(decision_id(r["node"]))
    observed = {
        tuple(r[k] for k in ("node", "old_strict", "branch", "b_sha256", "zone", "test"))
        for r in files.read("g34.results.contexts")
    }
    require(observed == links and len(links) == 57 and len(selected) == 50, "transition scope mismatch")
    genes = [r["locus"] for r in files.read("kew3.numeric.ledger") if r["ordinal"] != "0"]
    require(
        genes == [r["gene"] for r in files.read("maundia.loci")] and len(genes) == 353,
        "wrong locus order",
    )
    witness = {r["test"]: r for r in files.read("g34.inputs.witnesses")}
    observations = defaultdict(list)
    for r in files.read("g34.inputs.matched"):
        t = r["test"]
        cells = tuple(int(r[k]) for k in TABLE)
        sizes = tuple(int(r[k]) for k in "xzyd")
        require(
            min(cells) >= 0
            and sum(cells) == int(r["n"]) == prod(sizes)
            and all(0 <= n <= mask.bit_count() for n, mask in zip(sizes, arms[t], strict=True)),
            "invalid matched marginal",
        )
        observations[t].append((r["gene"], cells))
    require(witness.keys() == selected.keys() == observations.keys(), "unmatched transition table")
    panels = {
        (r["test"], r["side"]): r
        for r in files.read("g33.counts.panels")
        if r["window"] == "M" and r["test"] in selected
    }
    for r in files.read("g34.results.queries"):
        test = r["test"]
        description = selected.pop(test)
        loci = observations[test]
        require([g for g, _ in loci] == genes, "incomplete matched observations")
        entries = [(i, cells) for i, (_, cells) in enumerate(loci) if sum(cells)]
        full = [v for _, v in entries]
        report = measures(test, "all", full, description)
        require(
            {**description, **{k: str(v) for k, v in report.items()}} == r,
            "recalculated transitions differ",
        )
        for c, side in enumerate(SIDES):
            result, _, _ = exact([(i, margins(v)[c]) for i, v in entries])
            require(
                all(str(v) == panels[test, side][k] for k, v in result.items()), "wrong matched panel"
            )
        extra = {}
        if int(r["M_opposed"]):
            i, j = (LABELS.index(r["M_" + s]) for s in SIDES)
            direct = [directed(v, i, j)[0] for v in full]
            extra = {"directMean": fraction(avg(direct)), "directMinimum": fraction(minus_one(direct))}
        first = first_witness(witness[test], arms[test], runs, loci)
        doc["quartetTransitions"].append(
            dict(
                id="move." + test,
                study="plan.g34",
                basis="plan.g33",
                evidence=["ev16.g33", "ev16.g34"],
                test=test,
                claims=sorted(subjects[test]),
                matchedLeft=r["M_left"],
                matchedRight=r["M_right"],
                nativeLeft=r["N_left"],
                nativeRight=r["N_right"],
                loci=len(loci),
                usable=len(full),
                choices=report["choices"],
                stable=report["stable_count"],
                switched=report["switched_count"],
                toUnresolved=report["to_u_count"],
                fromUnresolved=report["from_u_count"],
                unresolved=report["both_u_count"],
                minimumSwitches=report["min_switched_count"],
                first=first,
                **extra,
            )
        )
    require(not selected, "missing transition test")
