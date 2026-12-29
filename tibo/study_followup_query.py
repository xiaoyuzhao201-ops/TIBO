"""Join follow-up observations by exact test and material keys, preserving G33 decisions."""

from .study_followup_scope import counts_at
from .validate import require


def rows(ledger, role, **filters):
    return [r for r in ledger.rows(role) if all(r[k] == v for k, v in filters.items())]


def branch(ledger, node):
    result = {
        "plan.g35": ledger.row("g35.results.decisions", [node])["row"],
        "plan.g37": ledger.row("g37.results.decisions", [node])["row"],
    }
    if node == "i10-n36051":
        result["plan.g38"] = dict(
            primary=list(ledger.rows("g38.results.primary")),
            samples=[
                r for r in ledger.rows("hydrolea_scope.bridge") if r["left"] in ("18512", "18513")
            ],
        )
    if node == "i10-n00065":
        result["plan.g39"] = dict(
            node=node,
            main=list(ledger.rows("g39.results.bounds")),
            posthoc=list(ledger.rows("g39.onekp.sensitivity")),
        )
    return result


def test(ledger, key, gene):
    scope = dict(
        effects=rows(ledger, "scope37.effects", test=key),
        windows=rows(ledger, "scope37.windows", test=key),
        witnesses=rows(ledger, "scope37.opposed", test=key),
    )
    result = {"plan.g37": rows(ledger, "g37.results.comparison", test=key), "plan.scope37": scope}
    for tag, role in (("g35", "profiles"), ("g36", "comparison"), ("g38", "primary")):
        data = rows(ledger, f"{tag}.results.{role}", test=key)
        if data:
            result["plan." + tag] = data
    if "plan.g35" in result and "plan.g36" in result:
        scope["combined"] = rows(ledger, "scope37.profiles", test=key)
        scope["focal"] = [r for r in rows(ledger, "scope37.overlap", test=key) if r["role"] != "d"]
    if gene is not None:
        scope["observed"] = [counts_at(ledger.files, v, key, gene) for v in ("1", "2")]
        for role in ("g37.counts.manifest", "maundia.loci", "g33.inputs.tests"):
            require(
                ledger.files.scans[role] == ledger.index["file." + role]["digest"],
                "changed evidence " + role,
            )
        if "combined" in scope:
            # A split or otherwise excluded GPWG identifier has no six-panel observation.
            scope["combinedLocus"] = rows(ledger, "scope37.shared", test=key, gene=gene)
    return result


def membership(ledger, key, result):
    if key.startswith("tbg"):
        main = [r for r in ledger.rows("g39.results.bounds") if key in (r["low"], r["high"])]
        post = [r for r in ledger.rows("g39.onekp.sensitivity") if key in (r["low"], r["high"])]
        if main or post:
            return {"plan.g39": dict(node="i10-n00065", main=main, posthoc=post)}
    if "registration" in result:
        scoped = result["registration"].get("scoped")
        if scoped:
            options = rows(ledger, "g39.results.members", unit=scoped["unit"])
            if options:
                return {"plan.g39": dict(node="i10-n00065", members=options)}
    return {}


def supplement(ledger, key, result, gene):
    if "branch" in result:
        return branch(ledger, result["branch"]["node"])
    if "panel" in result:
        return test(ledger, key, gene)
    if "classification" not in result:
        return membership(ledger, key, result)
    return {}
