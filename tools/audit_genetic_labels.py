"""Review order/family labels after the G2 and G3 contractions. Emit TSV to stdout."""
from collections import Counter, defaultdict
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from tibo.systematics import ensure, tsv
from tibo.systematics.classify import Classification
from tibo.systematics.genetic import project
from tibo.systematics.compare import group_audit
from tibo.systematics.tree import Index


def recount(t, members, unknown, row):
    counts = Counter(k for s in members for k in t.path(t.leaf[s]))
    roots = {k for k in counts if counts[k] == t.n(k) and
             (not t.parent[k] or counts[t.parent[k]] < t.n(t.parent[k]))}
    m = next((k for k in reversed(list(t.path(t.leaf[next(iter(members))])))
              if counts[k] == len(members)), "") if members else ""
    size = t.n(m) if m else 0
    extra = set(t.descendants(m)) - members if m else set()
    crossing = {k for k in t.children.get(m, []) if 0 < counts[k] < t.n(k)}
    definite = {k for k in crossing if extra.difference(unknown).intersection(t.descendants(k))}
    status = ("unsampled" if not members else "singleton" if len(members) == 1 else
              "clade" if not extra else "interrupted" if definite else
              "incomplete" if extra & unknown else "unresolved")
    result = dict(n=len(members), status=status, mrca=m, total=size, extra=len(extra),
                  unknown_extra=len(extra & unknown), blocks=len(roots))
    ensure(all(row[k] == v for k, v in result.items()), str((row, result)))
    for key, nodes in (("crossing", crossing), ("definite_crossing", definite)):
        ensure(set(filter(None, row[key].split(","))) == nodes, str(row))
    return result, roots, crossing, definite


def review(c):
    x, y = c.tibo, c.genetic.tree
    ensure(x.tips == y.tips and all(x.bounds[k] == y.bounds[k] for k in x.pre), "G2 refinement")
    audit = {(r["study"], r["field"], r["label"]): r for r in c.audit}
    g2 = {r["node"]: r for r in c.decisions}
    g3 = {r["node"]: r for r in c.genetic.decisions}
    names = {r["left"]: r["right"] for r in c.links if r["pair"] == "kew4-nuclear"}
    runs = c.genetic.links["nuclear"]
    src, dst = c.trees["kew4"], c.trees["nuclear"]
    # Each diagnostic starts from G3. Two deliberately add name-only links.
    focal = ("k4-s17484", "s24555")
    for study, sample in zip(("kew4", "nuclear"), focal):
        ensure([s for s, v in c.samples[study].items() if v["accession"] == "GCA_000441915.1"]
               == [sample], "assembly identity")
    ensure(focal[0] not in runs and focal[1] not in runs.values(), "not a new link")
    trials = {}
    for name, extra in {
        "assembly": {focal[0]: focal[1]},
        "name_Rehdera": {"k4-s17801": "s29951"},
        "name_Ribes_Tetracarpaea": {"k4-s06577": "s14439", "k4-s06578": "s03957"},
    }.items():
        ensure(extra.keys().isdisjoint(runs) and set(extra.values()).isdisjoint(runs.values())
               and all(names[k] == v for k, v in extra.items()), name)
        projection = project(src, dst, {**runs, **extra})
        lost = {k for k, (s, _, _) in projection.items() if s == "conflict"} & c.genetic.keep
        check = Index(src.contraction(c.genetic.keep - lost))
        changed = [r["label"] + "=" + r["status"]
                   for r in group_audit(check, c.samples["kew4"], c.ref, "ref_family")
                   if r["status"] != audit["genetic", "ref_family", r["label"]]["status"]]
        trials[name] = projection, lost, changed
        print(name, sorted(lost), changed, file=sys.stderr)
    for field, labels in (("ref_order", c.ref.orders), ("ref_family", c.ref.families)):
        groups = defaultdict(set)
        for s, r in c.samples["kew4"].items():
            groups[r[field]].add(s)
        for label in sorted(labels):
            a, b = [recount(t, groups[label], groups[""], audit[study, field, label])
                    for study, t in (("tibo", x), ("genetic", y))]
            if a == b:
                continue
            roles = defaultdict(list)
            if a[0]["mrca"] != b[0]["mrca"]:
                roles[b[0]["mrca"]].append("mrca")
            for i, role in enumerate(("pure", "mixed", "definite"), 1):
                for k in b[i] - a[i]:
                    roles[k].append(role)
            ensure(roles, label)
            for k in sorted(roles):
                local = set(src.descendants(k))
                d, e = g2[k], g3[k]
                probe = c.genetic.probes["nuclear"].get(k, ("unassessed", 0, []))
                yield dict(field=field, label=label, n=len(groups[label]),
                           **{f"{name}_{j}": v[j] for name, v in (("g2", a[0]), ("g3", b[0]))
                              for j in ("status", "mrca", "total", "blocks")},
                           node=k, role=",".join(roles[k]), tips=len(local), q1=d["q1"], pp1=d["pp1"],
                           g2=d["decision"], g3=e["decision"], name_veto=",".join(
                               s for s in ("nuclear", "plastid", "onekp", "chen") if d[s] == "conflict"),
                           name_z24=len(local & names.keys()), run_z24=len(local & runs.keys()),
                           both_z24=sum(runs[s] == names[s] for s in local & runs.keys() & names.keys()),
                           run_projection=probe[0], equal_path=",".join(probe[2]),
                           **{"plus_" + name: p.get(k, ("unassessed",))[0]
                              for name, (p, _, _) in trials.items()})


if __name__ == "__main__":
    sys.stdout.write(tsv(review(Classification("kew4"))))
