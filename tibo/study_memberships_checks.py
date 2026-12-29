"""Verify the G88 release scopes and the G91 and G94 projected membership counts."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, prod

from .study_clade_checks import check_clades
from .study_conditions_checks import indexed, key
from .validate import require


def verify(r, **expected):
    for k, v in expected.items():
        require(r[k] == str(v), "membership mismatch " + k)


def release_options(files):
    six = {
        r["dropped"]: r
        for r in files.read("g56.results.joint")
        if r["layer"] == "working"
    }
    sources = indexed(files, "g88.results.sources", "term")
    summary = indexed(files, "g88.results.summary", "kind")
    plans = defaultdict(dict)
    for r in files.read("g88.results.options"):
        kind = r["kind"]
        released = frozenset(r["released"].split(","))
        require(released not in plans[kind], "duplicate G88 release")
        plans[kind][released] = r
        dropped = (
            released
            if kind == "demand"
            else {
                term
                for term, a in sources.items()
                if set(a[kind + "s"].split(",")) <= released
            }
        )
        names = ",".join(sorted(dropped))
        verify(
            r,
            dropped=names,
            cost=len(released),
            retained=len(sources) - len(dropped),
            off_graph=sum(sources[t]["conflict"] == "0" for t in dropped),
        )
        match = six.pop(names, None) if kind == "demand" else None
        verify(r, six=match["plans"] if match else "")
        if match:
            verify(
                r,
                **{
                    k: match[k]
                    for k in ["unique", "forced_in", "forced_out", "open", "retained"]
                },
            )
    require(not six and plans.keys() == summary.keys(), "G88 demand coverage")
    for kind, choices in plans.items():
        require(
            not any(a < b or b < a for a, b in combinations(choices, 2)),
            "G88 non-minimal",
        )
        cost = min(map(len, choices))
        best = [x for x in choices if len(x) == cost]
        must = frozenset.intersection(*best)
        verify(
            summary[kind],
            minimal=len(choices),
            minimum=cost,
            solutions=len(best),
            mandatory=",".join(sorted(must)),
            optional=",".join(sorted(frozenset.union(*best) - must)),
        )
        for x, r in choices.items():
            verify(r, least=int(len(x) == cost))


def domains(files):
    prior = {}
    scope = defaultdict(dict)
    uncertain = set()
    summary = indexed(files, "g88.results.summary", "kind")
    counts = defaultdict(Counter)
    for r in files.read("g88.results.variables"):
        n, b = key("node block")(r)
        if r["prior"] == "?":
            uncertain.add(n)
        for kind, plan in summary.items():
            for suffix, field, labels in (
                ("_min", "solutions", ("always_in", "always_out")),
                ("", "minimal", ("in_all_minimal", "out_all_minimal")),
            ):
                yes, no = (int(r[kind + suffix + x]) for x in ("_yes", "_no"))
                limit = int(plan[field])
                require(min(yes, no) >= 0 and yes + no <= limit, "G88 variable counts")
                counts[kind][labels[0]] += yes == limit
                counts[kind][labels[1]] += no == limit
        require(
            key("record_min_yes record_min_no")(r)
            == key("unit_min_yes unit_min_no")(r),
            "G88 unit state",
        )
        if r["record_min_yes"] == r["record_min_no"] == "0":
            prior[n, b] = r["prior"]
            if r["demand_min_yes"] != r["demand_min_no"]:
                scope[b][n] = r["demand_min_yes"] == "1"
    for kind, totals in counts.items():
        verify(summary[kind], solutions=1, **totals)
    targets = sorted({n for n, b in prior} - uncertain)
    blocks = sorted({b for n, b in prior if n in targets})
    changed = {
        r["node"]: r
        for r in files.read("g88.results.changes")
        if r["kind"] == "record" and r["prior_sets"] == "1"
    }
    require(changed.keys() == set(targets), "G91 target denominator")
    for n in targets:
        verify(changed[n], plan=0, sets=1 << len(blocks))
        require(all(n in scope[b] and (n, b) in prior for b in blocks), "G91 embedding")
    return prior, scope, targets, blocks


def joint(files, prior, targets, blocks):
    patterns = defaultdict(dict)
    before = {}
    for r in files.read("g91.results.patterns"):
        b, s = key("block bits")(r)
        original = "".join(str(int(prior[n, b] == "I")) for n in targets)
        verify(r, bit=blocks.index(b), prior=int(s == original))
        if original == s:
            before[b] = r["option"]
        patterns[b][s] = r["option"]
    ancestors = defaultdict(set)
    types = Counter()
    pairs = set()
    for r in files.read("g91.results.relations"):
        n, m, b = key("node other block")(r)
        require(
            n != m and n in targets and m in targets and b in blocks,
            "G91 relation scope",
        )
        pair = b, *sorted([n, m])
        require(pair not in pairs, "G91 duplicate pair")
        pairs.add(pair)
        verify(
            r,
            action="in",
            kind={"in": "exclusive", "out": "excluded"}[r["other_action"]],
        )
        types[r["kind"]] += 1
        if r["kind"] == "excluded":
            ancestors[b, n].add(m)
    require(
        len(pairs) == comb(len(targets), 2) * len(blocks), "G91 incomplete pair closure"
    )
    # With each pair either comparable or exclusive, the deepest present target determines the rest.
    for b in blocks:
        expected = {"0" * len(targets)}
        for n in targets:
            parents = ancestors[b, n]
            require(
                all(ancestors[b, m] < parents for m in parents)
                and all(
                    m in ancestors[b, k] or k in ancestors[b, m]
                    for k, m in combinations(parents, 2)
                ),
                "G91 non-chain ancestors",
            )
            expected.add("".join(str(int(k == n or k in parents)) for k in targets))
        require(
            patterns[b] == {s: str(i) for i, s in enumerate(sorted(expected))},
            "G91 projected options",
        )
    total = prod(map(len, patterns.values()))
    (r,) = files.read("g91.results.summary")
    verify(
        r,
        nodes=len(targets),
        units=len(blocks),
        free=len(targets) * len(blocks),
        naive=1 << (len(targets) * len(blocks)),
        joint=total,
        prior=int(before.keys() == patterns.keys()),
        implications=types["excluded"],
        incompatible=types["exclusive"],
    )
    masks = range(1 << len(blocks))
    singles = indexed(files, "g91.results.nodes", "node mask")
    pair_rows = indexed(files, "g91.results.pairs", "node other")
    require(
        len(singles) == len(targets) * len(masks)
        and len(pair_rows) == comb(len(targets), 2),
        "G91 marginal coverage",
    )
    for i, n in enumerate(targets):
        old = sum(1 << j for j, b in enumerate(blocks) if prior[n, b] == "I")
        for m in masks:
            count = prod(
                sum(int(s[i]) == m >> j & 1 for s in patterns[b])
                for j, b in enumerate(blocks)
            )
            verify(singles[n, str(m)], index=i, prior=int(m == old), count=count)
    for (i, n), (j, m) in combinations(enumerate(targets), 2):
        freq = [Counter((int(s[i]), int(s[j])) for s in patterns[b]) for b in blocks]
        cells = [
            prod(c[a >> h & 1, b >> h & 1] for h, c in enumerate(freq))
            for a, b in product(masks, repeat=2)
        ]

        def pair(u):
            return ",".join(map(str, divmod(u, len(masks))))

        verify(
            pair_rows[n, m],
            counts=",".join(map(str, cells)),
            possible=sum(bool(x) for x in cells),
            example=next(pair(u) for u, v in enumerate(cells) if u and v),
            impossible=next((pair(u) for u, v in enumerate(cells) if not v), ""),
        )
        for u in masks:
            verify(
                singles[n, str(u)],
                count=sum(cells[u * len(masks) : (u + 1) * len(masks)]),
            )
            verify(singles[m, str(u)], count=sum(cells[u :: len(masks)]))
    return patterns, before


def extensions(files, prior, scope, targets, patterns, before):
    blocks = indexed(files, "g94.results.blocks", "block")
    require(blocks.keys() == scope.keys(), "G94 block scope")
    boundary = Counter()
    external = set()
    outside = Counter()
    cross = 0
    for r in files.read("g94.results.boundary"):
        n, b, rel, m, c = key("node block relation other_node other_block")(r)
        require(
            n in scope[b] and (m, c) in prior and m not in scope.get(c, {}),
            "G94 boundary",
        )
        boundary[rel] += 1
        if rel == "requires":
            outside[n, b] += 1
        if b != c:
            cross += 1
            external.add(c)
    sizes = defaultdict(Counter)
    selected = defaultdict(dict)
    for r in files.read("g94.results.patterns"):
        b, n = key("block deepest")(r)
        visible = set(r["selected"].split(",")) - {""}
        require(
            visible <= scope[b].keys() and (n in visible if n else not visible),
            "G94 deepest",
        )
        selected[b][n] = visible
        old = {k for k, v in scope[b].items() if v}
        opt = (
            patterns[b]["".join(str(int(x in visible)) for x in targets)]
            if b in patterns
            else ""
        )
        verify(r, option=opt, original=int(visible == old), outside=outside[n, b])
        sizes[b][opt] += 1
    histogram = Counter({1: 1})
    for b, d in scope.items():
        paths = selected[b]
        require(
            paths.keys() == set(d) | {""}
            and sizes[b].keys()
            == (set(patterns[b].values()) if b in patterns else {""}),
            "G94 coverage",
        )
        for n, path in paths.items():
            require(
                all(paths[m] <= path for m in path)
                and {len(paths[m]) for m in path} == set(range(1, len(path) + 1)),
                "G94 invalid path",
            )
        edges = sum(map(len, paths.values())) - len(d)
        verify(
            blocks[b],
            variables=len(d),
            original_in=sum(d.values()),
            options=len(paths),
            implications=edges,
            exclusive=comb(len(d), 2) - edges,
        )
        new = Counter()
        for x, f in histogram.items():
            for y, h in Counter(sizes[b].values()).items():
                new[x * y] += f * h
        histogram = new
    require(
        {
            int(r["extensions"]): int(r["configurations"])
            for r in files.read("g94.results.histogram")
        }
        == histogram,
        "G94 extension distribution",
    )
    (r,) = files.read("g94.results.summary")
    verify(
        r,
        variables=sum(map(len, scope.values())),
        nodes=len(set().union(*scope.values())),
        blocks=len(scope),
        joint=sum(x * c for x, c in histogram.items()),
        projected=sum(histogram.values()),
        min_extension=min(histogram),
        max_extension=max(histogram),
        prior_extension=prod(v[before.get(b, "")] for b, v in sizes.items()),
        cross=cross,
        external_blocks=len(external),
        **boundary,
    )


def check(files):
    check_clades(files)
    release_options(files)
    prior, scope, targets, blocks = domains(files)
    patterns, before = joint(files, prior, targets, blocks)
    extensions(files, prior, scope, targets, patterns, before)
