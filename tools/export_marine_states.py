"""Export only project identity links and aggregate histories. Counts are decimal strings."""


def export():
    from tools.export_research import Tables, check

    reader = Tables()
    out = {"sources": reader.sources}
    out["records"] = list(reader.read(80, "records.tsv", folder="."))
    out["registers"] = list(
        reader.read(
            80, "registers.tsv", folder=".", cols="version sequence_row specimen_row source"
        )
    )
    for k, n in [
        ("records", 3),
        ("registers", 4),
        ("census", 3),
        ("comparisons", 7),
        ("preferences", 4),
        ("spectrum", 310),
    ]:
        if k not in out:
            out[k] = list(reader.read(83, k + ".tsv"))
        check(len(out[k]) == n, k)
    totals = {}
    for r in out["comparisons"]:
        s = [
            v
            for v in out["spectrum"]
            if v["policy"] == r["policy"] and v["terminal"] == r["terminal"]
        ]
        for tag in ("d4", "d5"):
            h = [v for v in s if v["profile"] == tag]
            N = sum(int(v["count"]) for v in h)
            check(N == totals.setdefault(tag, N) and N > 0 and len(h) == int(r[tag]), "G83 counts")
    for p in out["preferences"]:
        check(
            sum(int(p[k]) for k in ("only0", "only1", "either"))
            == int(p["total"])
            == totals[p["profile"]],
            "G83 endpoints",
        )
    out["changes"] = list(reader.read(86, "changes.tsv"))
    out["candidates"] = list(reader.read(86, "candidates.tsv"))
    keys = {(r["policy"], r["unit"], r["action"]) for r in out["changes"]}
    check(len(out["changes"]) == len(keys) == 151 and len(out["candidates"]) == 45, "G86 coverage")
    check(
        {r["unit"] for r in out["changes"]} == {r["unit"] for r in out["candidates"]}, "G86 units"
    )
    for key, g, stem, n in [
        ("links", 89, "links", 6),
        ("domains", 92, "domains", 10),
        ("cases", 92, "cases", 8),
        ("donors", 92, "results", 110),
    ]:
        out[key] = list(reader.read(g, stem + ".tsv"))
        check(len(out[key]) == n, "G89/92 " + stem)
    check(
        len({(r["domain"], r["policy"], r["terminal"], r["restore"]) for r in out["donors"]})
        == 110,
        "G92 scenarios",
    )
    return out
