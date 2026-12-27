"""Conservative, one-publication-at-a-time comparisons of catalogue vouchers.

Text-only clues. They cannot identify an individual or change its placement.
"""
import re
import unicodedata as ud
from collections import defaultdict, Counter
from . import DATA, GEN, ensure, rows
from .registrations import DIR

EMPTY = {"", "-", "–", "—", "na", "n/a", "none", "missing", "not provided", "not collected",
         "not applicable", "not available", "not known", "unknown", "unidentified", "unmounted"}
NO_NUMBER = re.compile(r"(?<![a-z])s[. ]*n[.]?(?![a-z])|sine numero|without number",re.I)
BANNED = {"unknown","anonymous","anon","unnamed","unidentified","collector","cult","cultivated",
          "rbg","kew","herbarium","voucher","garden","sine","sineloc","gardenaccession"}
TAIL = re.compile(r"^(.*)\s*\(([^()]{1,28})\)\s*(?:;\s*(.*?))?\s*$")
NUMBER = re.compile(r"^(.*?)([0-9]+[A-Za-z]?)\s*\.?\s*$")
RUN = re.compile(r"[EDS]RR[0-9]+")
ARM = ("full","lead","barcode")
TESTS = ("species","title","collector","herbarium","material","voucher_id")


def clean(v):
    v = v.strip()
    return "" if v.casefold() in EMPTY else v


def compact(v):
    return "".join(x for x in ud.normalize("NFKC",clean(v)).casefold() if x.isalnum())


def compare(a,b):
    if not clean(a) or not clean(b):
        return "missing"
    if a==b:
        return "identical"
    if compact(a) and compact(a)==compact(b):
        return "format"
    return "different"


def parts(value):
    m = TAIL.fullmatch(value.strip())
    return (m[1].rstrip(),m[2].strip(),(m[3] or "").strip()) if m else (value,"","")


def collector_keys(value):
    m = NUMBER.fullmatch(clean(value))
    if not m or NO_NUMBER.search(value):
        return "", ""
    author = m[1].rstrip(" .,;")
    if not author or author[-1] in "-/" or not author[0].isalpha():
        return "", ""
    number = m[2].casefold()
    # Preserve prefixes (van der, de, ...). Local titles and initials sometimes
    # lack a comma. Treat a trailing series of initials as initials only.
    first = re.split(r"\s*(?:[,;&]|\bet\s+al\b|\band\b)\s*",author,flags=re.I,maxsplit=1)[0]
    first = re.sub(r"\s+(?:[A-ZÀ-ÖØ-Þ]\.?\s*){1,4}$","",first)
    surname = compact(first)
    if len(surname)<2 or not surname.isalpha() or surname in BANNED:
        return "", ""
    return compact(author)+"/"+number,surname+"/"+number


def barcode(value):
    key = compact(value)
    return key if any(c.isalpha() for c in key) and any(c.isdigit() for c in key) else ""


def source_rows():
    for study, file in (("kew4", DATA/"kew4/kew4_samples.tsv.gz"),("nuclear",GEN/"nuclear_samples.tsv.gz")):
        for r in rows(file):
            if r.get("project",r["source"])!="PAFTOL":
                continue
            runs = RUN.findall(r["accession"])
            ensure(runs and len(runs)==len(set(runs)) and not RUN.sub("",r["accession"]).strip(",_ ;"),
                   "unexpected PAFTOL accession")
            for run in runs:
                yield dict(study=study,sample=r["sample"],run=run,parts=len(runs),
                           name=r["scientific_name"],voucher=r["voucher"],herbarium=r["herbarium"],
                           specimen=r.get("specimen_id",""))


def compare_row(r, a):
    data = defaultdict(str,a or {})
    writer, site, alias = parts(data["specimen_voucher"])
    branch, local, after = parts(r["herbarium"])
    identifier = r["specimen"] if r["study"]=="kew4" else local
    paper = r["voucher"]
    f, l = collector_keys(paper)
    g, m = collector_keys(writer)
    tags = {barcode(v) for v in (alias,data["bio_material"])}-{""}
    return dict(**r,biosample=data["sample_accession"],secondary=data["secondary_sample_accession"],
                source_site=branch,source_id=identifier,archive_collector=writer,archive_site=site,
                archive_id=alias,archive_material=data["bio_material"],
                species=compare(r["name"],data["scientific_name"]),title=compare(r["name"],data["sample_title"]),
                collector=compare(paper,writer),herbarium_check=compare(branch,site),
                material=compare(identifier,data["bio_material"]),voucher_id=compare(identifier,alias),
                discrepant_archive_ids=int(len(tags)>1),
                left_full=f,right_full=g,left_lead=l,right_lead=m,
                left_barcode=barcode(identifier),right_barcode=next(iter(tags)) if len(tags)==1 else "")


def comparisons(folder=DIR):
    lookup = {r["run_accession"]:r for r in rows(folder/"registrations.tsv.gz")}
    for r in source_rows():
        yield compare_row(r,lookup.get(r["run"]))


def links(data,arm):
    """Count duplicate keys even outside the single-run subset.

    A reciprocal pair must survive the full left and right uniqueness test.
    A match to a member of a multi-run publication row remains diagnostic.
    """
    left, right = defaultdict(set),defaultdict(set)
    x, y = "left_"+arm,"right_"+arm
    for i,r in enumerate(data):
        if r[x]:
            left[r[x]].add(i)
        if r[y]:
            right[r[y]].add(i)
    for i,r in enumerate(data):
        a,b = r[x],r[y]
        hits = sorted(right[a]) if a else []
        opposed = sorted(left[b]) if b else []
        label = "one_way"
        other = None
        if not a or not b:
            label = "missing"
        elif a==b:
            label = "same_key"
        elif not hits and not opposed:
            label = "no_match"
        elif any(len(v)>1 for v in (hits, opposed, left[a], right[b])):
            label = "ambiguous"
        elif hits and hits==opposed:
            s = data[hits[0]]
            other = s
            if r["parts"]!=1 or s["parts"]!=1:
                label = "multi_run"
            elif not r["biosample"] or not s["biosample"] or r["biosample"]==s["biosample"]:
                label = "same_or_unknown_biosample"
            elif r["run"]==s["run"]:
                label = "same_run"
            else:
                label = "reciprocal"
        yield dict(study=r["study"],sample=r["sample"],run=r["run"],criterion=arm,
                   status=label,left=a,right=b,other=other["sample"] if other else "",
                   alternatives=",".join(data[j]["sample"] for j in hits if j!=i),
                   reverse=",".join(data[j]["sample"] for j in opposed if j!=i))


def audit(folder=DIR):
    table = list(comparisons(folder))
    report, checks = {},[]
    for study in ("kew4","nuclear"):
        data = [r for r in table if r["study"]==study]
        info = dict(rows=len(data), terminals=len({r["sample"] for r in data}),
                    absent=sum(not r["biosample"] for r in data),fields={},keys={},
                    differing_archive_ids=sum(r["discrepant_archive_ids"] for r in data))
        for name in TESTS:
            field = name if name!="herbarium" else "herbarium_check"
            info["fields"][name] = dict(sorted(Counter(r[field] for r in data).items()))
        for arm in ARM:
            current = list(links(data,arm))
            stats = Counter(r["status"] for r in current)
            reciprocal = {(r["sample"],r["other"]) for r in current if r["status"]=="reciprocal"}
            ensure(all((b,a) in reciprocal for a,b in reciprocal) and stats["reciprocal"]==len(reciprocal),
                   "asymmetric voucher links")
            info["keys"][arm] = dict(sorted(stats.items()))
            checks.extend(current)
        report[study] = info
    return report, table, checks
