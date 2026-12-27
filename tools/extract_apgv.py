"""Audit APG V Appendices A & B against one another, retaining print locators.

Usage: python tools/extract_apgv.py APGV.pdf > data/taxonomy/apgv.tsv
Optional source verification only. Requires pdfplumber 0.11.9.
The Angiosperm Phylogeny Group (2026), doi:10.1111/jse.70096, CC BY.
"""
import csv
import hashlib
from pathlib import Path
import re
import sys

SHA = "0c9277bc2cb3a2c716a788aefd31daa0cf9baa2675433cf64f6b42126d0ed94f"
ENTRY = re.compile(r"^(\d+)\. (?:\[(\d+|—)\]\. )?(‘?)([A-Z][a-z]+(?:ales|aceae))’?(?: |$)")
OTHER = re.compile(r"^([‡†*]?)(‘?)([A-Z][a-z]+(?:ales|aceae))’?(?: |$)")


def lines(pdf, start, end):
    for page in range(start, end+1):
        pg = pdf.pages[page-1]
        # The text of verso pages is offset towards the left.
        mid = pg.width/2 + (-9 if page % 2 == 0 else 9)
        for lo, hi in [(33, mid), (mid, 558)]:
            box = pg.crop((lo, 50, hi, pg.height-53))
            for line in box.extract_text(x_tolerance=2).splitlines():
                yield page+844, line


def extract(path):
    import pdfplumber
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("unexpected APG V file: check edition and layout")
    with pdfplumber.open(path) as pdf:
        records = {}
        order = ""
        for page, line in lines(pdf, 25, 30):
            if line == "Incertae sedis":
                break
            if "unplaced to order]" in line:
                order = ""
            m = ENTRY.match(line)
            if not m:
                if re.match(r"^\d+\.",line):
                    raise ValueError(line)
                continue
            number, old, quote, name = m.groups()
            rank = "family" if old else "order"
            if rank == "order":
                order = name
            if name in records or not name.endswith("aceae" if old else "ales"):
                raise ValueError(name)
            records[name] = dict(rank=rank, number=int(number), name=name,
                                 order=order if old else "", apgiv_number=old if old and old!="—" else "",
                                 b_page=page, quoted=int(bool(quote)))
        for rank, total in (("order",66),("family",407)):
            if sorted(r["number"] for r in records.values() if r["rank"]==rank) != list(range(1,total+1)):
                raise ValueError(rank)
        # Prevent a wrapped "(excluding Stemonuraceae ...)" from being counted as a family.
        order = None
        depth = 0
        for page, line in lines(pdf, 19, 24):
            if order is None:
                if not line.startswith("Amborellales "):
                    continue
                order = ""
            if "unplaced to order]" in line:
                order = ""
            m = OTHER.match(line)
            if m and not depth and m[3] in records:
                name = m[3]
                row = records[name]
                if row["rank"] == "order":
                    order = name
                elif row["order"] != order:
                    raise ValueError((name, order, row["order"]))
                if "a_page" in row or row["quoted"] != int(bool(m[2])):
                    raise ValueError(line)
                row.update(a_page=page, a_mark=m[1])
            # Appendix A, p. 863, headings across both columns are not entries.
            if page == 863 and line.startswith("m Phylogeny"):
                continue
            depth = max(0, depth + line.count("(") - line.count(")"))
        gaps = [k for k,r in records.items() if "a_page" not in r]
        if gaps:
            raise ValueError(("missing in A",gaps))
        return list(records.values())


if __name__ == "__main__":
    rows = extract(Path(sys.argv[1]))
    out = csv.DictWriter(sys.stdout, list(rows[0]),delimiter="\t",lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
