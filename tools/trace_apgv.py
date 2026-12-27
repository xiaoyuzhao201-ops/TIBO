"""Trace the printed topology of Fig. 1, ignoring branch lengths and text.

APG V (2026), p. 847, doi:10.1111/jse.70096, CC BY. The figure is never
copied into the output. Its 68 labels are transcribed separately in reading order.
Optional verification dependencies: pypdf, Pillow. Only this edition is supported.
"""
import csv
import hashlib
from pathlib import Path
import sys
from extract_apgv import SHA

HERE = Path(__file__).resolve().parents[1]/"data"/"taxonomy"


def trace(path, threshold=135):
    from pypdf import PdfReader
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("unrecognised layout or edition")
    im = PdfReader(path).pages[2].images[0].image
    if (im.size, im.mode) != ((1333,2600),"L"):
        raise ValueError("unexpected Fig. 1 dimensions")
    pixel = im.load()
    labels = (HERE/"fig1-tips.txt").read_text().split()
    with (HERE/"apgv.tsv").open() as f:
        expected = {r["name"] for r in csv.DictReader(f,delimiter="\t") if not r["order"]}
    if len(labels)!=68 or set(labels)!=expected:
        raise ValueError("unmatched tip labels")

    def runs(x, lo=0, hi=2599, minimum=26):
        start = None
        for y in range(lo,hi+2):
            if y<=hi and pixel[x,y]<threshold:
                if start is None:
                    start = y
            elif start is not None:
                if y-start >= minimum:
                    yield start,y-1
                start = None

    # Consolidate the ~10-pixel-wide vertical segments left of the text.
    strokes = []
    for x in range(900):
        for a,b in runs(x):
            found = next((r for r in strokes if r[1]==x-1 and
                          abs(r[2]-a)<6 and abs(r[3]-b)<6),None)
            if found:
                found[1] = x
            else:
                strokes.append([x,x,a,b])
    bars = [s for s in strokes if s[1]-s[0]>=4]
    tips = [(a+b)/2 for a,b in runs(902,minimum=5)]
    if len(tips)!=len(labels):
        raise ValueError("number of terminal strokes")
    seen, visited = set(), []

    def node(i):
        if i in seen:
            raise ValueError("reused bifurcation")
        seen.add(i)
        _, x, top, bottom = bars[i]
        parts = []
        for a,b in runs(x+10,top-4,bottom+4,minimum=6):
            y = (a+b)//2
            j = next((j for j,(l,_,u,v) in enumerate(bars) if l>x and u-2<=y<=v+2),None)
            right = bars[j][0] if j is not None else 902
            if not all(any(pixel[col,row]<threshold for row in range(y-4,y+5))
                       for col in range(x+7,right)):
                raise ValueError("broken horizontal stroke")
            if j is None:
                k = min(range(len(tips)),key=lambda k:abs(tips[k]-y))
                if abs(tips[k]-y)>5:
                    raise ValueError("unaligned terminal stroke")
                visited.append(k)
                parts.append(labels[k])
            else:
                parts.append(node(j))
        if len(parts)<2:
            raise ValueError("empty split")
        return "("+",".join(parts)+")"

    tree = node(0)+";"
    if visited!=list(range(68)) or len(seen)!=len(bars):
        raise ValueError("missing or reused branch")
    return tree


if __name__=="__main__":
    results = {trace(Path(sys.argv[1]),t) for t in [100,135,170]}
    if len(results)!=1:
        raise ValueError("contrast-sensitive topology")
    print(results.pop())
