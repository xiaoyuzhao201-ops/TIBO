"""TEL 0.2 descriptor invariants. Coordinates and opaque labels only."""
import math
import re


_SPAN = {
    "type": "object",
    "additionalProperties": False,
    "required": ["reference", "start", "end", "orientation"],
    "properties": {
        "reference": {"type": "string", "pattern": "^[a-z][a-z0-9._-]{1,79}$"},
        "start": {"type": "integer", "minimum": 0},
        "end": {"type": "integer", "minimum": 0},
        "orientation": {"enum": ["+", "-"]},
    },
}
CHANGE_EXTRA = {
    "destination": _SPAN,
    "segments": {"type": "array", "minItems": 2, "uniqueItems": True, "items": _SPAN},
}
_KINDS = {"substitution", "insertion", "deletion", "duplication", "inversion",
          "translocation", "copy_number", "rearrangement"}


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _natural(n):
    return type(n) is int and n >= 0


def _span(row, index, alphabet):
    ref = index[row["reference"]]
    _check(ref["alphabet"] == alphabet, "incompatible reference alphabets")
    _check(row["orientation"] in ("+", "-"), "orientation")
    a, b = row["start"], row["end"]
    _check(_natural(a) and _natural(b) and a <= b <= ref["length"], "coordinates")
    return b - a


def _structure(c, index):
    kind = c["kind"]
    alphabet = index[c["reference"]]["alphabet"]
    size = _span(c, index, alphabet)
    _check((size == 0) == (kind == "insertion"), f"{kind} span")
    _check(("destination" in c) == (kind in ("duplication", "translocation")), "destination")
    _check(("segments" in c) == (kind == "rearrangement"), "segments")
    if "destination" in c:
        d = c["destination"]
        _check(_span(d, index, alphabet) == 0, "destination must be a gap")
        if d["reference"] == c["reference"]:
            _check(not c["start"] < d["start"] < c["end"], "destination inside source")
            if kind == "translocation":
                _check(d["start"] not in (c["start"], c["end"]), "no relocation")
    if kind == "rearrangement":
        segments = c["segments"]
        _check(len(segments) >= 2, "need multiple segments")
        total = 0
        for row in segments:
            width = _span(row, index, alphabet)
            _check(width, "empty source segment")
            total += width
        ordered = sorted(segments, key=lambda r: (r["reference"], r["start"]))
        for a, b in zip(ordered, ordered[1:]):
            _check(a["reference"] != b["reference"] or a["end"] <= b["start"],
                   "overlapping source segments")
        # A partition in the original reading direction is not a rearrangement.
        natural = ordered if c["orientation"] == "+" else ordered[::-1]
        unchanged = (segments == natural and total == size and ordered[0]["start"] == c["start"]
                     and ordered[-1]["end"] == c["end"]
                     and all(r["reference"] == c["reference"] and r["orientation"] == c["orientation"]
                             for r in segments))
        _check(not unchanged, "unchanged segment order")
        return size, total
    # The two labels on a duplication describe the source and the new copy,
    # not the length of the surrounding scaffold.
    return size, {"deletion": 0, "insertion": None}.get(kind, size)


def _state(s, width, count):
    """Validate support; return a unique known label, if any. None width means positive."""
    tag = s["type"]
    if tag == "unknown":
        return None
    if tag == "interval":
        lo, hi = s["min"], s["max"]
        _check(_natural(lo) and _natural(hi) and lo <= hi, "interval")
        if count:
            return str(lo) if lo == hi else None
        _check(lo > 0 if width is None else lo == hi == width, "interval span")
        return None
    if tag == "partial":
        known = s["known"]
        _check(isinstance(known, str) and known.strip() and s["detail"].strip(), "partial")
        if count:
            _check(re.fullmatch("[0-9]+", known), "partial count")
        else:
            _check(width is None or len(known) <= width, "partial span")
        return None
    if tag == "literal":
        labels = [s["value"]]
    elif tag == "candidates":
        labels = s["values"]
    elif tag == "distribution":
        weights = s["weights"]
        _check(all(type(w) in (int, float) and 0 <= w <= 1 for w in weights.values())
               and math.isclose(math.fsum(weights.values()), 1, abs_tol=1e-10, rel_tol=0), "weights")
        labels = list(weights)
    else:
        raise ValueError("unknown state type")
    _check(labels and all(isinstance(x, str) for x in labels), "state labels")
    for label in labels:
        if count:
            _check(re.fullmatch("0|[1-9][0-9]*", label), "copy count")
        else:
            _check(len(label) > 0 if width is None else len(label) == width, "state span")
    support = [x for x in labels if tag != "distribution" or s["weights"][x] > 0]
    return support[0] if len(support) == 1 else None


def validate_change(change, index):
    """Check one schema-shaped descriptor against a document ID index."""
    try:
        kind = change["kind"]
        _check(kind in _KINDS, "change kind")
        _check(change["system"] == "0-based-half-open", "coordinate system")
        _check(change["meaning"] in ("observed", "inferred"), "meaning")
        before_width, after_width = _structure(change, index)
        count = kind == "copy_number"
        before = _state(change["before"], before_width, count)
        after = _state(change["after"], after_width, count)
        if count or kind == "substitution":
            _check(before is None or before != after, "no change")
    except (KeyError, TypeError, AttributeError, ValueError) as exc:
        raise ValueError(f"{change.get('id', 'change')}: {exc}") from exc
