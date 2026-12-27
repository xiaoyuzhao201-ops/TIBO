"""Small finite witnesses, deliberately limited to abstract symbolic tests."""
from dataclasses import dataclass
from itertools import product


@dataclass(frozen=True)
class Edit:
    occurrence: str
    pos: int
    before: str
    after: str

    @property
    def delta(self):
        return self.pos, self.before, self.after

    def apply(self, state):
        i, j = self.pos, self.pos + len(self.before)
        if i < 0 or j > len(state) or state[i:j] != self.before:
            raise ValueError("undefined transition")
        return state[:i] + self.after + state[j:]


def run(state, path):
    for event in path:
        state = event.apply(state)
    return state


def preimage(result, paths, alphabet, length):
    """All bounded antecedents with their distinct occurrence paths."""
    for word in product(alphabet, repeat=length):
        state = "".join(word)
        for path in paths:
            try:
                outcome = run(state, path)
            except ValueError:
                continue
            if result == outcome:
                yield state, tuple(x.occurrence for x in path)


def compare(path_a, path_b, key="occurrence"):
    if key not in ("delta", "occurrence"):
        raise ValueError("specify delta or occurrence")
    a, b = ({getattr(e, key) for e in path} for path in (path_a, path_b))
    return {"shared": a & b, "union": a | b, "left": a - b, "right": b - a,
            "same_path": tuple(path_a) == tuple(path_b)}


def explain(doc, event):
    """Follow only composition edges. A single verified leaf cannot fill a sibling gap."""
    events = {e["id"]: e for e in doc["events"]}
    seen, todo, atomic, open_ends = set(), [event], set(), set()
    while todo:
        eid = todo.pop()
        if eid in seen:
            continue
        seen.add(eid)
        e = events[eid]
        kids = [r["to"] for r in doc["relations"] if r["from"] == eid and r["predicate"] == "includes"]
        if e["knowledge"] == "A":
            atomic.update(e["changes"])
        if not kids and e["knowledge"] != "A":
            open_ends.add(eid)
        todo.extend(kids)
    return sorted(atomic), sorted(open_ends)


def decompose(doc, event):
    """Keep occurrences, shared child edges, and gaps, not just delta sets."""
    events = {e["id"]: e for e in doc["events"]}
    todo, found, edges = [event], {}, []
    while todo:
        key = todo.pop()
        if key in found:
            continue
        found[key] = events[key]
        for r in doc["relations"]:
            if r["predicate"] == "includes" and r["from"] == key:
                edges.append(r["id"])
                todo.append(r["to"])
    return {"root": event, "composition": sorted(edges),
            "occurrences": {k: v["changes"] for k,v in found.items() if v["knowledge"] == "A"},
            "gaps": {k: v["gap"] for k,v in found.items() if v["knowledge"] != "A"}}
