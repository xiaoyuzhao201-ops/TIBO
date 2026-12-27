"""Operations on a single, rooted study tree and on restricted tip sets."""
from collections import defaultdict


class Tree:
    def __init__(self, doc, ident):
        self.id = ident
        self.scope = next((t["scope"] for t in doc["trees"] if t["id"] == ident), None)
        self.nodes = {n["id"]: n for n in doc["nodes"] if n["tree"] == ident}
        self.children = defaultdict(list)
        for key, n in self.nodes.items():
            if n["parent"] is not None and n["parent"] not in self.nodes:
                raise ValueError(f"{ident}: parent outside tree")
            self.children[n["parent"]].append(key)
        if len(self.children[None]) != 1:
            raise ValueError(f"{ident}: expected one root")
        self.root = self.children[None][0]
        self.tips = {}
        self.below = {}
        self.order = []
        stack = [self.root]
        while stack:
            x = stack.pop()
            self.order.append(x)
            taxon = self.nodes[x].get("taxon")
            if self.children[x]:
                if taxon is not None:
                    raise ValueError(f"{x}: taxon is reserved for tips")
                if len(self.children[x]) < 2:
                    raise ValueError(f"{x}: unary clade")
                stack.extend(reversed(self.children[x]))
            elif not taxon or taxon in self.tips:
                raise ValueError(f"{ident}: missing or duplicate tip")
            else:
                self.tips[taxon] = x
        if len(self.order) != len(self.nodes):
            raise ValueError(f"{ident}: unreachable cycle")
        for k in reversed(self.order):
            kids = self.children[k]
            self.below[k] = (frozenset().union(*(self.below[c] for c in kids)) if kids
                             else frozenset([self.nodes[k]["taxon"]]))

    def path(self, key):
        result = []
        while key:
            result.append(key)
            key = self.nodes[key]["parent"]
        return result[::-1]

    def mrca(self, taxa):
        group = set(taxa)
        if not group or group - self.tips.keys():
            raise ValueError("empty or unsampled set")
        return next(k for k in reversed(self.order) if self.below[k] >= group)

    def project(self, node, other):
        """Return compatible *positions*, never automatic biological identity."""
        if self.scope != other.scope:
            return "incompatible_scope", []
        common = self.tips.keys() & other.tips.keys()
        group = self.below[node] & common
        if not group or group == common:
            return "uninformative", []
        matches = [k for k in other.order if other.below[k] & common == group]
        if not matches:
            parent = other.mrca(group)
            split = [other.below[c] & common for c in other.children[parent]]
            if all(not s & group or s <= group for s in split):
                return "unresolved", []
            return "conflict", []
        if len(matches) > 1:
            return "ambiguous", matches
        return ("exact" if self.tips.keys() == other.tips.keys() else "restricted"), matches

    def newick(self, labels):
        parts = {}
        for k in reversed(self.order):
            kids = self.children[k]
            parts[k] = ("(" + ",".join(parts[c] for c in kids) + ")" if kids
                        else "'" + labels[self.nodes[k]["taxon"]].replace("'", "''") + "'")
        return parts[self.root] + ";"
