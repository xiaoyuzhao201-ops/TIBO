"""Independent finite enumerations, including the published-data Ma projection."""
from itertools import product
import math
import unittest

from tibo.ancestry import origins, posterior, sankoff, tree_inputs
from tibo.catalog import assemble, EXTRA
from tibo.graph import Tree
from tibo.sensitivity import restrict, scan


class Ancestry(unittest.TestCase):
    def check_support(self, result, witnesses, focal):
        self.assertEqual(result["count"], len(witnesses))
        self.assertEqual(set(result["nodes"]), set(witnesses[0]))
        summary = origins(result, focal)
        totals = [0] * len(witnesses)
        for node, supported in result["nodes"].items():
            self.assertEqual(set(supported), {w[node] for w in witnesses})
        for y, edge in result["edges"].items():
            pairs = [(w[edge["parent"]], w[y]) for w in witnesses]
            self.assertEqual(set(map(tuple, edge["pairs"])), set(pairs))
            for i, (a, b) in enumerate(pairs):
                totals[i] += a != focal and b == focal
            for key, events in {
                "change": [a != b for a, b in pairs],
                "entry": [a != focal and b == focal for a, b in pairs],
                "inheritance": [a == b == focal for a, b in pairs],
                "loss": [a == focal and b != focal for a, b in pairs],
            }.items():
                status = "necessary" if all(events) else "possible" if any(events) else "impossible"
                self.assertEqual((edge if key == "change" else summary["edges"][y])[key], status)
        self.assertEqual((summary["minimum"], summary["maximum"]), (min(totals), max(totals)))

    def test_ma72(self):
        doc = assemble()
        tree = Tree(doc, "ma10")
        self.assertEqual(tree_inputs(doc, "ma10"), ({x: tree.children[x] for x in tree.order}, tree.root))
        with self.assertRaisesRegex(ValueError, "network"):
            tree_inputs(doc, "h1")
        obs = {o["taxon"]: int(o["value"] == "marine") for o in doc["observations"]
               if o["trait"] == "habitat" and "ma.habitat" in o["evidence"]}
        cases = scan(doc)
        self.assertEqual(len(cases), 72)
        for case in cases:
            tips = (set(obs) - EXTRA) | set(case["extra"])
            kids, root = restrict(tree, tips)
            leaves = {x: obs[x] for x in tips}
            result = sankoff(kids, root, {**leaves, root: case["root"]}, [0, 1],
                             [[0, case["gain"]], [case["loss"], 0]])
            self.assertEqual(result["cost"], case["cost"])
            witnesses = [{**leaves, **{k: int(k in w["marine"]) for k in kids}}
                         for w in case["witnesses"]]
            self.check_support(result, witnesses, 1)

    def test_multistate_enumeration(self):
        kids = {None: ["r"], "r": ["u", "v", "w"], "u": ["z"], "w": []}
        states = ["alpha", "beta", "gamma"]
        obs = {"u": ["alpha", "beta"], "w": "gamma", "v": None, "z": "beta"}
        prior = [.3, .2, .5]
        costs = {y: [[0, 1, 2], [1, 0, 3], [2, 1, 0]] for y in "uvwz"}
        costs["u"] = [[0, 1, 4], [2, 0, 1], [3, 2, 0]]
        kernels = {y: [[.2, 0, .8], [.5, .3, .2], [.1, .1, .8]] for y in "uvwz"}
        kernels["u"] = [[0, 0, 1], [.1, .8, .1], [0, .9, .1]]
        parents = dict(u="r", v="r", w="r", z="u")
        records = []
        for assignment in product(range(3), repeat=5):
            w = dict(zip("ruvwz", assignment))
            if w["w"] != 2 or w["z"] != 1 or w["u"] == 2:
                continue
            score = sum(costs[y][w[x]][w[y]] for y, x in parents.items())
            prob = prior[w["r"]] * math.prod(kernels[y][w[x]][w[y]] for y, x in parents.items())
            records.append((w, score, prob))
        best = min(c for w, c, p in records)
        witnesses = [{x: states[i] for x, i in w.items()} for w, c, p in records if c == best]
        optimum = sankoff(kids, "r", obs, states, costs)
        self.assertEqual(optimum["cost"], best)
        for state in states:
            self.check_support(optimum, witnesses, state)
        result = posterior(kids, "r", obs, states, prior, kernels)
        total = sum(p for w, c, p in records)
        self.assertAlmostEqual(result["log_likelihood"], math.log(total))
        for x in "ruvwz":
            for a in range(3):
                mass = sum(p for w, c, p in records if w[x] == a)
                self.assertAlmostEqual(result["nodes"][x][a], mass / total)
        for y, x in parents.items():
            self.assertEqual(result["edges"][y]["parent"], x)
            for a, b in product(range(3), repeat=2):
                mass = sum(p for w, c, p in records if (w[x], w[y]) == (a, b))
                self.assertAlmostEqual(result["edges"][y]["joint"][a][b], mass / total)

    def test_joint_compatibility(self):
        result = sankoff({"r": ["x"], "x": ["y"]}, "r", {"r": 0, "y": 1}, [0, 1])
        bounds = origins(result, 1)
        self.assertEqual((bounds["minimum"], bounds["maximum"]), (1, 1))
        self.assertTrue(all(e["entry"] == "possible" for e in bounds["edges"].values()))
        self.assertEqual(origins(sankoff({}, "r", {"r": 1}, [0, 1]), 1)["maximum"], 0)

    def test_numerics(self):
        kids = {"r": [str(i) for i in range(2000)]}
        obs = {y: 1 for y in kids["r"]}
        result = posterior(kids, "r", obs, [0, 1], [.2, .8], [[.999, .001]] * 2)
        self.assertAlmostEqual(result["log_likelihood"], 2000 * math.log(.001))
        self.assertAlmostEqual(result["nodes"]["r"][0], .2)
        self.assertAlmostEqual(result["edges"]["25"]["joint"][1][1], .8)
        path = {str(i): [str(i + 1)] for i in range(1500)}
        self.assertEqual(sankoff(path, "0", {}, [0, 1], [[0, 0]] * 2)["count"], 2**1501)
        result = posterior(path, "0", {}, [0, 1], [1, 0], [[0, 1], [1, 0]])
        self.assertEqual(result["nodes"]["1499"], [0, 1])
        self.assertEqual(result["log_likelihood"], 0)

    def test_rejections(self):
        for children in ({"r": ["u", "v"], "u": ["v"]}, {"r": ["r"]}, {"r": ["u", "u"]},
                         {"u": ["v"], "v": ["u"]}, {"x": []}, {None: ["x", "r"]}):
            with self.assertRaises(ValueError):
                sankoff(children, "r", {}, [0, 1])
        for obs in ({"x": 0}, {"r": []}, {"r": False}, {"r": [1, 2]}, {"r": [1, 1]}):
            with self.assertRaises(ValueError):
                sankoff({}, "r", obs, [0, 1])
        with self.assertRaisesRegex(ValueError, "network"):
            posterior({}, "r", {}, [0], [1], [[1]], reticulations=["extra"])
        for costs in ([[1]], [[1, -1], [0, 1]], [[0, .3], [1, 0]], {}, {"x": [[1]]}):
            with self.assertRaises(ValueError):
                sankoff({"r": ["a"]}, "r", {}, [0, 1], costs)
        identity = [[1, 0], [0, 1]]
        for prior in (None, [1], [.1, .2], [0, math.nan], [1, math.inf], [2, -1]):
            with self.assertRaises(ValueError):
                posterior({}, "r", {}, [0, 1], prior, identity)
        for kernel in (None, [[0, 0], [0, 1]], [[.2, .8]], {"r": identity}):
            with self.assertRaises(ValueError):
                posterior({}, "r", {}, [0, 1], [0, 1], kernel)
        with self.assertRaisesRegex(ValueError, "zero probability"):
            posterior({"r": ["a"]}, "r", {"a": 0}, [0, 1], [0, 1], identity)
        with self.assertRaisesRegex(ValueError, "zero probability"):
            posterior({"r": ["a", "b"]}, "r", {"a": 0, "b": 1}, [0, 1], [.5, .5], identity)
