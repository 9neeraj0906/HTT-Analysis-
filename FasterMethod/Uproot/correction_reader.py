# -*- coding: utf-8 -*-
"""
Minimal reader for CMS correctionlib JSON files (schema v2) in plain Python 2.
Replaces correctionlib, which cannot be installed in this container.

Supports the node types used by the TAU / MUO / LUM POG files:
    number, category, binning, multibinning, formula (TFormula via ROOT),
    formularef, transform.

Usage:
    from correction_reader import CorrectionSet
    tau = CorrectionSet("POG/TAU/2016postVFP_UL/tau.json.gz")
    sf = tau["DeepTau2017v2p1VSjet"].evaluate(45.0, 1, 5, "Medium", "VVLoose", "nom", "pt")
"""

import gzip
import json
import bisect
from array import array

import ROOT


class _Correction(object):

    def __init__(self, cdict, generic_formulas):
        self.name = cdict["name"]
        self.inputs = [i["name"] for i in cdict["inputs"]]
        self.data = cdict["data"]
        self.generic_formulas = generic_formulas
        self._tformulas = {}

    # ------------------------------------------------------------------
    def evaluate(self, *args):
        if len(args) != len(self.inputs):
            raise ValueError("%s expects %d inputs %s, got %d"
                             % (self.name, len(self.inputs), self.inputs, len(args)))
        values = dict(zip(self.inputs, args))
        return self._eval(self.data, values)

    # ------------------------------------------------------------------
    def _eval(self, node, values):

        # plain number
        if isinstance(node, (int, float)):
            return float(node)

        ntype = node["nodetype"]

        if ntype == "category":
            x = values[node["input"]]
            for item in node["content"]:
                key = item["key"]
                if key == x or (isinstance(key, (int, float)) and not isinstance(x, basestring)
                                and float(key) == float(x)):
                    return self._eval(item["value"], values)
            if node.get("default") is not None:
                return self._eval(node["default"], values)
            raise KeyError("%s: value %r of input '%s' not in category"
                           % (self.name, x, node["input"]))

        if ntype == "binning":
            x = float(values[node["input"]])
            edges = self._edges(node["edges"])
            idx = self._find_bin(edges, x, node["flow"], node["input"])
            if isinstance(idx, dict):            # flow is a node
                return self._eval(idx, values)
            return self._eval(node["content"][idx], values)

        if ntype == "multibinning":
            idx = 0
            stride = 1
            all_edges = [self._edges(e) for e in node["edges"]]
            # row-major: last input varies fastest
            for name, edges in reversed(zip(node["inputs"], all_edges)):
                b = self._find_bin(edges, float(values[name]), node["flow"], name)
                if isinstance(b, dict):
                    return self._eval(b, values)
                idx += b * stride
                stride *= len(edges) - 1
            return self._eval(node["content"][idx], values)

        if ntype == "formula":
            return self._eval_formula(node["expression"], node["variables"],
                                      node.get("parameters", []), values)

        if ntype == "formularef":
            ref = self.generic_formulas[node["index"]]
            return self._eval_formula(ref["expression"], ref["variables"],
                                      node.get("parameters", []), values)

        if ntype == "transform":
            new_values = dict(values)
            new_values[node["input"]] = self._eval(node["rule"], values)
            return self._eval(node["content"], new_values)

        raise NotImplementedError("%s: node type '%s' not supported" % (self.name, ntype))

    # ------------------------------------------------------------------
    @staticmethod
    def _edges(e):
        if isinstance(e, dict):                  # uniform binning
            n, lo, hi = e["n"], e["low"], e["high"]
            return [lo + (hi - lo) * i / float(n) for i in range(n + 1)]
        return e

    def _find_bin(self, edges, x, flow, name):
        nb = len(edges) - 1
        if x < edges[0] or x >= edges[-1]:
            if flow == "clamp":
                return 0 if x < edges[0] else nb - 1
            if flow == "error":
                raise ValueError("%s: %s = %g outside [%g, %g)"
                                 % (self.name, name, x, edges[0], edges[-1]))
            return flow                          # a node to evaluate instead
        return bisect.bisect_right(edges, x) - 1

    def _eval_formula(self, expr, variables, params, values):
        key = (expr, len(params))
        f = self._tformulas.get(key)
        if f is None:
            f = ROOT.TFormula("f_%s_%d" % (self.name, len(self._tformulas)), str(expr))
            self._tformulas[key] = f
        xs = array("d", [float(values[v]) for v in variables] + [0.0] * (4 - len(variables)))
        ps = array("d", [float(p) for p in params] or [0.0])
        return f.EvalPar(xs, ps)


class CorrectionSet(object):

    def __init__(self, path):
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path) as f:
            d = json.load(f)
        self._corr = {}
        for c in d["corrections"]:
            self._corr[str(c["name"])] = _Correction(c, c.get("generic_formulas"))

    def keys(self):
        return sorted(self._corr.keys())

    def __getitem__(self, name):
        return self._corr[name]
