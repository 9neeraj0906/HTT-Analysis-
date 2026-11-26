# -*- coding: utf-8 -*-
"""Quick test: print muon ID and isolation scale factors for a few typical muons."""

import gzip
import json
from correction_reader import CorrectionSet

FILE = "POG/MUO/2016postVFP_UL/muon_Z.json.gz"
ID_NAME = "NUM_MediumID_DEN_TrackerMuons"
ISO_NAME = "NUM_TightRelIso_DEN_MediumID"

# --- what strings does the 'scale_factors' input accept, and what eta range? ---
raw = json.load(gzip.open(FILE))
for c in raw["corrections"]:
    if c["name"] == ID_NAME:
        node = c["data"]
        print "Top node type:", node["nodetype"], "| input:", node.get("input")
        if node["nodetype"] == "category":
            print "Allowed values for", node["input"], ":", [str(k["key"]) for k in node["content"]]
        for item in c["inputs"]:
            print "  ", item["name"], ":", item.get("description", "")
print ""

muo = CorrectionSet(FILE)
idsf = muo[ID_NAME]
isosf = muo[ISO_NAME]

print "%6s %6s %10s %10s" % ("pt", "eta", "ID SF", "Iso SF")
for pt in [22.0, 30.0, 45.0, 70.0]:
    for eta in [-2.0, -0.5, 0.5, 2.0]:
        try:
            a = idsf.evaluate(eta, pt, "nominal")
            b = isosf.evaluate(eta, pt, "nominal")
            print "%6.0f %6.1f %10.4f %10.4f" % (pt, eta, a, b)
        except Exception as e:
            print "%6.0f %6.1f   ERROR: %s" % (pt, eta, e)
