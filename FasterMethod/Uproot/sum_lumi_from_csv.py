# -*- coding: utf-8 -*-
"""
Integrated luminosity of the lumisections in processed_lumis.json,
taken from the CMS Open Data per-lumisection file pp_2016lumibyls.csv
(record 1059 on opendata.cern.ch). No brilcalc needed.

Usage:
    python sum_lumi_from_csv.py
"""

import json

LUMI_CSV = "pp_2016lumibyls.csv"
MY_JSON = "processed_lumis.json"

# ---------------------------------------------------------------------
# Lumisections to count
# ---------------------------------------------------------------------
with open(MY_JSON) as f:
    mine = {}
    for run, ranges in json.load(f).items():
        s = set()
        for a, b in ranges:
            s.update(range(a, b + 1))
        mine[int(run)] = s
n_wanted = sum(len(v) for v in mine.values())

# ---------------------------------------------------------------------
# Parse brilcalc --byls csv:
#   #run:fill,ls,time,beamstatus,E(GeV),delivered(/xb),recorded(/xb),avgpu,source
#   278820:5199,1:1,...
# ---------------------------------------------------------------------
UNIT_TO_PB = {"/ub": 1e-6, "/nb": 1e-3, "/pb": 1.0, "/fb": 1e3}

rec_col = None
to_pb = None
total_pb = 0.0
found = set()

with open(LUMI_CSV) as f:
    for line in f:
        line = line.strip()
        if not line:
            continue
        if line.startswith("#"):
            cols = line.lstrip("#").split(",")
            for i, c in enumerate(cols):
                if c.startswith("recorded("):
                    rec_col = i
                    unit = c[len("recorded("):-1]
                    to_pb = UNIT_TO_PB[unit]
            continue
        if rec_col is None:
            raise RuntimeError("No header with a 'recorded(...)' column found in %s" % LUMI_CSV)

        p = line.split(",")
        run = int(p[0].split(":")[0])
        ls = int(p[1].split(":")[0])
        if run in mine and ls in mine[run]:
            total_pb += float(p[rec_col]) * to_pb
            found.add((run, ls))

print "Lumisections wanted : %d" % n_wanted
print "Found in lumi CSV   : %d" % len(found)
if len(found) < n_wanted:
    print "WARNING: %d lumisections had no lumi entry (counted as 0)" % (n_wanted - len(found))
print ""
print "Integrated luminosity (recorded): %.2f /pb  =  %.3f /fb" % (total_pb, total_pb / 1000.0)
print ""
print "-> put  LUMINOSITY = %.2f  in httbackground.py" % total_pb
