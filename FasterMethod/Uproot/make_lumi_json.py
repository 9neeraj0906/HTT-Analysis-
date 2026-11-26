# -*- coding: utf-8 -*-
"""
Build a lumi JSON (CMS "golden JSON" format) from the NanoAOD data files
you actually processed, optionally intersected with the official golden JSON.

The output JSON is then passed to brilcalc to get the integrated luminosity.

Usage (Python 2.7 + uproot3, same environment as your analysis):

    python make_lumi_json.py

Edit DATA_FILES / GOLDEN_JSON / OUTPUT_JSON below if needed.
"""

import json
import glob
import uproot

# ---------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------

# Every data file used in httdatapart1.py and httdatapart2.py.
# glob picks up all .root files in both folders; replace with explicit
# lists if those folders contain files you did NOT process.
DATA_FILES = (
    sorted(glob.glob("/data/mu/mu part1/*.root")) +
    sorted(glob.glob("/data/mu/*.root"))
)

# Official 2016 certification JSON (download from the CERN Open Data portal).
# Set to None to skip the intersection.
GOLDEN_JSON = "Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt"

OUTPUT_JSON = "processed_lumis.json"


# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

def to_ranges(lumis):
    """[1,2,3,7,8] -> [[1,3],[7,8]]"""
    lumis = sorted(set(lumis))
    ranges = []
    for ls in lumis:
        if ranges and ls == ranges[-1][1] + 1:
            ranges[-1][1] = ls
        else:
            ranges.append([ls, ls])
    return ranges


def expand(json_dict):
    """{"run": [[a,b],...]} -> {run(int): set(lumis)}"""
    out = {}
    for run, ranges in json_dict.items():
        s = set()
        for a, b in ranges:
            s.update(range(a, b + 1))
        out[int(run)] = s
    return out


# ---------------------------------------------------------------------
# 1. Collect (run, lumi) from the LuminosityBlocks tree
#    (NOT from Events: lumisections where no event passed any
#     skim still count towards the luminosity)
# ---------------------------------------------------------------------

print "Reading %d data files..." % len(DATA_FILES)

processed = {}
for fp in DATA_FILES:
    lb = uproot.open(fp)["LuminosityBlocks"]
    arr = lb.arrays(["run", "luminosityBlock"], namedecode="utf-8")
    for run, ls in zip(arr["run"], arr["luminosityBlock"]):
        processed.setdefault(int(run), set()).add(int(ls))

n_ls = sum(len(v) for v in processed.values())
print "Processed: %d runs, %d lumisections" % (len(processed), n_ls)
print "Run range: %d - %d" % (min(processed), max(processed))


# ---------------------------------------------------------------------
# 2. Intersect with the golden JSON
# ---------------------------------------------------------------------

if GOLDEN_JSON:
    with open(GOLDEN_JSON) as f:
        golden = expand(json.load(f))

    certified = {}
    for run, lumis in processed.items():
        good = lumis & golden.get(run, set())
        if good:
            certified[run] = good

    n_good = sum(len(v) for v in certified.values())
    print "After golden JSON: %d runs, %d lumisections (%.1f%% kept)" % (
        len(certified), n_good, 100.0 * n_good / max(n_ls, 1))
    processed = certified


# ---------------------------------------------------------------------
# 3. Write JSON for brilcalc
# ---------------------------------------------------------------------

out = dict((str(run), to_ranges(lumis)) for run, lumis in processed.items())

with open(OUTPUT_JSON, "w") as f:
    json.dump(out, f, sort_keys=True)

print "Wrote %s" % OUTPUT_JSON
print ""
print "Now run:"
print "  brilcalc lumi -c web -b \"STABLE BEAMS\" -u /pb \\"
print "      --normtag normtag_PHYSICS_pp_2016.json \\"
print "      -i %s" % OUTPUT_JSON
