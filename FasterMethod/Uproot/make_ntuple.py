# -*- coding: utf-8 -*-
"""
ONE LAST RUN over the raw files: saves one row per selected event to a small .npz file.
After this, every plot / region / variable is made from the ntuples in seconds.

Selection = the usual one, EXCEPT:
  - no mT cut          (mt is saved -> signal region mt<50, W+jets control region mt>70 ...)
  - no opposite-sign   ('os' is saved -> OS signal region, SS region for QCD later)

Run one sample at a time:
    python -u make_ntuple.py data
    python -u make_ntuple.py dy
    python -u make_ntuple.py wjets
    python -u make_ntuple.py ttbar
    python -u make_ntuple.py higgs
Output: ntuples/<sample>.npz
"""

import os
import sys
import glob
import time
import numpy as np
import ROOT
from analysisfxn import Analysis_up, get_total_gen_event_sumw

ROOT.gROOT.SetBatch(True)

LUMINOSITY = 8739.88   # pb^-1
GOLDEN_JSON = "Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt"

# ---- DATA LOCATION: where Docker sees the data files (both parts) ----
DATA_DIRS = ["/data/mu/mu part1", "/data/mu"]

SAMPLES = {
    # name     : (file pattern(s),                        is_mc, xsec [pb])
    "data":  ([d + "/*.root" for d in DATA_DIRS],            False, None),
    "dy":    (["/data/bmc/*.root"],                          True,  6077.22),
    "wjets": (["/data/wjets/69747/*.root"],                  True,  61526.7),
    "ttbar": (["/data/ttbar/TTToSemiLeptonic/*.root"],       True,  365.34),
    "higgs": (["/data/smc/*.root"],                          True,  3.782 * 0.0627),  # SM (scale in the plot)
}

if len(sys.argv) < 2 or sys.argv[1] not in SAMPLES:
    raise SystemExit("Usage: python make_ntuple.py [%s]" % "|".join(sorted(SAMPLES)))

name = sys.argv[1]
patterns, is_mc, xsec = SAMPLES[name]
files = sorted(set(f for p in patterns for f in glob.glob(p)))
print "Sample %s: %d files" % (name, len(files))
if not files:
    raise SystemExit("No files found. Check the paths for '%s'." % name)

sumw = get_total_gen_event_sumw(files) if is_mc else None
if is_mc:
    print "genEventSumw: %.6g" % sumw

pieces = []
start = time.time()
for i, fp in enumerate(files):
    t0 = time.time()
    if is_mc:
        res = Analysis_up(fp, is_mc=True, xsec=xsec, luminosity=LUMINOSITY,
                          genEventSumw=sumw, ntuple=True)
    else:
        res = Analysis_up(fp, is_mc=False, lumi_json=GOLDEN_JSON, ntuple=True)
    if res is not None:
        pieces.append(res)
    print "[%d/%d] %s done in %.1fs" % (i + 1, len(files), fp.split("/")[-1], time.time() - t0)

if not pieces:
    raise SystemExit("No events selected in any file!")

cols = sorted(pieces[0].keys())
merged = dict((k, np.concatenate([p[k] for p in pieces])) for k in cols)

if not os.path.isdir("ntuples"):
    os.makedirs("ntuples")
out = "ntuples/%s.npz" % name
np.savez_compressed(out, **merged)

sr = merged["os"] & (merged["mt"] < 50)
print "\n%s processed in %.1fs" % (name, time.time() - start)
print "Rows saved: %d" % len(merged["weight"])
print "Signal region (OS, mT<50) yield: %.1f   <- should match the old M_vis yield" % merged["weight"][sr].sum()
print "Saved: %s (%.1f MB)" % (out, os.path.getsize(out) / 1e6)
