#!/usr/bin/env python
# Check that downloaded CMS NanoAOD .root files are complete and readable.
# Works inside the CMSSW container (uses PyROOT) or outside (uses uproot if installed).
#
# Usage:  python check_files.py
# Edit DATA_DIR below to the folder that holds the .root files.

from __future__ import print_function
import glob
import os

# ===================== EDIT THIS =====================
DATA_DIR = "/data/wjets/69747"
TREE_NAME = "Events"
# =====================================================

files = sorted(glob.glob(os.path.join(DATA_DIR, "*.root")))
if not files:
    print("No .root files found in", DATA_DIR)
    print("Check DATA_DIR (inside the container, use the path the container sees).")
    raise SystemExit(1)

backend = None
try:
    import ROOT
    ROOT.gErrorIgnoreLevel = ROOT.kError
    backend = "ROOT"
except ImportError:
    try:
        import uproot
        backend = "uproot"
    except ImportError:
        print("Neither ROOT nor uproot is available.")
        raise SystemExit(1)

print("Using", backend, "to check", len(files), "files in", DATA_DIR)

bad = []
total_events = 0
for fn in files:
    name = os.path.basename(fn)
    try:
        if backend == "ROOT":
            f = ROOT.TFile.Open(fn)
            if (not f) or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
                bad.append(name)
                continue
            t = f.Get(TREE_NAME)
            if not t:
                bad.append(name)
                f.Close()
                continue
            n = t.GetEntries()
            f.Close()
        else:
            n = uproot.open(fn)[TREE_NAME].num_entries
        total_events += n
    except Exception:
        bad.append(name)

print("-" * 60)
print("Files checked :", len(files))
print("Good files    :", len(files) - len(bad))
print("Bad files     :", len(bad))
for b in bad:
    print("   ", b)
print("Total events in good files:", total_events)
