# -*- coding: utf-8 -*-
"""
Build the MC pileup profile (Pileup_nTrueInt) from the DY sample itself.
Output: pileup_mc_DY_UL16.root with histogram "pu_mc",
        same binning as the data pileup histogram.

Usage:
    python make_mc_pileup.py
"""

import glob
import time
import numpy as np
import uproot
import ROOT

MC_FILES = sorted(glob.glob("/data/bmc/*.root"))

PU_DATA_FILE = ("/code/CMSSW_10_6_30/src/PhysicsTools/NanoAODTools/python/"
                "postprocessing/data/pileup/PileupData_GoldenJSON_Full2016.root")
OUTPUT = "pileup_mc_DY_UL16.root"

# --- take the binning from the data histogram so data/MC bins line up ---
fdata = ROOT.TFile.Open(PU_DATA_FILE)
hdata = fdata.Get("pileup")
nbins = hdata.GetNbinsX()
xmin = hdata.GetXaxis().GetXmin()
xmax = hdata.GetXaxis().GetXmax()
fdata.Close()
print "Data pileup binning: %d bins, %.1f - %.1f" % (nbins, xmin, xmax)

edges = np.linspace(xmin, xmax, nbins + 1)
counts = np.zeros(nbins)

# --- fill from every MC file (weighted by genWeight: NLO sample has negative weights) ---
start = time.time()
for i, fp in enumerate(MC_FILES):
    ev = uproot.open(fp)["Events"]
    arr = ev.arrays(["Pileup_nTrueInt", "genWeight"], namedecode="utf-8")
    c, _ = np.histogram(arr["Pileup_nTrueInt"], bins=edges, weights=arr["genWeight"])
    counts += c
    print "[%d/%d] %s  (%.0fs elapsed)" % (i + 1, len(MC_FILES), fp, time.time() - start)

# --- write ROOT histogram ---
fout = ROOT.TFile(OUTPUT, "RECREATE")
h = ROOT.TH1D("pu_mc", "MC pileup (DY UL16);nTrueInt;weighted events", nbins, xmin, xmax)
for b in range(nbins):
    h.SetBinContent(b + 1, counts[b])
h.Write()
fout.Close()

print ""
print "Wrote %s  (histogram 'pu_mc', integral %.3g)" % (OUTPUT, counts.sum())
print "Mean nTrueInt in MC: %.2f" % (np.sum(counts * 0.5 * (edges[1:] + edges[:-1])) / counts.sum())
