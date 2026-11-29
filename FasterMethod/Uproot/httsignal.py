# -*- coding: utf-8 -*-
"""
VBF H(125) -> tau tau, run through the SAME selection as data / DY / W+jets.
Normalised to 10 x the Standard Model cross-section, for overlaying on the plot.

Sample: VBF H(125) -> tautau, UL16 NanoAODv9, 7 files, 1,500,000 events
        (in /data/smc; identified from GenPart / LHEPart content)
"""

import ROOT
import time
import glob
from analysisfxn import Analysis_up, get_total_gen_event_sumw

ROOT.gROOT.SetBatch(True)

higgsMCPath = sorted(glob.glob("/data/smc/*.root"))

XSEC_VBF_H125 = 3.782      # pb, VBF H(125) at 13 TeV (LHC Higgs WG, YR4)
BR_H_TAUTAU = 0.0627       # H -> tau tau branching ratio
SCALE = 10.0               # overlay is drawn at 10 x the SM rate
HIGGS_XSEC = XSEC_VBF_H125 * BR_H_TAUTAU * SCALE

LUMINOSITY = 8739.88       # pb^-1, same as data / DY / W+jets

print "Higgs files found: %d (expected 7)" % len(higgsMCPath)
print "sigma x BR x %.0f = %.4f pb" % (SCALE, HIGGS_XSEC)

totalSumw = get_total_gen_event_sumw(higgsMCPath)
print "Total genEventSumw: %.6g (expected about 5.79e6)" % totalSumw

hH = None
start = time.time()

for i, fp in enumerate(higgsMCPath):
    file_start = time.time()
    h = Analysis_up(fp, hist_name="hH125_%d" % i, is_mc=True,
                    xsec=HIGGS_XSEC, luminosity=LUMINOSITY, genEventSumw=totalSumw)
    print "[%d/%d] %s done in %.1fs" % (i + 1, len(higgsMCPath), fp, time.time() - file_start)

    if hH is None:
        hH = h.Clone("hMvisH125x10")
        hH.SetDirectory(0)
    else:
        hH.Add(h)

nb = hH.GetNbinsX()
print "\nAll files processed in %.1fs" % (time.time() - start)
print "H(125)->tautau x10 yield: %.2f   (real SM yield: %.2f)" % (
    hH.Integral(0, nb + 1), hH.Integral(0, nb + 1) / SCALE)

output_file = ROOT.TFile("hMvisH125_combined.root", "RECREATE")
hH.Write()
output_file.Close()
print "Saved: hMvisH125_combined.root"
