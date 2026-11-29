# -*- coding: utf-8 -*-
"""
ttbar semileptonic (TTToSemiLeptonic, powheg, UL16 NanoAODv9), SUBSET of the full sample.
Same selection as data / DY / W+jets / Higgs (calls analysisfxn.Analysis_up).

Normalisation uses the genEventSumw of ONLY the downloaded files, so the
prediction is correct for the full sample, just with larger MC stat. errors.
Record: https://opendata.cern.ch/record/67993 (138 files in total; 15 downloaded)
"""

import ROOT
import time
import glob
from analysisfxn import Analysis_up, get_total_gen_event_sumw

ROOT.gROOT.SetBatch(True)

ttMCPath = sorted(glob.glob("/data/ttbar/TTToSemiLeptonic/*.root"))

TT_SL_XSEC = 365.34        # pb, NNLO+NNLL sigma(ttbar) = 833.9 pb x BR(semileptonic) 0.438
LUMINOSITY = 8739.88       # pb^-1, same as data / DY / W+jets

print "ttbar semileptonic files found: %d (expected 15)" % len(ttMCPath)
if not ttMCPath:
    raise SystemExit("No files found. Check the path /data/ttbar/TTToSemiLeptonic/")

totalSumw = get_total_gen_event_sumw(ttMCPath)
print "Total genEventSumw (downloaded files only): %.6g" % totalSumw

hTT = None
start = time.time()

for i, fp in enumerate(ttMCPath):
    file_start = time.time()
    h = Analysis_up(fp, hist_name="hTT_%d" % i, is_mc=True,
                    xsec=TT_SL_XSEC, luminosity=LUMINOSITY, genEventSumw=totalSumw)
    print "[%d/%d] %s done in %.1fs" % (i + 1, len(ttMCPath), fp, time.time() - file_start)

    if hTT is None:
        hTT = h.Clone("hMvisTTSL")
        hTT.SetDirectory(0)
    else:
        hTT.Add(h)

nb = hTT.GetNbinsX()
print "\nAll files processed in %.1fs" % (time.time() - start)
print "ttbar semileptonic yield: %.1f   (raw entries: %d)" % (hTT.Integral(0, nb + 1), hTT.GetEntries())

output_file = ROOT.TFile("hMvisTT_combined.root", "RECREATE")
hTT.Write()
output_file.Close()
print "Saved: hMvisTT_combined.root"
