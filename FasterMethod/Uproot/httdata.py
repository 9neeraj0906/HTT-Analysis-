"""
Replaces httdatapart1.py + httdatapart2.py.
Usage:
    python httdata.py 1    -> part 1, writes hMvisData_combinedPart1.root
    python httdata.py 2    -> part 2, writes hMvisData_combinedPart2.root
"""
import sys
import glob
import time
import ROOT
from analysisfxn import Analysis_up

GOLDEN_JSON = "Cert_271036-284044_13TeV_Legacy2016_Collisions16_JSON.txt"

PARTS = {
    "1": sorted(glob.glob("/data/mu/mu part1/*.root")),
    "2": sorted(glob.glob("/data/mu/*.root")),
}

part = sys.argv[1] if len(sys.argv) > 1 else "1"
dataPath = PARTS[part]
out_name = "hMvisData_combinedPart%s.root" % part

hTotal = None
start = time.time()

for i, fp in enumerate(dataPath):
    file_start = time.time()
    h = Analysis_up(fp, hist_name="hData%s_%d" % (part, i), is_mc=False, lumi_json=GOLDEN_JSON)
    print "[%d/%d] %s done in %.1fs" % (i + 1, len(dataPath), fp, time.time() - file_start)

    if hTotal is None:
        hTotal = h.Clone("hMvisDataTotal")
        hTotal.SetDirectory(0)
    else:
        hTotal.Add(h)

print "\nData part %s processed in %.1fs" % (part, time.time() - start)
print "Entries: %d   Integral: %.1f" % (hTotal.GetEntries(), hTotal.Integral())

output_file = ROOT.TFile(out_name, "RECREATE")
hTotal.Write()
output_file.Close()
