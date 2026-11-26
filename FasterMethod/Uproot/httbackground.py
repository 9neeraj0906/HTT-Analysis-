import ROOT
import time
import glob
from analysisfxn import Analysis_up, get_total_gen_event_sumw

# DYJetsToLL M-50 (contains Z->tautau AND Z->ee/mumu).
# Split by gen-matching of the selected tau:
#   genuine tau_h  -> Z->tautau  (your signal template)
#   other          -> Z->ll with mu/e -> tau_h fakes, jet fakes  (background)
backgroundMCPath = sorted(glob.glob("/data/bmc/*.root"))

DY_XSEC = 6077.22      # pb, DYJetsToLL_M-50 NNLO
LUMINOSITY = 8739.88      

if LUMINOSITY is None:
    raise SystemExit("Set LUMINOSITY to the brilcalc result for your data files first.")

print "Computing total genEventSumw across %d DY files..." % len(backgroundMCPath)
totalSumw = get_total_gen_event_sumw(backgroundMCPath)
print "Total genEventSumw:", totalSumw

hZTT = None
hZLL = None
start = time.time()

for i, fp in enumerate(backgroundMCPath):
    file_start = time.time()
    h_gen, h_oth = Analysis_up(fp, hist_name="hDY_%d" % i, is_mc=True,
                               xsec=DY_XSEC, luminosity=LUMINOSITY,
                               genEventSumw=totalSumw, split_genmatch=True)
    print "[%d/%d] %s done in %.1fs" % (i + 1, len(backgroundMCPath), fp, time.time() - file_start)

    if hZTT is None:
        hZTT = h_gen.Clone("hMvisZTT")
        hZLL = h_oth.Clone("hMvisZLL")
        hZTT.SetDirectory(0)
        hZLL.SetDirectory(0)
    else:
        hZTT.Add(h_gen)
        hZLL.Add(h_oth)

print "\nAll files processed in %.1fs" % (time.time() - start)
print "Z->tautau (genuine tau_h) yield: %.1f" % hZTT.Integral()
print "Z->ll / fakes yield:             %.1f" % hZLL.Integral()

output_file = ROOT.TFile("hMvisDY_combined.root", "RECREATE")
hZTT.Write()
hZLL.Write()
output_file.Close()
