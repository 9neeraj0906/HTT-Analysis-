from __future__ import print_function
# W+jets (WJetsToLNu, UL16 NanoAODv9) -> mu tau_h selection
# 1) sanity checks on the sample and its weights
# 2) run the selection on every file and combine the histograms

import ROOT
import time
import glob
from analysisfxn import Analysis_up, get_total_gen_event_sumw

ROOT.gROOT.SetBatch(True)
ROOT.gErrorIgnoreLevel = ROOT.kError

# ===================== SETTINGS =====================
wjetMCPath = sorted(glob.glob("/data/wjets/69747/*.root"))

Wjet_XSEC = 61526.7     # pb, NNLO, WJetsToLNu inclusive (W -> l nu, all lepton flavours)
LUMINOSITY = 8739.88    # pb^-1, brilcalc result for YOUR data files (8.74 fb^-1 = Run2016H)
EXPECTED_NFILES = 68
# ====================================================

if not wjetMCPath:
    raise SystemExit("No W+jets files found. Check the path.")

print("=" * 70)
print("W+jets sanity checks")
print("=" * 70)
print("Files found: %d (expected %d)" % (len(wjetMCPath), EXPECTED_NFILES))

# --- Check 1: genEventSumw from your helper vs an independent sum over the Runs tree
totalSumw = get_total_gen_event_sumw(wjetMCPath)

files_vec = ROOT.std.vector("string")()
for f in wjetMCPath:
    files_vec.push_back(f)

try:
    RDF = ROOT.RDataFrame
except AttributeError:
    RDF = ROOT.ROOT.RDataFrame

runs = RDF("Runs", files_vec)
run_cols = [str(c) for c in runs.GetColumnNames()]   # HasColumn() not in older ROOT
sumw_col = "genEventSumw" if "genEventSumw" in run_cols else "genEventSumw_"
cnt_col = "genEventCount" if "genEventCount" in run_cols else "genEventCount_"
runs_sumw = runs.Sum(sumw_col)
runs_count = runs.Sum(cnt_col)

# --- Check 2: event-level weights
events = RDF("Events", files_vec)
n_events = events.Count()
sum_genw = events.Sum("genWeight")
n_neg = events.Filter("genWeight < 0").Count()
min_w = events.Min("genWeight")
max_w = events.Max("genWeight")

print("Total genEventSumw (helper)      : %.6e" % totalSumw)
print("Total genEventSumw (Runs tree)   : %.6e" % runs_sumw.GetValue())
print("Total genEventCount (Runs tree)  : %d" % int(runs_count.GetValue()))
print("Events in Events trees           : %d" % n_events.GetValue())
print("Sum of genWeight over Events     : %.6e" % sum_genw.GetValue())
print("genWeight min / max              : %.4g / %.4g" % (min_w.GetValue(), max_w.GetValue()))
neg_frac = float(n_neg.GetValue()) / max(1, n_events.GetValue())
print("Negative-weight fraction         : %.4f" % neg_frac)

rel = abs(totalSumw - runs_sumw.GetValue()) / runs_sumw.GetValue()
if rel > 1e-6:
    print("WARNING: helper genEventSumw differs from Runs-tree sum by %.2e (relative)." % rel)
rel2 = abs(sum_genw.GetValue() - runs_sumw.GetValue()) / runs_sumw.GetValue()
if rel2 > 1e-3:
    print("WARNING: sum of genWeight differs from genEventSumw by %.2e (relative)." % rel2)
if int(runs_count.GetValue()) != n_events.GetValue():
    print("WARNING: genEventCount != number of events. Check for missing/partial files.")

w_unit = Wjet_XSEC * LUMINOSITY / totalSumw
print("Event weight for genWeight=1     : %.4g" % w_unit)
print("Expected W+jets events before cuts: %.4e" % (Wjet_XSEC * LUMINOSITY))

# ====================================================
print("\n" + "=" * 70)
print("Running mu-tau_h selection on W+jets")
print("=" * 70)

hWMU = None    # genuine W -> mu nu (h_gen)
hWOTH = None   # other selected W+jets events (h_oth)
start = time.time()

for i, fp in enumerate(wjetMCPath):
    file_start = time.time()
    h_gen, h_oth = Analysis_up(fp, hist_name="HWjet_%d" % i, is_mc=True, xsec=Wjet_XSEC,
                               luminosity=LUMINOSITY, genEventSumw=totalSumw,
                               split_genmatch=True)

    if hWMU is None:
        hWMU = h_gen.Clone("hMvisWMuNu")
        hWMU.SetDirectory(0)
        hWOTH = h_oth.Clone("hMvisWOther")
        hWOTH.SetDirectory(0)
    else:
        hWMU.Add(h_gen)
        hWOTH.Add(h_oth)

    print("[%d/%d] %s done in %.1fs | running yield: %.1f + %.1f"
          % (i + 1, len(wjetMCPath), fp.split("/")[-1], time.time() - file_start,
             hWMU.Integral(), hWOTH.Integral()))

print("\nAll files processed in %.1fs" % (time.time() - start))

nb = hWMU.GetNbinsX()
y_gen = hWMU.Integral(0, nb + 1)
y_oth = hWOTH.Integral(0, nb + 1)
print("W -> mu nu (gen-matched) yield : %.1f   (raw entries: %d)" % (y_gen, hWMU.GetEntries()))
print("Other W+jets yield             : %.1f   (raw entries: %d)" % (y_oth, hWOTH.GetEntries()))
print("Total W+jets yield             : %.1f" % (y_gen + y_oth))

hTot = hWMU.Clone("hMvisWjetsTotal")
hTot.Add(hWOTH)

output_file = ROOT.TFile("hMvisWjets_combined.root", "RECREATE")
hWMU.Write()
hWOTH.Write()
hTot.Write()
output_file.Close()
print("Saved: hMvisWjets_combined.root")
