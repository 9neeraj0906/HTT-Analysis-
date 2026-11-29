# -*- coding: utf-8 -*-
import os
import ROOT

ROOT.gROOT.SetBatch(True)

# ------------------------------------------------------------------
# 1. Merge data parts and open inputs
# ------------------------------------------------------------------
os.system("hadd -f hMvisData_combined.root hMvisData_combinedPart1.root hMvisData_combinedPart2.root")

fD = ROOT.TFile.Open("hMvisData_combined.root")
fDY = ROOT.TFile.Open("hMvisDY_combined.root")
fWJ = ROOT.TFile.Open("hMvisWjets_combined.root")
fH = ROOT.TFile.Open("hMvisH125_combined.root")
HAVE_TT = os.path.exists("hMvisTT_combined.root")   # ttbar is optional until httttbar.py has run
if not HAVE_TT:
    print "NOTE: hMvisTT_combined.root not found -> plotting WITHOUT ttbar"
for f, n in [(fD, "data"), (fDY, "DY MC"), (fWJ, "W+jets MC"), (fH, "Higgs MC")]:
    if not f or f.IsZombie():
        raise RuntimeError("Could not open %s file" % n)

hData = fD.Get("hMvisDataTotal")
hZTT = fDY.Get("hMvisZTT")
hZLL = fDY.Get("hMvisZLL")
hWJ = fWJ.Get("hMvisWjetsTotal")      # W->mu nu + other W+jets, combined
hH = fH.Get("hMvisH125x10")           # VBF H(125)->tautau x 10, overlay only (NOT stacked)
if HAVE_TT:
    fTT = ROOT.TFile.Open("hMvisTT_combined.root")
    hTT = fTT.Get("hMvisTTSL")        # ttbar semileptonic (subset, correctly normalised)
else:
    hTT = hZTT.Clone("hMvisTTSL_empty")   # empty placeholder, same binning
    hTT.Reset()
for h, n in [(hData, "hMvisDataTotal"), (hZTT, "hMvisZTT"),
             (hZLL, "hMvisZLL"), (hWJ, "hMvisWjetsTotal"), (hH, "hMvisH125x10"),
             (hTT, "hMvisTTSL")]:
    if not h:
        raise RuntimeError("Histogram %s not found" % n)
    h.SetDirectory(0)
fD.Close()
fDY.Close()
fWJ.Close()
fH.Close()
if HAVE_TT:
    fTT.Close()

# Binning must match, otherwise the stack and yields are meaningless
for h in [hZTT, hZLL, hWJ, hH, hTT]:
    if (h.GetNbinsX() != hData.GetNbinsX() or
            abs(h.GetXaxis().GetXmin() - hData.GetXaxis().GetXmin()) > 1e-9 or
            abs(h.GetXaxis().GetXmax() - hData.GetXaxis().GetXmax()) > 1e-9):
        raise RuntimeError("Binning of %s does not match data" % h.GetName())

# Wider bins: 100 x 1.5 GeV is too fine for the MC statistics (esp. W+jets)
REBIN = 1          # 1 = original 1.5 GeV bins; 4 = 6 GeV bins
for h in [hData, hZTT, hZLL, hWJ, hH, hTT]:
    h.Rebin(REBIN)

# ------------------------------------------------------------------
# 2. Style
# ------------------------------------------------------------------
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetOptTitle(0)
ROOT.gStyle.SetLabelFont(42, "XYZ")
ROOT.gStyle.SetTitleFont(42, "XYZ")
ROOT.gStyle.SetLabelSize(0.045, "XYZ")
ROOT.gStyle.SetTitleSize(0.050, "XYZ")

hZTT.SetFillColor(ROOT.kOrange - 4)
hZTT.SetLineColor(ROOT.kBlack)
hZLL.SetFillColor(ROOT.kAzure - 9)
hZLL.SetLineColor(ROOT.kBlack)
hWJ.SetFillColor(ROOT.kRed - 7)
hWJ.SetLineColor(ROOT.kBlack)
hTT.SetFillColor(ROOT.kViolet - 9)
hTT.SetLineColor(ROOT.kBlack)

# Higgs overlay: line only, no fill, NOT added to the stack.
# The histogram file already contains 10 x SM. HIGGS_TOTAL_SCALE sets the
# total factor shown on the plot (the legend updates automatically).
HIGGS_TOTAL_SCALE = 1000    # 10 = exactly what the histogram file contains
hH.Scale(HIGGS_TOTAL_SCALE / 10.0)
hH_yield = hH.Integral(0, hH.GetNbinsX() + 1)   # yield before the display rebinning

# Display only: group the Higgs into wider bins and divide by the same factor,
# so it stays in "events per 1.5 GeV" like the rest of the plot but is smoother.
HIGGS_REBIN = 4             # 1 = no smoothing
hH.Rebin(HIGGS_REBIN)
hH.Scale(1.0 / HIGGS_REBIN)
hH.SetLineColor(ROOT.kBlue + 2)
hH.SetLineWidth(3)
hH.SetLineStyle(1)          # solid line
hH.SetFillStyle(0)

# Data drawn as a black line histogram (no markers)
hData.SetLineColor(ROOT.kBlack)
hData.SetLineWidth(2)
hData.SetMarkerSize(0)
hData.SetFillStyle(0)

# Stack: backgrounds first (smallest at the bottom is fine too), signal on top
stack = ROOT.THStack("stack", "")
if HAVE_TT:
    stack.Add(hTT)
stack.Add(hWJ)
stack.Add(hZLL)
stack.Add(hZTT)

# ------------------------------------------------------------------
# 3. Draw (axis comes from the FIRST object drawn -> the stack)
# ------------------------------------------------------------------
c = ROOT.TCanvas("c", "c", 1100, 850)
c.SetLeftMargin(0.14)
c.SetBottomMargin(0.14)
c.SetTicks(1, 1)

ymax = max(stack.GetMaximum(), hData.GetMaximum() + hData.GetBinError(hData.GetMaximumBin()))
stack.SetMaximum(ymax * 1.30)
stack.SetMinimum(0)

stack.Draw("HIST")
stack.GetXaxis().SetTitle("M_{vis}(#mu, #tau_{h}) [GeV]")
stack.GetYaxis().SetTitle("Events / %.1f GeV" % hData.GetBinWidth(1))
stack.GetXaxis().SetRangeUser(0, 150)
hH.Draw("HIST SAME")        # Higgs x10 overlay on top of the stack
hData.Draw("HIST E SAME")   # line histogram with statistical error bars
c.RedrawAxis()

leg = ROOT.TLegend(0.58, 0.58, 0.92, 0.90)
leg.SetBorderSize(0)
leg.SetFillStyle(0)
leg.SetTextFont(42)
leg.SetTextSize(0.035)
leg.AddEntry(hData, "Data", "l")
leg.AddEntry(hZTT, "Z#rightarrow#tau#tau", "f")
leg.AddEntry(hZLL, "Z#rightarrowll (fakes)", "f")
leg.AddEntry(hWJ, "W+jets", "f")
if HAVE_TT:
    leg.AddEntry(hTT, "t#bar{t}", "f")
leg.AddEntry(hH, "VBF H(125)#rightarrow#tau#tau #times %d" % HIGGS_TOTAL_SCALE, "l")
leg.Draw()

c.SaveAs("combined_visible_mass.pdf")
c.SaveAs("combined_visible_mass.png")


# ------------------------------------------------------------------
# 4. Yields (include under/overflow so nothing is silently lost)
# ------------------------------------------------------------------
nb = hData.GetNbinsX()
n_data = hData.Integral(0, nb + 1)
n_ztt = hZTT.Integral(0, nb + 1)
n_zll = hZLL.Integral(0, nb + 1)
n_wj = hWJ.Integral(0, nb + 1)
n_tt = hTT.Integral(0, nb + 1)
n_mc = n_ztt + n_zll + n_wj + n_tt
print ""
print "==========================================="
print "Data:            %10.1f" % n_data
print "Z->tautau MC:    %10.1f" % n_ztt
print "Z->ll MC:        %10.1f" % n_zll
print "W+jets MC:       %10.1f" % n_wj
print "ttbar (SL) MC:   %10.1f" % n_tt
print "Total MC:        %10.1f" % n_mc
print "Data / MC:       %10.3f" % (n_data / max(n_mc, 1e-9))
print "VBF H x%d (overlay, not in MC total): %.1f   (real SM: %.1f)" % (
    HIGGS_TOTAL_SCALE, hH_yield, hH_yield / HIGGS_TOTAL_SCALE)
print "(Missing: QCD, diboson -> expect Data/MC > 1 for now)"
print "==========================================="
