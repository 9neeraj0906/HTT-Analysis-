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
for f, n in [(fD, "data"), (fDY, "DY MC")]:
    if not f or f.IsZombie():
        raise RuntimeError("Could not open %s file" % n)

hData = fD.Get("hMvisDataTotal")
hZTT = fDY.Get("hMvisZTT")
hZLL = fDY.Get("hMvisZLL")
for h, n in [(hData, "hMvisDataTotal"), (hZTT, "hMvisZTT"), (hZLL, "hMvisZLL")]:
    if not h:
        raise RuntimeError("Histogram %s not found" % n)
    h.SetDirectory(0)
fD.Close()
fDY.Close()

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

# Data drawn as a black line histogram (no markers)
hData.SetLineColor(ROOT.kBlack)
hData.SetLineWidth(2)
hData.SetMarkerSize(0)
hData.SetFillStyle(0)

# Stack: backgrounds first, signal on top
stack = ROOT.THStack("stack", "")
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
stack.SetMaximum(ymax * 1.25)
stack.SetMinimum(0)

stack.Draw("HIST")
stack.GetXaxis().SetTitle("M_{vis}(#mu, #tau_{h}) [GeV]")
stack.GetYaxis().SetTitle("Events / %.1f GeV" % hData.GetBinWidth(1))
stack.GetXaxis().SetRangeUser(0, 150)
hData.Draw("HIST E SAME")   # use "HIST E SAME" to also show statistical error bars
c.RedrawAxis()

leg = ROOT.TLegend(0.62, 0.70, 0.92, 0.90)
leg.SetBorderSize(0)
leg.SetFillStyle(0)
leg.SetTextFont(42)
leg.SetTextSize(0.035)
leg.AddEntry(hData, "Data", "l")
leg.AddEntry(hZTT, "Z#rightarrow#tau#tau", "f")
leg.AddEntry(hZLL, "Z#rightarrowll (fakes)", "f")
leg.Draw()

c.SaveAs("combined_visible_mass.pdf")
c.SaveAs("combined_visible_mass.png")

# ------------------------------------------------------------------
# 4. Yields
# ------------------------------------------------------------------
n_data = hData.Integral()
n_ztt = hZTT.Integral()
n_zll = hZLL.Integral()
print ""
print "==========================================="
print "Data:            %10.1f" % n_data
print "Z->tautau MC:    %10.1f" % n_ztt
print "Z->ll MC:        %10.1f" % n_zll
print "Total MC:        %10.1f" % (n_ztt + n_zll)
print "Data / MC:       %10.3f" % (n_data / max(n_ztt + n_zll, 1e-9))
print "(Missing: W+jets, ttbar, QCD, diboson -> expect Data/MC > 1 for now)"
print "==========================================="
